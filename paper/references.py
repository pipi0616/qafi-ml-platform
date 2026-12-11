"""Citations and the reference list, from records checked against the publishers' own.

The manuscript marks a citation where the source is named, as ``[@key]`` or ``[@key; @other]``. This
numbers them in the order they first appear, which is the order every journal on the list asks for, and
writes the reference list from ``paper/references.json`` in that order. Each record there was fetched
from Crossref by DOI, so a title, an author list, a volume or a page is the publisher's and not a
recollection of it; the first version of this list was typed, and it had one paper's title wrong, six
entries without a volume or a page, and three sources the text names with no entry at all.

Two things are refused rather than repaired. A marker whose key has no record stops the build, because
a citation to nothing is worse than no citation. And a record the text never cites stops it too: a
reference list is a list of what was cited, and an entry nobody points to is either a citation that was
dropped or a source that was never used.

The supplementary note is a document of its own, so it carries its own list, numbered from one in the
order the note cites. Each document's list holds what that document cites; the second refusal is
therefore applied to the article and the note together, since a source the note needs and the article
does not is still a source that was used.

Journals differ in how the list is set, not in what it holds, so the styles are here and the builder
picks one: Vancouver, which PLOS uses and the others accept at submission, and Elsevier's numbered
style, which the Journal of Molecular Biology asks for with every author named.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

RECORDS = Path(__file__).parent / "references.json"
CITATION = re.compile(r"\[@([^\]]+)\]")
NUMBERED = re.compile(r"\[(\d+(?:,\d+)*)\]")
LIST_MARKER = "<!-- the reference list is written here by paper/references.py -->"

# Elsevier writes journal abbreviations with full stops; the records carry the NLM form without them.
DOTTED = {
    "Proc Natl Acad Sci U S A": "Proc. Natl. Acad. Sci. U. S. A.",
    "Nat Commun": "Nat. Commun.",
    "Genome Biol": "Genome Biol.",
    "Genet Med": "Genet. Med.",
    "Adv Neural Inf Process Syst": "Adv. Neural Inf. Process. Syst.",
    "Nucleic Acids Res": "Nucleic Acids Res.",
    "Mol Biol Evol": "Mol. Biol. Evol.",
    "Nat Genet": "Nat. Genet.",
    "Nat Biotechnol": "Nat. Biotechnol.",
    "BMC Bioinformatics": "BMC Bioinform.",
}


def load() -> dict[str, dict]:
    return json.loads(RECORDS.read_text())


def keys(marker: str) -> list[str]:
    return [part.strip().lstrip("@") for part in marker.split(";") if part.strip()]


def order(text: str) -> list[str]:
    """Every cited key, in the order the text first cites it."""
    seen: list[str] = []
    for match in CITATION.finditer(text):
        for key in keys(match.group(1)):
            if key not in seen:
                seen.append(key)
    return seen


def check(cited: list[str], records: dict[str, dict], complete: bool = True) -> None:
    """Refuse a citation with no record and, over everything that cites, a record with no citation.

    One document is checked with ``complete=False``: the note does not cite everything the article
    does, nor the article everything the note does. The keys of all of them together are checked with
    ``complete=True``.
    """
    unknown = [key for key in cited if key not in records]
    if unknown:
        raise SystemExit(f"the text cites sources with no record in {RECORDS.name}: {unknown}")
    unused = sorted(set(records) - set(cited))
    if complete and unused:
        raise SystemExit(f"{RECORDS.name} holds records neither the article nor the note cites: {unused}")


def number(text: str, cited: list[str]) -> str:
    """Replace each marker with the numbers of the sources it names, in square brackets."""
    position = {key: i for i, key in enumerate(cited, 1)}

    def replace(match: re.Match) -> str:
        return "[" + ",".join(str(n) for n in sorted(position[key] for key in keys(match.group(1)))) + "]"

    return CITATION.sub(replace, text)


def initials(given: str) -> list[str]:
    """The initials of a given name, keeping a hyphenated name's hyphen: Jean-Pierre is J-P."""
    out = []
    for word in given.replace(".", " ").split():
        parts = [part[0].upper() for part in word.split("-") if part and part[0].isalpha()]
        if parts:
            out.append("-".join(parts))
    return out


def vancouver_name(author: dict) -> str:
    letters = "".join(initials(author["given"])).replace("-", "")
    return f"{author['family']} {letters}".strip()


def elsevier_name(author: dict) -> str:
    letters = "".join(part.replace("-", ".-") + "." for part in initials(author["given"]))
    return f"{letters} {author['family']}".strip()


def vancouver(entry: dict) -> str:
    """Author AA, Author BB. Title. Journal. Year;Volume: Pages. doi -- six authors, then et al."""
    authors = [vancouver_name(a) for a in entry["authors"]]
    names = ", ".join(authors[:6]) + (", et al" if len(authors) > 6 else "")
    title = entry["title"].rstrip(".")
    if entry["kind"] == "preprint":
        body = f"{names}. {title}. {entry['server']} [Preprint]. {entry['year']}."
    else:
        where = f"{entry['year']};{entry['volume']}: {entry['pages']}"
        body = f"{names}. {title}. {entry['journal_abbrev']}. {where}."
    body += f" doi:{entry['doi']}"
    if entry.get("data"):
        body += f". Data: doi:{entry['data']}"
    return body


def elsevier(entry: dict) -> str:
    """A.B. Author, C.D. Author, Title, J. Abbrev. Volume (Year) Pages. https://doi.org/..."""
    names = ", ".join(elsevier_name(a) for a in entry["authors"])
    title = entry["title"].rstrip(".")
    if entry["kind"] == "preprint":
        body = f"{names}, {title}, {entry['server']} (preprint) ({entry['year']})."
    else:
        journal = DOTTED.get(entry["journal_abbrev"], entry["journal_abbrev"])
        body = f"{names}, {title}, {journal} {entry['volume']} ({entry['year']}) {entry['pages']}."
    body += f" https://doi.org/{entry['doi']}."
    if entry.get("data"):
        body += f" Data: https://doi.org/{entry['data']}."
    return body


STYLES = {"vancouver": (vancouver, "{n}. "), "elsevier": (elsevier, "[{n}] ")}


def listing(cited: list[str], records: dict[str, dict], style: str = "vancouver") -> str:
    render, label = STYLES[style]
    return "\n\n".join(label.format(n=n) + render(records[key]) for n, key in enumerate(cited, 1))


def without_citations(text: str) -> str:
    """The text with its citations removed, for counting words: a number in brackets is not one.

    The space before a citation goes with it, or the comma that followed would be left standing alone
    and be counted as a word in its place.
    """
    return re.sub(r"\s*(?:\[@[^\]]+\]|\[\d+(?:,\d+)*\])", "", text)
