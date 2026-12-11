"""Turn the manuscript template into the manuscript, substituting every number from results.json.

The template never contains a result. It contains ``{{claim}}`` or ``{{claim:.3f}}``, and this fills it
from ``paper/results.json``, which is computed from the artefacts. A number cannot drift from what the
code produced, because no number is ever typed into the prose; a claim the registry does not know is an
error rather than a silent pass.

Run: uv run python -I paper/render.py
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

# Isolated mode leaves the script's own folder off the path, and the reference module lives there.
sys.path.insert(0, str(Path(__file__).parent))

import references  # noqa: E402

RESULTS = Path("paper/results.json")
# The main text, the supplementary note and the shorter abstracts two of the three journals ask for
# are all rendered the same way: a number moved into the note to make room in the main text, or kept in
# a 200-word abstract, is still a registered number and not a typed one.
DOCUMENTS = {
    Path("paper/manuscript.md"): Path("paper/manuscript_rendered.md"),
    Path("paper/supplementary_note.md"): Path("paper/supplementary_note_rendered.md"),
    Path("paper/abstract_250.md"): Path("paper/abstract_250_rendered.md"),
    Path("paper/abstract_200.md"): Path("paper/abstract_200_rendered.md"),
}
TEMPLATE, RENDERED = next(iter(DOCUMENTS.items()))
PLACEHOLDER = re.compile(r"\{\{([a-z0-9_]+)(?::([^}]+))?\}\}")

# A count below thirteen reads as a word in running prose -- "none of the three", "one candidate" --
# where "0 of the three" and "1 candidate" read as a table that lost its borders. The number still
# comes from the registry; only its spelling is chosen here. ``{{claim:w}}`` writes zero as "none",
# for a count standing alone, and ``{{claim:wno}}`` writes it as "no", for a count before a noun.
WORDS = (
    "none", "one", "two", "three", "four", "five", "six",
    "seven", "eight", "nine", "ten", "eleven", "twelve",
)  # fmt: skip


def in_words(value: int, zero: str) -> str:
    if value == 0:
        return zero
    return WORDS[value] if 0 < value < len(WORDS) else f"{value:,}"


def render(text: str, claims: dict) -> tuple[str, list[str]]:
    missing: list[str] = []

    def replace(match: re.Match) -> str:
        key, spec = match.group(1), match.group(2)
        if key not in claims:
            missing.append(key)
            return match.group(0)
        value = claims[key]["value"]
        # A count stored as a float must not render as "2,777.0" just because a thousands separator
        # was asked for; only a value with a real fractional part keeps its decimals.
        if isinstance(value, float) and value.is_integer():
            value = int(value)
        if spec in ("w", "wno"):
            if not isinstance(value, int):
                raise SystemExit(f"{key} is {value!r}; only a whole number can be written as a word")
            return in_words(value, "no" if spec == "wno" else "none")
        if spec:
            return format(value, spec)
        # Not every claim is a number: the census records which protein its one answer is, and a name
        # has no numeric format at all.
        if isinstance(value, str):
            return value
        return f"{value:,}" if isinstance(value, int) else f"{value:g}"

    return PLACEHOLDER.sub(replace, text), missing


def main() -> None:
    claims = json.loads(RESULTS.read_text())
    used: set[str] = set()
    missing: list[str] = []
    records = references.load()
    everything: list[str] = []
    for template, rendered in DOCUMENTS.items():
        if not template.exists():
            continue
        text, absent = render(template.read_text(), claims)
        if references.CITATION.search(text) or references.LIST_MARKER in text:
            # Numbered here in the order of this file's own sections. A journal that orders its
            # sections differently numbers them again, in its own order, when its folder is built.
            # The article and the note each carry their own list, of what each one cites.
            cited = references.order(text)
            references.check(cited, records, complete=False)
            everything += cited
            text = references.number(text, cited)
            text = text.replace(references.LIST_MARKER, references.listing(cited, records))
        rendered.write_text(text)
        missing += absent
        used |= {m.group(1) for m in PLACEHOLDER.finditer(template.read_text())}
        print(f"wrote {rendered}")
    references.check(everything, records)
    print(f"{len(used)} distinct claims used, {len(claims)} known")
    unused = sorted(set(claims) - used)
    if unused:
        print(f"computed but not cited: {', '.join(unused)}")
    if missing:
        raise SystemExit(f"the manuscript cites claims results.json does not have: {sorted(set(missing))}")


if __name__ == "__main__":
    main()
