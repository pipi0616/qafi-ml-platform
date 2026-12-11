"""The manuscript may not state a number that nothing produced.

Recomputing every claim means parsing a 119 MB annotation release, which is too slow for the unit
suite; `uv run python -I paper/results.py` does that and rewrites the registry. What runs here is the
coupling that actually catches mistakes: the manuscript cites only claims the registry knows, the
registry carries a provenance for each, and a published number is never silently recomputed.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "paper"))

PLACEHOLDER = re.compile(r"\{\{([a-z0-9_]+)(?::([^}]+))?\}\}")


def registry() -> dict:
    return json.loads((ROOT / "paper" / "results.json").read_text())


# Every file whose numbers come from the registry: the main text, the supplementary note, and the
# shorter abstracts two of the three journals ask for. A journal-specific abstract is still prose with
# results in it, so it is held to the same rule as the manuscript rather than trusted because it is
# short.
TEMPLATES = (
    "manuscript.md",
    "supplementary_note.md",
    "abstract_250.md",
    "abstract_200.md",
)


def templates() -> str:
    return "\n".join(
        (ROOT / "paper" / name).read_text() for name in TEMPLATES if (ROOT / "paper" / name).exists()
    )


def test_every_number_the_manuscript_cites_is_in_the_registry():
    cited = {match.group(1) for match in PLACEHOLDER.finditer(templates())}
    missing = sorted(cited - set(registry()))
    assert not missing, f"the manuscript cites claims nothing computes: {missing}"


def test_every_claim_says_where_it_came_from():
    for key, claim in registry().items():
        assert claim["route"] in {"computed", "notebook", "published"}, key
        assert claim["source"].strip(), f"{key} has no source"
        # Almost every claim is a number, and a few are not: a census whose answer is one protein has
        # to put that protein's name through the registry too, or the name in the manuscript would be
        # the one hand-typed fact in a paper whose point is that none of them are.
        assert isinstance(claim["value"], (int, float, str)), key
        if isinstance(claim["value"], str):
            assert claim["value"].strip(), f"{key} is an empty string"


def test_other_peoples_numbers_are_attributed_not_recomputed():
    """A published comparison must name whose number it is, so it cannot drift into being ours."""
    for key, claim in registry().items():
        if claim["route"] == "published":
            assert any(word in claim["source"] for word in ("et al", "Table", "SPURS", "ThermoMPNN")), key


def test_the_rendered_manuscript_has_no_placeholders_left():
    rendered = ROOT / "paper" / "manuscript_rendered.md"
    if not rendered.exists():
        return  # rendered on demand; render.py fails loudly if a claim is missing
    assert not PLACEHOLDER.search(rendered.read_text()), "render.py left a placeholder unfilled"


def test_the_leakage_check_can_actually_fail():
    """A check that cannot return non-zero is not a check.

    The number this reports is quoted in the Methods as evidence that no locked test protein reaches
    training. An earlier version filtered the survey's table by split before counting, which removed
    the only thing it could have found, so the zero was guaranteed rather than earned. Injecting a
    test protein must raise it.
    """
    import pytest

    import results

    if not (ROOT / "data" / "models" / "train_variants.parquet").exists():
        pytest.skip("the paper's artefacts are in the archived release, not on this branch")
    assert results.leaked() == 0
    assert results.leaked({"O43186"}) == 1  # CRX, a locked test protein


def test_no_result_is_typed_into_the_template():
    """The Reproducibility section claims a number with no artefact cannot be printed. Hold it to that.

    Decimals and thousands in the template that are not inside a placeholder are results typed by hand.
    A few are not results -- hyperparameters, a significance threshold, DOIs and years in the reference
    list -- so those lines are excluded by name rather than by pattern, which keeps the exclusion
    visible and small.
    """
    template = templates().splitlines()
    allowed = ("doi:", "bioRxiv", "Zenodo", "zenodo", "p < 0.05", "weight decay", "2nd-to-98th")
    offenders = []
    for number, line in enumerate(template, 1):
        if any(word in line for word in allowed) or line.lstrip().startswith(("|", "-", "*")):
            continue
        bare = re.sub(r"\{\{[^}]*\}\}", "", line)
        if re.search(r"(?<![\w.])\d+\.\d{2,}(?![\w%])", bare):
            offenders.append(f"{number}: {line.strip()[:90]}")
    assert not offenders, "results typed into the template rather than registered:\n" + "\n".join(offenders)


def test_no_stray_braces_survive_rendering():
    """A single-brace token in the prose is a leaked format placeholder, not punctuation.

    ``render.py`` only replaces ``{{name}}``, so a ``{name}`` written by mistake -- from an f-string
    patch that was not an f-string, say -- renders as itself and reads as a typo in the submitted
    manuscript. One did: the Introduction carried a literal ``{D}`` where an em dash belonged. The
    existing placeholder test cannot see it, because it only looks for the double-brace form.
    """
    offenders = []
    for name in TEMPLATES + ("manuscript_rendered.md", "supplementary_note_rendered.md"):
        path = ROOT / "paper" / name
        if not path.exists():
            continue
        for number, line in enumerate(path.read_text().splitlines(), 1):
            bare = PLACEHOLDER.sub("", line)
            for match in re.finditer(r"\{[^{}]*\}", bare):
                offenders.append(f"{name}:{number}: {match.group(0)}")
    assert not offenders, "single-brace tokens left in the prose:\n" + "\n".join(offenders)


def running_text() -> str:
    """The rendered article from the Introduction up to the supplementary index: what a journal counts."""
    text = (ROOT / "paper" / "manuscript_rendered.md").read_text()
    return text[text.index("## Introduction") : text.index("## Supplementary material")]


def test_the_running_text_fits_the_strictest_journal():
    """One manuscript goes to every journal, so it is held to the tightest length rule among them.

    The limit is enforced where the submission folders are built, which is too late to notice: a
    sentence added to answer a reviewer would pass every other test and fail only when someone next
    tried to build a folder. Counting here uses the builder's own function, so the two cannot disagree
    about what a word is.
    """
    import submissions

    _, body = submissions.sections((ROOT / "paper" / "manuscript_rendered.md").read_text())
    assert submissions.body_words(body) <= submissions.TEXT_ENVELOPE, (
        f"the running text is {submissions.body_words(body):,} words; "
        f"the manuscript is held to {submissions.TEXT_ENVELOPE:,}"
    )


def test_every_supplementary_item_in_the_index_is_cited_in_the_article():
    """A table or figure the article lists but never points to is one a reader has no reason to open.

    Condensing the article moved whole analyses into the supplementary note, and it would have been easy
    to leave an item listed in the index with nothing in the text leading to it. The index is the list
    of what exists; the running text has to mention each entry at least once.
    """
    text = (ROOT / "paper" / "manuscript_rendered.md").read_text()
    index = text[text.index("## Supplementary material") : text.index("## References")]
    article = running_text()
    tables = sorted({int(n) for n in re.findall(r"^\| Table S(\d+) \|", index, flags=re.M)})
    figures = sorted({int(n) for n in re.findall(r"^\| Figure S(\d+) \|", index, flags=re.M)})
    assert tables and figures, "the supplementary index lists nothing, so this test would pass vacuously"
    missing = [f"Table S{n}" for n in tables if not re.search(rf"Table S{n}(?!\d)", article)]
    missing += [f"Fig. S{n}" for n in figures if not re.search(rf"Supplementary Fig\. S{n}(?!\d)", article)]
    assert not missing, "listed in the supplementary index but never cited in the article: " + ", ".join(
        missing
    )


def test_small_counts_are_spelled_from_the_registry_not_typed():
    """``{{claim:w}}`` chooses how a count is spelled; it must not be able to change the count.

    Writing "none of the three" instead of "0 of the three" is a matter of style, and the risk in
    adding it is that a word is a place a number could be typed by hand again. So the two spellings are
    checked against the same registry value: zero is "none" standing alone and "no" before a noun,
    anything from one to twelve is its word, and a larger count falls back to digits rather than failing.
    """
    import render

    claims = {"zero": {"value": 0.0}, "three": {"value": 3.0}, "big": {"value": 2777.0}}
    text, missing = render.render(
        "{{zero:w}} {{zero:wno}} {{three:w}} {{three:wno}} {{big:w}} {{three}}", claims
    )
    assert not missing
    assert text == "none no three three 2,777 3"


def test_every_citation_has_a_checked_record_and_every_record_is_cited():
    """The reference list is what the text cites, no more and no less.

    The first reference list was typed, and it had a paper's title wrong, entries with no volume or
    page, and three sources the text names with no entry at all. The records now come from the
    publishers, and what holds them to the text is this: a citation with no record is a citation to
    nothing, and a record nobody cites is a source that was dropped from the text or never used.
    """
    import references

    records = references.load()
    cited = []
    for name in ("manuscript.md", "supplementary_note.md"):
        here = references.order((ROOT / "paper" / name).read_text())
        assert here, f"{name} cites nothing, so this test would pass vacuously"
        assert not [key for key in here if key not in records], f"{name} cites a source with no record"
        cited += here
    # The note has a list of its own, so a record may be cited by either; one cited by neither is a
    # source that was dropped from the text or never used.
    assert not sorted(set(records) - set(cited)), "recorded and never cited"
    for key, entry in records.items():
        where = entry.get("server") if entry["kind"] == "preprint" else entry.get("pages")
        assert entry["authors"] and entry["title"] and entry["year"] and entry["doi"] and where, (
            f"{key} is missing a field a reference needs"
        )


def test_no_note_to_the_authors_reaches_a_manuscript():
    """What is sent to a journal must not carry a reminder addressed to whoever was preparing it.

    Three got through before this test existed: a line under the references saying which fields were
    still to complete, a character count beside a running title, and a note beside the contributions
    telling each author to confirm theirs. Every one was in a file described as ready.
    """
    import references

    reminders = ("to fill in", "to complete", "before submission", "should confirm", "«", "[@")
    files = [ROOT / "paper" / "manuscript_rendered.md", ROOT / "paper" / "supplementary_note_rendered.md"]
    files += sorted((ROOT / "paper" / "submissions").glob("*/manuscript.md"))
    files += sorted((ROOT / "paper" / "submissions").glob("*/cover_letter.md"))
    files += sorted((ROOT / "paper" / "submissions").glob("*/supplementary/*.md"))
    offenders = []
    for path in files:
        for number, line in enumerate(path.read_text().splitlines(), 1):
            hits = [word for word in reminders if word in line] + [references.LIST_MARKER] * (
                references.LIST_MARKER in line
            )
            offenders += [f"{path.relative_to(ROOT)}:{number}: {hit!r}" for hit in hits]
    assert not offenders, "a note to the authors is in a file that is sent:\n" + "\n".join(offenders)


def test_the_note_lists_what_the_note_cites():
    """The note is read on its own, so a source it names must be in a list at its own end.

    It went out once naming two dozen published methods and data sets with no citation and no list:
    the article's references were complete and the note, which holds the full Methods, had none. Its
    numbers are its own, counted from one in the order the note cites, and the list has exactly as
    many entries as the note has sources.
    """
    import references

    cited = references.order((ROOT / "paper" / "supplementary_note.md").read_text())
    rendered = (ROOT / "paper" / "supplementary_note_rendered.md").read_text()
    listed = rendered[rendered.index("## References") :]
    entries = re.findall(r"^(\d+)\. ", listed, flags=re.M)
    assert [int(n) for n in entries] == list(range(1, len(cited) + 1))
    in_text = {int(n) for group in references.NUMBERED.findall(rendered) for n in group.split(",")}
    assert in_text == set(range(1, len(cited) + 1)), "a number in the note and its list do not match"
    notes = sorted((ROOT / "paper" / "submissions").glob("*/supplementary/*note_1.md"))
    notes += sorted((ROOT / "paper" / "submissions").glob("*/supplementary/S1_text.md"))
    for path in notes:
        text = path.read_text()
        assert "## References" in text, f"{path.relative_to(ROOT)} has no reference list"
        assert text.count("doi") >= len(cited), f"{path.relative_to(ROOT)} lists fewer sources than it cites"
