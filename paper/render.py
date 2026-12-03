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
from pathlib import Path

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
    for template, rendered in DOCUMENTS.items():
        if not template.exists():
            continue
        text, absent = render(template.read_text(), claims)
        rendered.write_text(text)
        missing += absent
        used |= {m.group(1) for m in PLACEHOLDER.finditer(template.read_text())}
        print(f"wrote {rendered}")
    print(f"{len(used)} distinct claims used, {len(claims)} known")
    unused = sorted(set(claims) - used)
    if unused:
        print(f"computed but not cited: {', '.join(unused)}")
    if missing:
        raise SystemExit(f"the manuscript cites claims results.json does not have: {sorted(set(missing))}")


if __name__ == "__main__":
    main()
