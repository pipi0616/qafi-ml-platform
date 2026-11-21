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

TEMPLATE = Path("paper/manuscript.md")
RESULTS = Path("paper/results.json")
RENDERED = Path("paper/manuscript_rendered.md")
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
        if isinstance(value, float) and value.is_integer():
            value = int(value)
        return f"{value:,}" if isinstance(value, int) else f"{value:g}"

    return PLACEHOLDER.sub(replace, text), missing


def main() -> None:
    claims = json.loads(RESULTS.read_text())
    text, missing = render(TEMPLATE.read_text(), claims)
    RENDERED.write_text(text)
    used = {m.group(1) for m in PLACEHOLDER.finditer(TEMPLATE.read_text())}
    print(f"{len(used)} distinct claims used, {len(claims)} known")
    unused = sorted(set(claims) - used)
    if unused:
        print(f"computed but not cited: {', '.join(unused)}")
    if missing:
        raise SystemExit(f"the manuscript cites claims results.json does not have: {sorted(set(missing))}")
    print(f"wrote {RENDERED}")


if __name__ == "__main__":
    main()
