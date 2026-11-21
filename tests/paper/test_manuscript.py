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


def test_every_number_the_manuscript_cites_is_in_the_registry():
    template = (ROOT / "paper" / "manuscript.md").read_text()
    cited = {match.group(1) for match in PLACEHOLDER.finditer(template)}
    missing = sorted(cited - set(registry()))
    assert not missing, f"the manuscript cites claims nothing computes: {missing}"


def test_every_claim_says_where_it_came_from():
    for key, claim in registry().items():
        assert claim["route"] in {"computed", "notebook", "published"}, key
        assert claim["source"].strip(), f"{key} has no source"
        assert isinstance(claim["value"], (int, float)), key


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
