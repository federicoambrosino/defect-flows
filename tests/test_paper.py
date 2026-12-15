"""The website and the paper agree: every reference resolves, and every equation, table and figure of the sections the
website accompanies is either linked to a claim or classified in paper/coverage.json.

paper/labels.json comes from the compiled paper (paper/extract_labels.py); regenerate it whenever the paper changes.
Set STRICT_COVERAGE=1 to also fail while statements marked "todo" remain."""
import os, sys
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from paper import coverage, refs

@pytest.fixture(scope="module")
def report():
    return coverage.report()

def test_no_stale_references(report):
    """every label a claim, a section text or a note cites exists in the paper"""
    assert report["stale"] == [], "\n".join(f"{m}/{c} cites {l}, which is not in the paper" for m, c, l in report["stale"])

def test_every_statement_in_scope_is_classified(report):
    bad = [f"({x['number']}) {x['label']}" for x in report["rows"] if x["status"] == "unclassified"]
    assert not bad, "cite these in a claim (paper=...) or classify them in paper/coverage.json: " + ", ".join(bad)

def test_notes_are_valid(report):
    assert report["bad_notes"] == [], report["bad_notes"]
    redundant = [x["label"] for x in report["rows"] if x.get("redundant_note")]
    assert not redundant, "linked now, remove redundant notes from paper/coverage.json " + ", ".join(redundant)

def test_scope_sections_exist():
    for sc in coverage.config()["scope"]:
        assert refs.labels().get(sc["section"], {}).get("kind") == "section", sc

def test_resolve():
    lab, v = next((k, v) for k, v in refs.labels().items() if v["kind"] == "equation")
    assert refs.resolve(r"see \eqref{%s}" % lab) == f"see ({v['number']})"
    assert refs.resolve(r"$x\eqref{%s}$" % lab) == r"$x\text{(%s)}$" % v["number"]
    assert refs.resolve(r"\eqref{no-such-label}") == "[no-such-label?]"

@pytest.mark.skipif(not os.environ.get("STRICT_COVERAGE"), reason="set STRICT_COVERAGE=1 to reject unassigned computational items")
def test_nothing_left_to_do(report):
    todo = [f"({x['number']}) {x['label']}" for x in report["rows"] if x["status"] == "todo"]
    assert not todo, "not checked yet: " + ", ".join(todo)

def test_orbit_coverage_has_exact_result(report):
    row = next(item for item in report["rows"] if item["label"] == "eq:E8-orbits")
    assert row["status"] == "linked" and ("e8", "orbits") in row["claims"]
    from e8defects.runner import run_claim
    result = run_claim("orbits", echo=False)
    checks = [item for item in result["items"] if item["kind"] == "check"]
    assert result["ok"] and len(checks) == 3 and all(item["ok"] for item in checks)
