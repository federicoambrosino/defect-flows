"""Regression tests for the E8 witnesses and the two-fundamental row scan."""
import subprocess
import sys
from pathlib import Path

import pytest

# Support the pytest command as well as python -m pytest.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from e8defects import claims as e8, runner
from outlook import a22runs as row
from outlook.a22 import meataxe
from outlook.a22.cyclo import Field
from outlook.claims import SCAN_MODELS
from outlook.report import Report
from outlook.runner import run_claim as run_outlook_claim


def test_missing_isomorphism_fails_node_2(monkeypatch):
    monkeypatch.setattr(e8, "find_isomorphism", lambda *args: (None, "missing"))
    result = runner.run_claim("t2", echo=False, ctx=e8.Context())
    assert not result["ok"]
    assert "missing isomorphism" in result["items"][-1]["label"]


def test_isomorphism_needs_matching_dimensions_and_complete_vertex_maps():
    X = e8.fundamental()
    with pytest.raises(AssertionError, match="dimensions differ"):
        e8.verify_iso(X, e8.unit(), {})
    with pytest.raises(AssertionError, match="map at vertex"):
        e8.verify_iso(X, X, {0: e8.QMat.identity(1)})


@pytest.mark.parametrize("damage", ["arrow", "rank"])
def test_corrupt_isomorphism_fails(monkeypatch, damage):
    solve = e8.find_isomorphism

    def corrupt(A, B, label):
        maps, method = solve(A, B, label)
        if damage == "arrow":
            maps[0] = maps[0] + e8.QMat.identity(A.dims[0])
        else:
            # Zero maps intertwine every arrow but cannot be isomorphisms.
            maps = {v: e8.QMat.zeros(d, d) for v, d in enumerate(A.dims)}
        return maps, method

    monkeypatch.setattr(e8, "find_isomorphism", corrupt)
    result = runner.run_claim("t8", echo=False, ctx=e8.Context())
    assert not result["ok"]
    reason = "iso arrow" if damage == "arrow" else "not invertible"
    assert reason in result["items"][-1]["label"]


@pytest.mark.parametrize("claim", ["c7", "t8"])
def test_corrupt_projection_is_rejected(monkeypatch, claim):
    ctx = e8.Context()
    if claim == "t8":
        ctx.require(7)
    solve = e8.find_ses

    def corrupt(S, Z, label):
        ses = solve(S, Z, label)
        q = ses.q[0]
        ses.q[0] = e8.QMat.zeros(q.m, q.n)
        return ses

    monkeypatch.setattr(e8, "find_ses", corrupt)
    result = runner.run_claim(claim, echo=False, ctx=ctx)
    assert not result["ok"]
    assert "identity FAILED" in result["items"][-1]["label"]
    if claim == "c7":
        assert 7 not in ctx.T and 7 not in ctx.ses


def test_failed_uniqueness_cannot_supply_a_dependent_node(monkeypatch):
    ctx = e8.Context()
    monkeypatch.setattr(e8, "hom_dim", lambda *args: 2)
    result = runner.run_claim("t8", echo=False, ctx=ctx)
    assert not result["ok"]
    assert 7 not in ctx.T and 7 not in ctx.ses


def test_optimized_python_cannot_certify_e8():
    proc = subprocess.run([sys.executable, "-O", "-c", "import e8defects.claims"],
                          cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode != 0 and "require Python assertions" in proc.stderr


def test_public_scan_uses_no_modular_search(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("the exact reducibility proof requested a modular search")

    monkeypatch.setattr(Field, "primes", forbidden)
    monkeypatch.setattr(meataxe, "is_irreducible", forbidden)
    result = run_outlook_claim("scan", echo=False)
    checks = [item for item in result["items"] if item["kind"] == "check"]
    assert result["ok"] and len(checks) == len(SCAN_MODELS) == 11
    assert all("polynomial identity" in item["detail"] for item in checks)


def _check_modular_reductions(p, q):
    """Compare the search algorithm with the exact answer on these fixtures."""
    R = row.Row(p, q)
    X = row.X3(R)
    prime = R.F.primes("search")[0]
    roots = R.F.roots(prime)[:2]
    assert len(set(roots)) == 2
    for shift in range(R.n):
        Z = row.fuse(X.shift(shift), X)
        expected = not row._xx_discriminant(Z).is_zero()
        for j, root in enumerate(roots):
            answer, _ = meataxe.is_irreducible(list(Z.dims), Z.mod(prime, root), prime)
            where = f"M({p},{q}), shift {shift}, embedding {j}"
            assert answer is not None, f"undecided at {where}"
            assert answer is expected, f"disagreement at {where}"


@pytest.mark.parametrize("p,q", SCAN_MODELS)
def test_modular_reductions_match_exact_classification(p, q):
    _check_modular_reductions(p, q)


@pytest.mark.parametrize("damage,reason", [
    ("undecided", "undecided at .*shift 1, embedding 0"),
    ("second_embedding", "disagreement at .*shift 0, embedding 1"),
])
def test_modular_diagnostic_rejects_bad_answers(monkeypatch, damage, reason):
    original = meataxe.is_irreducible
    calls = 0

    def damaged(*args):
        nonlocal calls
        calls += 1
        irr, sub = original(*args)
        if damage == "undecided" and irr is False:
            return None, None
        if damage == "second_embedding" and calls == 2:
            return not irr, None
        return irr, sub

    monkeypatch.setattr(meataxe, "is_irreducible", damaged)
    with pytest.raises(AssertionError, match=reason):
        _check_modular_reductions(3, 4)


@pytest.mark.parametrize("p,q", SCAN_MODELS)
def test_swap_at_one_non_root_ratio(p, q):
    """Exercise the isomorphism solver at the original sample ratio."""
    R = row.Row(p, q)
    X = row.X3(R)
    Y = row.X3(R, 2 * R.F.w(1) + 3)
    left, right = row.fuse(Y, X), row.fuse(X, Y)
    assert left.dims == right.dims
    iso, _ = row.G.find_isomorphism(left, right, "comm")
    assert iso is not None and row.G.verify_iso(left, right, iso)


def test_scan_rejects_spurious_polynomial_even_with_correct_grid_zeros(monkeypatch):
    original = row._xx_discriminant
    calls = 0

    def damaged(Z):
        nonlocal calls
        calls += 1
        value = original(Z)
        return value * 2 if calls == 1 else value

    monkeypatch.setattr(row, "_xx_discriminant", damaged)
    out = Report(echo=False)
    row.scan(3, 4, out)
    assert not out.ok
    assert any("polynomial identity up to nonzero scale: False" in item.get("detail", "")
               for item in out.items)


def test_scan_keeps_coincident_factors():
    out = Report(echo=False)
    row.scan(2, 5, out)
    assert out.ok
    assert any("exact zeros at shifts [4, 16]" in item.get("detail", "") for item in out.items)
