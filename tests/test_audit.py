"""Negative controls for the maps, normalisations and recording metadata."""
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import run_all
from e7defects import claims as tim, runner
from outlook import a22runs as row, cluster, runner as row_runner


def zeroed(maps):
    return {v: M - M for v, M in maps.items()}


@pytest.mark.parametrize("node", range(1, 8))
def test_reject_zero_iso_at_every_e7_node(monkeypatch, node):
    ctx = tim.Context()
    ctx.require(*range(1, 7))
    solve = tim.G.find_isomorphism
    def corrupt(*args):
        maps, method = solve(*args)
        return zeroed(maps), method
    monkeypatch.setattr(tim.G, "find_isomorphism", corrupt)
    result = runner.run_claim(f"t{node}", echo=False, ctx=ctx)
    assert not result["ok"] and "rank not certified" in str(result)


@pytest.mark.parametrize("model,cid", [("e7", "t7"), ("row", "m3_5"), ("row", "b6_7")])
@pytest.mark.parametrize("damage", ["missing", "empty", "projection"])
def test_missing_or_damaged_map(monkeypatch, model, cid, damage):
    G = tim.G if model == "e7" else row.G
    if damage == "projection":
        solve = G.find_ses
        def corrupt(*args):
            seq = solve(*args)
            seq.q = zeroed(seq.q)
            return seq
        monkeypatch.setattr(G, "find_ses", corrupt)
    else:
        monkeypatch.setattr(G, "find_isomorphism", lambda *args: (None if damage == "missing" else {}, "bad"))
    if model == "e7":
        report = runner.run_claim(cid, echo=False, ctx=tim.Context())
    else:
        report = row_runner.run_claim(cid, echo=False)
    assert not report["ok"]


@pytest.mark.parametrize("key", ["iota", "pi"])
def test_dual_solver_output(monkeypatch, key):
    solve = tim.G.find_onto
    def corrupt(*args):
        seq = solve(*args)
        setattr(seq, key, zeroed(getattr(seq, key)))
        return seq
    monkeypatch.setattr(tim.G, "find_onto", corrupt)
    ctx = tim.Context()
    assert not runner.run_claim("c1", echo=False, ctx=ctx)["ok"]
    assert 1 not in ctx.T


@pytest.mark.parametrize("cid,edge", [("jsym", (2, 3)), ("d2", (1, 2))])
def test_primary_normalisation_detects_wrong_scale(monkeypatch, cid, edge):
    original = tim.primary_loop
    def changed(rep, a, b):
        return original(rep, a, b) * (2 if (a, b) == edge else 1)
    monkeypatch.setattr(tim, "primary_loop", changed)
    assert not runner.run_claim(cid, echo=False, ctx=tim.Context())["ok"]


def test_reflection_and_period():
    assert cluster.count_formula(3, 2, 5) == cluster.count_formula(2, -3, 5) == 3
    assert cluster.count_formula(5, 4, 11) == 34


def test_partial_record_keeps_original_stamp():
    old = {"date": "old", "commit": "A", "results": {"one": {"ok": True}, "deleted": {}}}
    claims = {cid: SimpleNamespace(params={"p": 2}) for cid in ("one", "two")}
    stamp = {"date": "new", "source_sha256": "B", "commit": "B"}
    saved = run_all.merge_records(old, {"two": {"ok": True}}, claims, stamp)
    saved = json.loads(json.dumps(saved))
    assert saved["partial"] and "date" not in saved and "source_sha256" not in saved
    assert set(saved["results"]) == set(claims)
    assert saved["results"]["one"]["provenance"]["date"] == "old"
    assert saved["results"]["two"]["provenance"]["parameters"] == {"p": 2}
    again = run_all.merge_records(saved, {"one": {"ok": False}}, claims, {"date": "later"})
    assert again["results"]["two"] == saved["results"]["two"]
    assert not again["results"]["one"]["ok"]


@pytest.mark.parametrize("damage", ["stale", "partial", "mixed", "failed", "missing", "wrong_parameters"])
def test_release_requires_complete_current_run(damage):
    from build_site import require_release
    claims = tim.CLAIMS
    stamp = {"date": "now", "source_sha256": run_all.source_sha256("e7"), "environment": {"python": "test"}}
    results = {cid: {"id": cid, "ok": True, "items": [{"kind": "check", "ok": True}]} for cid in claims}
    record = run_all.merge_records({}, results, claims, stamp)
    require_release("e7", record)
    item = record["results"]["t7"]
    if damage == "stale":
        record["source_sha256"] = "old"
    elif damage == "partial":
        record["partial"] = True
    elif damage == "mixed":
        item["provenance"]["date"] = "old"
    elif damage == "failed":
        item["items"][0]["ok"] = False
    elif damage == "missing":
        del record["results"]["t7"]
    else:
        item["provenance"]["parameters"] = {"irrelevant": True}
    with pytest.raises(ValueError):
        require_release("e7", record)

@pytest.mark.parametrize("package", ["e7defects", "outlook"])
def test_optimised_import_fails(package):
    proc = subprocess.run([sys.executable, "-O", "-c", f"import {package}.claims"],
                          capture_output=True, text=True, cwd=run_all.ROOT)
    assert proc.returncode != 0 and "assertions" in proc.stderr


def test_missing_row_certificate_fails():
    from outlook.report import Report
    for answer in (None, False, {}, ()):
        report = Report(echo=False)
        assert row._try(report, "damaged", lambda: answer) is None
        assert not report.ok


def test_fundamental_e8_rescalings():
    from e8defects import claims as e8
    X = e8.fundamental()
    for u, v, c in [(0, 5, 3), (1, -4, 7), (1, -1, 5)]:
        left = e8.fuse(X.shift(u), X.shift(v)).shift(c)
        right = e8.fuse(X.shift(u+c), X.shift(v+c))
        assert e8.verify_iso(left, right, e8.find_iso(left, right)) is True
