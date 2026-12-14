"""pytest wrapper: every browser-sized claim of every page must pass (E8 node 4 is excluded; run_all.py --node4)."""
import importlib, os, sys
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
PACKAGES = ["e8defects", "e7defects", "outlook"]

def _live(pkg):
    return [(pkg, cid) for cid, c in importlib.import_module(pkg + ".claims").CLAIMS.items() if c.live]

@pytest.mark.parametrize("pkg,cid", [x for p in PACKAGES for x in _live(p)])
def test_claim(pkg, cid):
    runner = importlib.import_module(pkg + ".runner")
    r = runner.run_claim(cid, echo=False, ctx=runner.context())
    failed = [i["label"] for i in r["items"] if i["kind"] == "check" and not i["ok"]]
    assert r["ok"], failed

def test_explorer_pair_8_1():
    from e8defects.runner import explore
    rows = explore(8, 1, echo=False)
    assert [r["delta"] for r in rows if r["irreducible"] is not True] == [8, 14, 18, 24]
    assert all(r["identified"] for r in rows if r["irreducible"] is not True)

def test_guide_cells():
    from e8defects.guidefile import parse
    from e8defects.runner import exec_cell
    for st in parse(os.path.join(ROOT, "guide", "guide.md")):
        first = True
        for b in st["blocks"]:
            if b["kind"] != "cell": continue
            r = exec_cell(st["id"], b["code"], reset=first); first = False
            assert r["ok"], (st["title"], r["error"])
