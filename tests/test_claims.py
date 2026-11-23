"""pytest wrapper: every browser-sized claim must pass (node 4 is excluded; run_all.py --node4)."""
import os, sys
import pytest
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from e8defects.claims import CLAIMS
from e8defects.runner import run_claim, context

@pytest.mark.parametrize("cid", [cid for cid, c in CLAIMS.items() if c.live])
def test_claim(cid):
    r = run_claim(cid, echo=False, ctx=context())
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
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for st in parse(os.path.join(root, "guide", "guide.md")):
        first = True
        for b in st["blocks"]:
            if b["kind"] != "cell": continue
            r = exec_cell(st["id"], b["code"], reset=first); first = False
            assert r["ok"], (st["title"], r["error"])
