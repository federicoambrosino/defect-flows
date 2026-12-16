"""The compact tower data of the 3d plots: nothing is lost in packing, and all nodes of E8 and E7 are there."""
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import build_site as B
from e7defects import towers as TW7
from e8defects import towers as TW8
from e8defects.claims import TABLE_TK

E8 = json.loads((ROOT / "recorded" / "e8" / "towers.json").read_text())


def test_e8_has_all_nodes():
    assert [int(v["key"]) for v in E8["variants"]] == list(TW8.NODES) and set(TW8.NODES) == set(range(1, 9))


@pytest.mark.parametrize("v", E8["variants"], ids=lambda v: "node" + v["key"])
def test_e8_drawn_towers_add_up_to_the_multiplicities(v):
    """in every sector the IR multiplicities N of the drawn towers sum to T_k[n] of the paper's table"""
    a, total = int(v["key"]), [0] * 32
    for _, _, n0, n1, note, _, _ in B.unpack_towers(v, 32):
        N = re.search(r"N = (\d+)", note)
        for n in range(n0, n1 + 1): total[n] += int(N[1]) if N else 1
    assert total == TABLE_TK[a] + TABLE_TK[a][::-1]


def test_packing_is_lossless_for_e7():
    D = TW7.plot_data()
    assert [v["key"] for v in D["variants"]] == [f"{a},{J}" for a in TW7.NODES for J in (1, -1)]
    key = lambda r: (round(r[0] * 1e4), round(r[1] * 1e4), *map(str, r[2:]))
    for v in D["variants"]:
        out = B.unpack_towers(B.pack_towers(v, D["nsect"]), D["nsect"])
        assert sorted(map(key, out)) == sorted(map(key, v["towers"]))


def test_mirror_pairs():
    """a grey tower and its image under n -> nsect-1-n, b -> (red/blue) conj(b) are stored once and restored"""
    rows = [[1, 0, 0, 2, "", -2, "solid"], [0, 1, 1, 3, "", -1, "solid"],
            [2, 1, 1, 1, "", None, "solid"], [1, 2, 2, 2, "", None, "solid"], [3, 0.5, 0, 1, "", None, "solid"]]
    P = B.pack_towers({"towers": rows}, 4, mirror=True)
    assert sum(len(g[3]) // 3 for g in P["pairs"]) == 1
    key = lambda r: (round(r[0], 4), round(r[1], 4), r[2], r[3], str(r[5]))
    assert sorted(map(key, B.unpack_towers(P, 4))) == sorted(map(key, rows))
