"""The pictures of the Coxeter plane on the cards (orbits) of E8 and E7: the drawn arrows are sums of the projected roots."""
import cmath
import math
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from e7defects import coxeter as cox7, e7, runner as run7
from e8defects import coxeter as cox8, e8, runner as run8

# (a, s, b, r, c, d, v) of T_a(u+s) T_b(u-r) = T_c(u) + T_d(u+v); d = 0 for a second term 1 or J
MODELS = {
    "e8": dict(cox=cox8, data=e8, run=run8, h=30, roots=240, relations=[
        (8, 1, 8, 1, 7, 0, 0), (8, 2, 7, 1, 6, 8, -2), (8, 3, 6, 1, 5, 7, -2), (8, 4, 5, 1, 4, 6, -2),
        (8, 6, 8, 6, 1, 8, -16), (1, 1, 1, 1, 3, 0, 0), (8, 5, 1, 3, 2, 8, -9), (1, 6, 8, 12, 1, 7, -21)]),
    "e7": dict(cox=cox7, data=e7, run=run7, h=18, roots=126, relations=[
        (7, 1, 7, 1, 6, 0, 0), (7, 5, 7, 5, 1, 1, -10), (7, 2, 6, 1, 5, 7, -2), (7, 3, 5, 1, 4, 6, -2),
        (1, 1, 1, 1, 3, 0, 0), (7, 4, 1, 3, 2, 7, -8), (1, 4, 1, 4, 6, 1, -10)]),
}


@pytest.fixture(scope="module", params=MODELS)
def card(request):
    M = MODELS[request.param]
    result = M["run"].run_claim("orbits", echo=False, ctx=M["run"].context())
    assert result["ok"]
    return M, next(i["html"] for i in result["items"] if i["kind"] == "html")


def test_roots_lie_on_the_rings_of_the_masses(card):
    M, html = card
    cox, data, h = M["cox"], M["data"], M["h"]
    pts = [complex(float(x), float(y)) for x, y in re.findall(r'class="root" cx="([\d.]+)" cy="([\d.]+)"', html)]
    assert len(pts) == M["roots"]
    m, _ = data.masses()
    want = [complex(cox.CX, cox.CY) + cox.S * m[a] * cmath.exp(-1j * math.pi * u / h)
            for a in data.MASS_INDEX for u in range(data.PARITY[a], 2 * h, 2)]
    assert len(want) == M["roots"]
    for z in want:
        assert min(abs(z - p) for p in pts) < 0.1


@pytest.mark.parametrize("model,rel", [(k, r) for k, M in MODELS.items() for r in M["relations"]])
def test_both_triangles_close(model, rel):
    M = MODELS[model]
    m, _ = M["data"].masses()
    al, be, ga, al2, de = M["cox"].sums(lambda a, u: m[a] * cmath.exp(1j * math.pi * u / M["h"]), rel)
    assert abs(al + be - ga) < 1e-12 and abs(al2 + be - de) < 1e-12


def test_every_relation_can_be_chosen(card):
    M, html = card
    css = (ROOT / "web" / "style.css").read_text()
    n = html.count('type="radio"')
    assert n == len(M["relations"]) and html.count(" checked") == 1
    for i in range(n):
        assert f'id="cox-r{i}"' in html and f'<label for="cox-r{i}">' in html and f'class="v v{i}"' in html
        assert f"#cox-r{i}:checked ~ .plane .v{i}" in css


def test_the_factor_j_of_the_second_term_comes_from_the_turned_factor(card):
    """E7: the second term carries J exactly for a first factor on the nodes 2, 5, 7, as in eq:E7-construction"""
    M, html = card
    if M["data"] is not e7:
        pytest.skip("no J in the Ising model")
    notes = re.findall(r'<p class="v v\d">\\eqref\{([^}]*)\}: \$([^$]*)\$', html)
    paper = {"eq:E7c6": "T_6(u)+J", "eq:E7c1": r"T_1(u)+J\,T_1(u+10)", "eq:E7c5": r"T_5(u)+J\,T_7(u-2)",
             "eq:E7c4": r"T_4(u)+J\,T_6(u-2)", "eq:E7c3": "T_3(u)+1", "eq:E7c2": r"T_2(u)+J\,T_7(u-8)",
             "eq:E7-TIMrel5": "T_6(u)+T_1(u+10)"}
    assert {lab: eq.split("=", 1)[1] for lab, eq in notes} == paper
