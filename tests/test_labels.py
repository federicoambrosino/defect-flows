r"""The equations shown as "In the paper" are whole: an align row that ends in \nonumber belongs to the numbered row
it continues into, and the rows of an inner environment are not rows of the display."""
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from paper.extract_labels import row_of

LABELS = json.loads((ROOT / "paper" / "labels.json").read_text())["labels"]
EQUATIONS = {k: v["tex"] for k, v in LABELS.items() if v.get("tex")}


def row(body, label):
    return row_of(body, body.index("\\label{%s}" % label))


def test_rows_without_a_number_stay_with_their_equation():
    body = r"a&=b\nonumber\\ &\quad+c\label{x}\\ d&=e\label{y}\\ &=f\nonumber"
    assert row(body, "x").startswith("a&=b") and "+c" in row(body, "x") and "d&=e" not in row(body, "x")
    assert row(body, "y").strip().startswith("d&=e") and row(body, "y").rstrip().endswith(r"&=f\nonumber")


def test_label_on_an_unnumbered_first_row():
    body = r"\label{x}a&=b\nonumber\\[3pt] &=c"
    assert row(body, "x") == body


def test_inner_environments_do_not_split():
    body = r"F=\begin{cases}1&a\\2&b\end{cases}\label{x}\\ G=\begin{array}{c}3\\4\\\end{array}\label{y}"
    assert row(body, "x").startswith(r"F=\begin{cases}") and "G=" not in row(body, "x")
    assert row(body, "y").strip().startswith(r"G=\begin{array}") and r"\end{array}" in row(body, "y")


@pytest.mark.parametrize("label", sorted(EQUATIONS))
def test_equation_is_whole(label):
    t = EQUATIONS[label]
    assert len(re.findall(r"(?<!\\)\{", t)) == len(re.findall(r"(?<!\\)\}", t))
    assert re.findall(r"\\begin\{([^}]*)\}", t).__len__() == re.findall(r"\\end\{([^}]*)\}", t).__len__()
    assert not re.match(r"\s*&?\s*(\\q?quad)?\s*[=+]", t), "starts in the middle of an equation"


def test_the_two_forms_of_the_cubic_are_complete():
    assert EQUATIONS["eq:cubic-via-T"].lstrip().startswith("T_8(u-12)T_8(u)T_8(u+12)")
    assert EQUATIONS["Ising_rel_cubic"].count(r"{\cal D}_{1+\sigma}") == 10


def test_captions_and_titles_have_no_raw_latex():
    from build_site import clean_title
    from paper import refs
    texts = [refs.resolve(refs.prose(v["caption"])) for v in LABELS.values() if v.get("caption")]
    texts += [clean_title(t) for v in LABELS.values() for t in v["section_titles"] + [v.get("title") or ""]]
    for t in texts:
        outside = "".join(re.split(r"(?<!\\)\$", t)[::2])
        assert "\\" not in outside and "~" not in outside and "?]" not in t, t


def _strings(x):
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for v in x.values():
            yield from _strings(v)
    elif isinstance(x, (list, tuple)):
        for v in x:
            yield from _strings(v)


def test_less_than_in_maths_is_not_an_html_tag():
    r"""texts are inserted as HTML before KaTeX runs: "$m<q$" would start a tag and lose the rest. Write \lt or "< "."""
    from paper.coverage import PACKAGES, claims
    texts = [t for m in PACKAGES for c in claims(m)[0].values() for t in (c.title, c.how)]
    texts += [t for m in PACKAGES for s in claims(m)[1].values() for t in (s["title"], s["intro"])]
    for f in (ROOT / "recorded").glob("*/results.json"):
        texts += [t for t in _strings(json.loads(f.read_text())) if "$" in t]
    for t in texts:
        for maths in re.findall(r"(?<!\\)\$((?:[^$\\]|\\.)*)\$", t or ""):
            assert not re.search(r"<[A-Za-z/!]", maths), t[:300]
