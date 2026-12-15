"""paper/codechecks.py: every check gets a page and a macro; the paper scan finds unknown names"""
import os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from paper import codechecks as CC
import build_site

def test_every_check_has_a_page_and_a_macro():
    text, rows = CC.generate()
    pages = set(build_site.MODELS) | set(build_site.OUTLOOK.values())
    assert rows and all(page in pages for _, page, _, _ in rows)
    for model, page, cid, _ in rows:
        assert f"\\@namedef{{cc@@{model}:{cid}}}" in text
        assert f"\\cc@do{{{page}}}{{{cid}}}" in text

def test_shared_names_need_the_page():
    _, rows = CC.generate()
    assert CC.unknown(["e8:t1", "e7:t1", "a22", "m3_5"], rows) == []
    assert CC.unknown(["t1", "nosuch"], rows) == ["t1", "nosuch"]

def test_scan_of_a_paper(tmp_path):
    tex = tmp_path / "p.tex"
    tex.write_text("see \\codecheck{a22} and \\codechecks{m3_5, gen4}, \\codecheck*{closed}% \\codecheck{commented}\n", encoding="utf-8")
    assert CC.uses(str(tex)) == ["a22", "m3_5", "gen4", "closed"]

def test_section_links():
    from paper import coverage
    text, _ = CC.generate()
    scope = {sc["section"] for sc in coverage.config()["scope"]}
    pages = set(build_site.MODELS) | set(build_site.OUTLOOK.values())
    for lab, (page, anchor) in CC.SECTIONS.items():
        assert lab in scope and page in pages
        assert f"\\@namedef{{cc@sec@{lab}}}" in text
    assert "tagform" not in text                      # no icons on equation numbers
