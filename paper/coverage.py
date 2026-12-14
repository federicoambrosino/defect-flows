r"""
coverage.py -- which statements of the paper the code checks, label by label.

    python -m paper.coverage            # report: stale references, unclassified labels, open items
    python -m paper.coverage --strict   # exit status 1 also while open ("todo") items remain

Scope and classification live in paper/coverage.json:
  scope   the sections of the paper the website accompanies, per model (a section label covers its subsections)
  notes   for an equation, table or figure in scope that no claim cites: why (status) and a short note

A label in scope is
  checked        cited by the `paper=` of at least one claim, or a group (subequations) whose parts are all checked
  definition     notation, a definition or an ansatz: nothing to compute
  argument       follows by a short argument in the text from checked statements
  literature     a known result, quoted
  numerics       TCSA numerics, outside this code
  todo           a computational statement the code does not check yet
  unclassified   none of the above: the tests fail until it is cited or given a note
"""
import importlib, json, os, re, sys
from . import refs

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
COVERAGE_JSON = os.path.join(HERE, "coverage.json")
PACKAGES = {"e8": "e8defects", "e7": "e7defects", "outlook": "outlook"}
STATUSES = ("checked", "definition", "argument", "literature", "numerics", "todo")

def config():
    with open(COVERAGE_JSON, encoding="utf-8") as f:
        return json.load(f)

def claims(model):
    if ROOT not in sys.path: sys.path.insert(0, ROOT)
    m = importlib.import_module(PACKAGES[model] + ".claims")
    return m.CLAIMS, m.SECTIONS

def _group_parts(L, label):
    """labels of the parts of a subequations group: same number followed by a letter"""
    n = L[label]["number"]
    return [k for k, v in L.items() if re.fullmatch(re.escape(n) + r"[a-z]", v["number"] or "")]

def report():
    cfg, L = config(), refs.labels()
    kinds = set(cfg.get("kinds", ["equation", "table", "figure"]))
    cited, stale, beyond, outside = {}, [], [], []
    in_scope = {}                                   # label -> model
    for sc in cfg["scope"]:
        for k, v in L.items():
            if sc["section"] in v["sections"] and v["kind"] in kinds:
                in_scope.setdefault(k, sc["model"])
    for model in PACKAGES:
        C, S = claims(model)
        for sid, s in S.items():
            for lab in refs.refs_in(s.get("title"), s.get("intro")):
                if lab not in L: stale.append((model, f"section {sid}", lab))
        for cid, c in C.items():
            for lab in c.paper:
                if lab not in L: stale.append((model, cid, lab))
                else: cited.setdefault(lab, []).append((model, cid))
            for lab in refs.refs_in(c.title, c.statement, c.how):
                if lab not in L: stale.append((model, cid, lab))
            if not c.paper:
                beyond.append((model, cid, c.title))
            elif not any(lab in in_scope for lab in c.paper):
                outside.append((model, cid, c.paper))
    notes = cfg.get("notes", {})
    rows = []
    for lab, model in sorted(in_scope.items(), key=lambda kv: (L[kv[0]]["file"], L[kv[0]]["line"])):
        v = L[lab]
        row = {"label": lab, "model": model, "number": v["number"], "kind": v["kind"], "line": v["line"],
               "section_titles": v["section_titles"], "sections": v["sections"],
               "tex": v.get("tex"), "caption": v.get("caption"), "claims": cited.get(lab, [])}
        parts = _group_parts(L, lab) if v["kind"] == "equation" else []
        if row["claims"]:
            row["status"] = "checked"
        elif parts and all(cited.get(p) for p in parts):
            row["status"], row["note"] = "checked", "all parts are checked: " + ", ".join(f"({L[p]['number']})" for p in parts)
            row["claims"] = sorted({x for p in parts for x in cited[p]}, key=lambda t: (t[0], t[1]))
        elif lab in notes:
            row["status"], row["note"] = notes[lab]["status"], notes[lab].get("note", "")
        else:
            row["status"] = "unclassified"
        if row["status"] == "checked" and lab in notes:
            row["redundant_note"] = True
        rows.append(row)
    bad_notes = [(lab, notes[lab]["status"]) for lab in notes
                 if lab not in in_scope or notes[lab]["status"] not in STATUSES[1:]]
    for lab in notes:
        for r in refs.refs_in(notes[lab].get("note")):
            if r not in L: stale.append(("coverage.json", lab, r))
    return {"paper": refs.load()["paper"], "rows": rows, "stale": stale, "beyond": beyond, "outside": outside,
            "bad_notes": bad_notes}

def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strict", action="store_true", help="fail while todo items remain")
    args = ap.parse_args(argv)
    r = report()
    p = r["paper"]
    print(f"paper: {p.get('file')} at {p.get('commit', '?')[:7]} ({p.get('date', '?')}, {p.get('author', '?')})")
    from collections import Counter
    cnt = Counter(x["status"] for x in r["rows"])
    print(f"{len(r['rows'])} equations, tables and figures in scope: " + ", ".join(f"{cnt[s]} {s}" for s in
          STATUSES + ("unclassified",) if cnt[s]))
    for model, cid, lab in r["stale"]: print(f"  STALE     {model}/{cid} cites {lab}, which is not in the paper")
    for x in r["rows"]:
        if x["status"] in ("unclassified", "todo"):
            print(f"  {x['status'].upper():9} ({x['number']}) {x['label']}  {refs.resolve(x.get('note', ''))}")
        if x.get("redundant_note"):
            print(f"  NOTE      ({x['number']}) {x['label']} is checked; its note in coverage.json can go")
    for lab, st in r["bad_notes"]: print(f"  BAD NOTE  {lab} ({st}): not in scope, not in the paper, or unknown status")
    for model, cid, title in r["beyond"]: print(f"  beyond    {model}/{cid}: {title}")
    ok = not r["stale"] and not r["bad_notes"] and not cnt["unclassified"] and not (args.strict and cnt["todo"])
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
