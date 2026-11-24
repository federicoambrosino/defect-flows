#!/usr/bin/env python3
"""
Build the interactive page site/index.html from the claims, the recorded results and web/.

    python run_all.py --record recorded/results.json [--node4]   # record the outputs first
    python build_site.py                                         # then build the page
    python build_site.py --scans                                 # (re)compute the recorded explorer scans
    python build_site.py --aux path/to/paper.aux                 # show the paper's equation numbers
    python build_site.py --towers                                # (re)compute the data of the 3d tower plot

The page is a single self-contained HTML file (plus docs/): the Python sources, the statements and
the recorded outputs are embedded, and KaTeX, Pyodide and plotly are loaded from a CDN.  It works from a
web server (e.g. GitHub Pages) and when opened directly from disk.
"""
import argparse, datetime, inspect, json, os, re, shutil, sys, textwrap, time
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from e8defects import claims as C
from e8defects.claims import CLAIMS, SECTIONS, PROVIDER, Context
from e8defects.e8 import CONTENT, MASS_INDEX, MASS_CLOSED, NBR, NBR_ORDER, masses
from e8defects.quiver import content_latex
from e8defects.pretty import qw_latex, defect_latex

PYODIDE_URL = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/"
KATEX_URL = "https://cdn.jsdelivr.net/npm/katex@0.19.1/dist/"
PLOTLY_URL = "https://cdn.jsdelivr.net/npm/plotly.js-dist-min@4.1.1/plotly.min.js"
FLINT = ["python-flint==0.9.0",
         "https://files.pythonhosted.org/packages/2f/6b/660e6982354b07080fc23459b0e30e02b84076dc7876c48de07e30e1da4b/"
         "python_flint-0.9.0-cp314-cp314-pyemscripten_2026_0_wasm32.whl"]
SCAN_PAIRS = [(8, 8), (8, 1), (8, 7), (8, 2), (8, 6), (8, 3), (8, 5), (1, 1), (1, 7), (1, 2), (1, 6), (1, 3),
              (7, 7), (7, 2), (7, 6), (2, 2)]

def ring_mul(a, b):
    a1, s1, e1 = a; a2, s2, e2 = b
    return (a1 * a2 + s1 * s2 + e1 * e2, a1 * s2 + s1 * a2 + s1 * e2 + e1 * s2, a1 * e2 + e1 * a2 + s1 * s2)

def content_text(dims):
    return content_latex(dims).replace(r"\sigma", "σ").replace(r"\epsilon", "ε")

def read_aux(path):
    """label -> equation number from a LaTeX .aux file"""
    out = {}
    if not path: return out
    pat = re.compile(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}")
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            m = pat.search(line)
            if m: out[m.group(1)] = m.group(2)
    return out

def claim_source(c):
    src = textwrap.dedent(inspect.getsource(c.fn))
    lines = src.splitlines(keepends=True)                 # drop the decorator: statement and
    start = next(i for i, l in enumerate(lines) if l.lstrip().startswith("def "))   # explanation are shown above
    src = "".join(lines[start:])
    if "a" in c.params:
        src = f"# generated for each node; here a = {c.params['a']}\n" + src
    return src

def node_data(ctx):
    m, _ = masses()
    ctx.require(*range(1, 9))
    out = {}
    for a in range(1, 9):
        t1, te = ctx.T[a].loops_sigma()
        tr = lambda M: sum((M.entry(i, i) for i in range(M.m)), C.QW(0))
        nb = " ".join(f"T_{{{b}}}(u)" for b in NBR_ORDER[a])
        out[a] = {"content_text": content_text(CONTENT[a]), "defect": defect_latex(content_latex(CONTENT[a]), None) + r"(\lambda)",
                  "dims": list(CONTENT[a]), "mass_index": MASS_INDEX[a], "mass_closed": MASS_CLOSED[a][0],
                  "mass_value": m[a], "nbrs": NBR[a], "tsys": rf"T_{{{a}}}(u+1)T_{{{a}}}(u-1)=1+{nb}",
                  "trt1": qw_latex(tr(t1)), "trte": qw_latex(tr(te)),
                  "construct": PROVIDER.get(a), "tsystem": f"t{a}"}
    return out

def build_guide():
    """parse guide/guide.md and record the output of every cell (run natively, step by step)"""
    from e8defects.guidefile import parse
    from e8defects.runner import exec_cell
    steps = parse(os.path.join(ROOT, "guide", "guide.md"))
    for st in steps:
        first = True
        for b in st["blocks"]:
            if b["kind"] != "cell": continue
            b["recorded"] = exec_cell(st["id"], b["code"], reset=first)
            first = False
            if not b["recorded"]["ok"]:
                print(f"  guide cell in '{st['title']}' FAILED:\n{b['recorded']['error']}")
    return steps

def export_defects(ctx, dirs):
    """coupling matrices of the eight defects at lambda = 1, paper gauge, as JSON and Wolfram Language"""
    ctx.require(*range(1, 9))
    P = {a: ctx.T[a].to_paper_gauge() for a in range(1, 9)}
    conv = ("paper gauge (h_{sigma eps} of the unitary gauge divided by 2); reference coupling lambda = 1; "
            "entry = (sum_k planes[k][i] w^k)/den, w = exp(i pi/16), row-major; "
            "D_a(lambda): multiply the arrows into sigma (sigma<-1, sigma<-eps) by lambda")
    js = json.dumps({"conventions": conv, "nodes": {str(a): P[a].to_json() for a in sorted(P)}})
    wl = ["(* E8 defects of the Ising model, paper gauge; w = Exp[I Pi/16]; D_a[lam]: multiply arrows into sigma by lam *)",
          "E8Defects = <|"]
    items = []
    for a in sorted(P):
        arr = []
        for key, nm in [((0, 1), "1<-sigma"), ((1, 0), "sigma<-1"), ((1, 2), "sigma<-eps"), ((2, 1), "eps<-sigma")]:
            M = P[a].h[key]
            rows = ["{" + ",".join(_wl(M.entry(i, j)) for j in range(M.n)) + "}" for i in range(M.m)]
            arr.append(f'"{nm}" -> {{' + ",".join(rows) + "}")
        items.append(f'  {a} -> <|"dims" -> {{{",".join(map(str, P[a].dims))}}}, ' + ", ".join(arr) + "|>")
    wl.append(",\n".join(items)); wl.append("|>;")
    for d in dirs:
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "e8_defects_paper_gauge.json"), "w") as f: f.write(js)
        with open(os.path.join(d, "e8_defects_paper_gauge.wl"), "w") as f: f.write("\n".join(wl) + "\n")

def _wl(q):
    t = [f"({a.numerator}/{a.denominator}) w^{k}" for k, a in enumerate(q.c) if a != 0]
    return "(" + (" + ".join(t) if t else "0") + ")"

def compute_scans(ctx, path):
    from e8defects.explore import scan
    data = {}
    for a, b in SCAN_PAIRS:
        t = time.time()
        rows = scan(ctx, a, b)
        data[f"{a},{b}"] = rows
        red = [r["delta"] for r in rows if r["irreducible"] is not True]
        print(f"  scan ({a},{b}): reducible at {red}   ({time.time() - t:.1f}s)")
    with open(path, "w") as f:
        json.dump(data, f)
    return data

def compute_towers(path):
    """exponents of D_{1+sigma}, D_{1+sigma+eps}, D_{1+2sigma+eps} in the 32 sectors, for the 3d plot (about 1.5 min)"""
    from e8defects import towers
    t = time.time()
    data = towers.plot_data(towers.march())
    with open(path, "w") as f:
        json.dump(data, f, separators=(",", ":"))
    print("  towers: " + ", ".join(f"node {a}: {len(d['towers'])}" for a, d in data["nodes"].items())
          + f"   ({time.time() - t:.1f}s)")
    return data

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(ROOT, "recorded", "results.json"))
    ap.add_argument("--explorer", default=os.path.join(ROOT, "recorded", "explorer.json"))
    ap.add_argument("--scans", action="store_true", help="recompute the recorded explorer scans")
    ap.add_argument("--towers-data", default=os.path.join(ROOT, "recorded", "towers.json"))
    ap.add_argument("--towers", action="store_true", help="recompute the data of the 3d tower plot")
    ap.add_argument("--aux", default=None, help="LaTeX .aux file of the paper (equation numbers)")
    ap.add_argument("--out", default=os.path.join(ROOT, "site", "index.html"))
    ap.add_argument("--pyodide-url", default=PYODIDE_URL)
    ap.add_argument("--katex-url", default=KATEX_URL)
    ap.add_argument("--plotly-url", default=PLOTLY_URL)
    ap.add_argument("--flint", default=None, help="comma-separated micropip specs/URLs for python-flint")
    args = ap.parse_args()

    rec = {"results": {}}
    if os.path.exists(args.results):
        with open(args.results) as f: rec = json.load(f)
    results = rec.get("results", {})
    ctx = Context()
    if args.scans or not os.path.exists(args.explorer):
        print("computing explorer scans ...")
        explorer = compute_scans(ctx, args.explorer)
    else:
        with open(args.explorer) as f: explorer = json.load(f)
    if args.towers or not os.path.exists(args.towers_data):
        print("computing the tower data ...")
        towers_data = compute_towers(args.towers_data)
    else:
        with open(args.towers_data) as f: towers_data = json.load(f)
    labels = read_aux(args.aux)
    guide = build_guide()

    claims = {}
    for cid, c in CLAIMS.items():
        claims[cid] = {"id": cid, "title": c.title, "statement": c.statement, "paper": c.paper,
                       "paper_number": labels.get(c.paper) if c.paper else None, "how": c.how,
                       "live": c.live, "cost": c.cost, "section": c.section, "source": claim_source(c),
                       "module": "e8defects/claims.py", "recorded": results.get(cid)}
    sections = [dict(s, claims=[cid for cid, c in CLAIMS.items() if c.section == sid]) for sid, s in SECTIONS.items()]
    library = {}
    pkg = os.path.join(ROOT, "e8defects")
    for name in ["__init__.py", "arith.py", "quiver.py", "morphisms.py", "pretty.py", "e8.py", "report.py",
                 "claims.py", "explore.py", "runner.py", "guidefile.py", "towers.py"]:
        with open(os.path.join(pkg, name)) as f: library[f"e8defects/{name}"] = f.read()
    sizes = {f"{a},{b}": sum(ring_mul(CONTENT[a], CONTENT[b])) for a in range(1, 9) for b in range(1, 9)}
    env = rec.get("environment", {})
    recorded_note = (f"{rec.get('date', 'not recorded')}, python-flint {env.get('python_flint', '?')}, "
                     f"{env.get('modulus_bits', '?')}-bit primes") if rec.get("date") else "no recorded outputs yet"
    data = {"meta": {"recorded_date": rec.get("date"), "environment": env, "commit": rec.get("commit"),
                     "built": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")},
            "config": {"pyodide_url": args.pyodide_url, "flint": args.flint.split(",") if args.flint else FLINT,
                       "plotly_url": args.plotly_url},
            "sections": sections, "claims": claims, "nodes": node_data(ctx), "explorer": explorer,
            "sizes": sizes, "library": library, "guide": guide, "towers": towers_data}

    web = os.path.join(ROOT, "web")
    read = lambda n: open(os.path.join(web, n), encoding="utf-8").read()
    html = read("template.html")
    nrec = sum(1 for c in claims.values() if c["recorded"])
    build_info = (f"Built {data['meta']['built']} from e8defects; {nrec} of {len(claims)} checks recorded "
                  f"({recorded_note}). Python in the browser: Pyodide (WebAssembly) with numpy and python-flint; "
                  f"3d plot: plotly.js.")
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    for key, val in [("{{STYLE}}", read("style.css")), ("{{APP}}", read("app.js")), ("{{WORKER}}", read("worker.js")),
                     ("{{KATEX_URL}}", args.katex_url), ("{{DOCS_URL}}", "docs/code-walkthrough.pdf"),
                     ("{{RECORDED}}", recorded_note), ("{{BUILD_INFO}}", build_info), ("{{DATA}}", payload)]:
        html = html.replace(key, val)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f: f.write(html)
    export_defects(ctx, [os.path.join(ROOT, "data"), os.path.join(os.path.dirname(os.path.abspath(args.out)), "data")])
    docs_out = os.path.join(os.path.dirname(os.path.abspath(args.out)), "docs")
    os.makedirs(docs_out, exist_ok=True)
    for n in ["code-walkthrough.pdf"]:
        src = os.path.join(ROOT, "docs", n)
        if os.path.exists(src): shutil.copy(src, os.path.join(docs_out, n))
    print(f"wrote {args.out} ({len(html) / 1024:.0f} kB; {nrec}/{len(claims)} claims recorded)")

if __name__ == "__main__":
    main()
