#!/usr/bin/env python3
"""
Build the companion website: a landing page and one interactive page per model.

    site/index.html        landing page
    site/e8/index.html     E8: (1,2)-perturbed Ising defects                        package e8defects
    site/e7/index.html     E7: (1,2)-perturbed tricritical Ising defects            package e7defects
    site/paper/index.html  paper -> code: the equations of the paper and the checks that cite them

    python run_all.py --record [--model e8|e7] [--node4]   # record the outputs first
    python build_site.py                                   # then build every page
    python build_site.py --model e7                        # one page (and the landing page)
    python build_site.py --scans                           # (re)compute the recorded E8 explorer scans
    python build_site.py --towers                          # (re)compute the E8 tower data (E7 is computed on the fly)

Paper references: claims cite LaTeX labels and texts write \\eqref{label}; both are shown as the paper's numbers, from
paper/labels.json (python paper/extract_labels.py --tex ... --aux ...). site/paper/index.html lists every equation,
table and figure of the sections the website accompanies, with the checks that cite it (paper/coverage.py).

Each page is a single self-contained HTML file (plus data/ and docs/): the Python sources, the statements and the
recorded outputs are embedded, and KaTeX, Pyodide and plotly are loaded from a CDN.  The pages work from a web server
(e.g. GitHub Pages) and when opened directly from disk; they link to each other with relative links.
"""
import argparse, re, datetime, html as _html, inspect, json, os, re, shutil, sys, textwrap, time
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

PYODIDE_URL = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/"
KATEX_URL = "https://cdn.jsdelivr.net/npm/katex@0.19.1/dist/"
PLOTLY_URL = "https://cdn.jsdelivr.net/npm/plotly.js-dist-min@4.1.1/plotly.min.js"
FLINT = ["python-flint==0.9.0",
         "https://files.pythonhosted.org/packages/2f/6b/660e6982354b07080fc23459b0e30e02b84076dc7876c48de07e30e1da4b/"
         "python_flint-0.9.0-cp314-cp314-pyemscripten_2026_0_wasm32.whl"]
PAPER = ("F. Ambrosino, A. Konechny, I. Runkel, G. M. T. Watts, "
         "<em>Infrared fixed points of defect flows from fusion relations</em>")
MODELS = ["e8", "e7", "outlook"]                     # packages; outlook is built as three pages, OUTLOOK below
LABEL = {"e8": "E<sub>8</sub> · Ising", "e7": "E<sub>7</sub> · tricritical Ising", "outlook": "§8 · outlook",
         "outlook-series": "§8 · exceptional series", "outlook-m2q": "§8 · M(2,q)",
         "outlook-a22": "§8 · A<sub>2</sub><sup>(2)</sup> chain"}
OUTLOOK = {"deligne": "outlook-series", "mtwo": "outlook-m2q", "a22": "outlook-a22"}     # first section -> page
SECTION_PAGE = {**OUTLOOK, "a22ex": "outlook-a22"}                                       # every section -> page
NAV = ["e8", "e7"] + list(OUTLOOK.values())

def page_of(model, cid):
    """the page that shows a claim: the package's page, or for outlook the page of the claim's section"""
    if model != "outlook": return model
    from outlook.claims import CLAIMS
    return SECTION_PAGE[CLAIMS[cid].section]
SCAN_PAIRS = [(8, 8), (8, 1), (8, 7), (8, 2), (8, 6), (8, 3), (8, 5), (1, 1), (1, 7), (1, 2), (1, 6), (1, 3),
              (7, 7), (7, 2), (7, 6), (2, 2)]

# ----------------------------------------------------------------------------------------------
# common
# ----------------------------------------------------------------------------------------------
from paper import refs as PR, coverage as COV

KATEX_FIXES = {"\\cal": "\\mathcal", "\\One": "\\mathbb{1}", "\\allowdisplaybreaks": "", "\\tr": "\\mathrm{tr}",
               "\\GWadded": "#1", "\\mbox": "\\text"}
KATEX_DROP = {"\\arraystretch"}                         # KaTeX reads \arraystretch itself: never define it

def katex_macros():
    m = dict(PR.load().get("katex_macros", {}))
    m = {k: v for k, v in m.items() if "node[" not in v and k not in KATEX_DROP}
    m.update(KATEX_FIXES)
    return m

def link_to(prefix):
    """html link of a resolved reference to its entry on the paper page"""
    return lambda lab, shown: f'<a class="pref" href="{prefix}#{_html.escape(lab, quote=True)}">{shown}</a>'

def clean_title(t):
    """a section title of the paper as KaTeX-renderable text"""
    t = re.sub(r"\\texorpdfstring\{((?:[^{}]|\{[^{}]*\})*)\}\{(?:[^{}]|\{[^{}]*\})*\}", r"\1", t or "")
    t = re.sub(r"\\codechecksection\{[^{}]*\}", "", t)
    return PR.resolve(PR.prose(t)).rstrip(".")

def display_tex(tex):
    """the LaTeX of an equation of the paper, ready for KaTeX display mode"""
    t = PR.resolve(tex, math=True)
    t = re.sub(r"\\(allowdisplaybreaks|nonumber|notag)\b", "", t)
    return r"\begin{aligned}" + t + r"\end{aligned}" if "&" in t or "\\\\" in t else t

def cite(lab):
    v = PR.labels().get(lab, {})
    d = {"label": lab, "number": v.get("number"), "kind": v.get("kind")}
    if v.get("tex"): d["tex"] = display_tex(v["tex"])
    if v.get("caption"): d["caption"] = PR.resolve(PR.prose(v["caption"]))
    if v.get("section_titles"): d["where"] = clean_title(v["section_titles"][-1])
    return d

def claim_source(c):
    src = textwrap.dedent(inspect.getsource(c.fn))
    lines = src.splitlines(keepends=True)                 # drop the decorator: statement and
    start = next(i for i, l in enumerate(lines) if l.lstrip().startswith("def "))   # explanation are shown above
    src = "".join(lines[start:])
    if "a" in c.params:
        src = f"# generated for each node; here a = {c.params['a']}\n" + src
    elif c.params:
        src = "# generated for each model; here " + ", ".join(f"{k} = {v}" for k, v in c.params.items()) + "\n" + src
    return src

def load_json(path, default):
    if os.path.exists(path):
        with open(path) as f: return json.load(f)
    return default

def recorded_note(rec):
    if not rec.get("results"):
        return "no recorded outputs yet"
    if rec.get("partial") or not rec.get("source_sha256"):
        return "partial or legacy recording, see individual cards"
    env = rec["environment"]
    return f"{rec['date']}, python-flint {env['python_flint']}, SHA-256 {rec['source_sha256'][:12]}"


def require_release(model, rec):
    """Reject incomplete runs, mixed sources, bad results and changed parameters."""
    from run_all import PACKAGES, source_sha256
    from importlib import import_module
    claims = import_module(PACKAGES[model] + ".claims").CLAIMS
    results = rec.get("results", {})
    digest = source_sha256(model)
    if (set(results) != set(claims) or rec.get("partial", True) or rec.get("source_sha256") != digest
            or not rec.get("date") or not rec.get("environment") or rec.get("selected") is not None
            or (model == "e8" and not rec.get("node4"))):
        raise ValueError(f"Missing, partial or stale {model} run. Run python run_all.py --node4 --record")
    for cid, claim in claims.items():
        item = results[cid]
        stamp = item.get("provenance", {})
        if (item.get("ok") is not True or item.get("id") != cid or stamp.get("parameters") != claim.params
                or any(stamp.get(k) != rec.get(k) for k in
                       ("source_sha256", "date", "environment", "commit", "dirty", "selected", "node4"))
                or not any(i["kind"] == "check" for i in item["items"])
                or any(i["ok"] is not True for i in item["items"] if i["kind"] == "check")):
            raise ValueError(f"Invalid or mixed recording for {model}/{cid}")


def evidence(module, cid):
    """Describe the calculation on this card separately from its paper references."""
    pkg = module.split("/")[0]
    if pkg == "e8defects":
        if cid.startswith("c") and cid[1:].isdigit():
            return "Exact maps for proposed rotations"
        if cid in {"spectra", "pf", "angles", "poles"}:
            return "Numerical comparison"
        if cid in {"generic", "ginv"}:
            return "Exact algebra and numerical samples"
        if cid in {"towers", "march", "couplings", "appendix"}:
            return "Exact algebra and numerical comparisons"
        if cid in {"scan81", "scan88", "orbits", "frieze", "uv", "fund"}:
            return "Finite calculation"
        if cid in {"commute", "groebner", "a22", "t0", "fusion11"}:
            return "Polynomial identity"
        return "Exact maps and invariants"
    if pkg == "e7defects":
        if cid == "orbits":
            return "Finite calculation"
        if cid in {"masses", "triangles", "cat"}:
            return "Numerical comparison"
        if cid in {"scan71", "scan77"}:
            return "Finite scan and modular bounds"
        if cid in {"jsym", "d2", "towers", "data"} or cid.startswith("c") and cid[1:].isdigit():
            return "Exact algebra and numerical comparisons"
        if cid == "comm":
            return "Generic isomorphism"
        if cid in {"quartic", "frieze"}:
            return "Exact Laurent calculation"
        return "Exact maps and invariants"
    if cid == "deligne":
        return "All classical ranks and exceptional data"
    if cid == "rates":
        return "Certified intervals for the stated seed"
    if cid in {"gen4", "gen5"}:
        return "Rational identity with exclusions"
    if cid == "closed":
        return "17 models · general truncation conjectural"
    if cid == "scan":
        return "Polynomial identity in 11 models"
    if cid.startswith(("m", "b")) and "_" in cid:
        return "Exact maps in one row model"
    return "Finite calculation for the listed inputs"


def claims_payload(CLAIMS, SECTIONS, results, module):
    link = link_to("../paper/index.html")
    claims = {}
    for cid, c in CLAIMS.items():
        claims[cid] = {"id": cid, "title": PR.resolve(c.title, link=link), "statement": PR.resolve(c.statement, math=True),
                       "paper": [cite(lab) for lab in c.paper], "how": PR.resolve(c.how, link=link),
                       "live": c.live, "cost": c.cost, "section": c.section, "source": claim_source(c),
                       "module": module, "evidence": evidence(module, cid), "recorded": results.get(cid)}
    sections = [dict(s, title=PR.resolve(s["title"]), intro=PR.resolve(s["intro"], link=link),
                     claims=[cid for cid, c in CLAIMS.items() if c.section == sid]) for sid, s in SECTIONS.items()]
    return claims, sections

def paper_data():
    """what the pages need to resolve references in live output"""
    p = PR.load()["paper"]
    return {"numbers": {k: v["number"] for k, v in PR.labels().items()}, "index": "../paper/index.html",
            "macros": katex_macros(), "commit": p.get("commit", "")[:7], "date": (p.get("date") or "")[:10]}

def library(package, names):
    out = {}
    for name in names:
        with open(os.path.join(ROOT, package, name)) as f: out[f"{package}/{name}"] = f.read()
    return out

def nav(model):
    links = ['<a href="../index.html">all pages</a>']
    for m in NAV:
        cls = ' class="here"' if m == model else ""
        links.append(f'<a{cls} href="../{m}/index.html">{LABEL[m]}</a>')
    cls = ' class="here"' if model == "paper" else ""
    links.append(f'<a{cls} href="../paper/index.html">paper → code</a>')
    return " ".join(links)

def render(model, data, texts, out_path, args):
    web = os.path.join(ROOT, "web")
    read = lambda n: open(os.path.join(web, n), encoding="utf-8").read()
    page = read("template.html")
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    link = link_to("../paper/index.html")
    texts = {k: PR.resolve(v, link=link) for k, v in texts.items()}
    for key, val in [("{{STYLE}}", read("style.css")), ("{{APP}}", read("app.js")), ("{{WORKER}}", read("worker.js")),
                     ("{{KATEX_URL}}", args.katex_url), ("{{NAV}}", nav(model)), ("{{TITLE}}", texts["title"]),
                     ("{{H1}}", texts["h1"]), ("{{SUB}}", texts["sub"]), ("{{INTRO}}", texts["intro"]),
                     ("{{GUIDE_INTRO}}", texts.get("guide_intro", "")), ("{{BUILD_INFO}}", texts["build_info"]),
                     ("{{DATA}}", payload)]:
        page = page.replace(key, val)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f: f.write(page)
    return len(page)

def config(args, package):
    return {"pyodide_url": args.pyodide_url, "flint": args.flint.split(",") if args.flint else FLINT,
            "plotly_url": args.plotly_url, "package": package,
            "plotly_urls": [args.plotly_url, args.plotly_url.replace("https://cdn.jsdelivr.net/npm/", "https://unpkg.com/")]}

def meta(rec, model, large_note):
    return {"recorded_date": rec.get("date"), "environment": rec.get("environment", {}), "commit": rec.get("commit"),
            "built": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
            "large_note": large_note, "run_cmd": f"python run_all.py --model {model}"}

CERTIFY = ("Map identities are certified exactly. We clear denominators, bound coefficients by $B$ and check "
           "vanishing modulo independent primes until their product exceeds $2B$. Other cards state their own scope.")

def method_box(search, rec_note, certify=CERTIFY, search_title="Search"):
    return f'''        <div class="method">
          <div><b>{search_title}</b>{search}</div>
          <div><b>Certify</b>{certify}</div>
          <div><b>Run</b>A pass applies to the inputs and method on that card. Outputs were recorded with the native code ({rec_note}). <em>Run</em> re-executes a check in
            your browser: Pyodide (Python in WebAssembly) with numpy and python-flint, started on first use. If it does not
            start from a page opened from disk, serve the folder (<code>python3 -m http.server</code> in <code>site/</code>).</div>
        </div>'''

TOWER_BOX = [
    "Each curve is one exponent $b$ in its window, drawn as $\\theta\\mapsto(\\theta,\\mathrm{{Im}}\\,\\mathcal E_b,"
    "\\mathrm{{Re}}\\,\\mathcal E_b)$, {energy}. Blue: $b={lead}$, the leading exponential \\eqref{{{leadref}}}. Red: "
    "$b={red}$, {redtext}. Coloured: somewhere in its window, the least suppressed tower other than blue and red, i.e. a "
    "prediction of which towers TCSA sees first{tcsa}. Grey: all other sub-leading towers.{extra}",
    "The menu selects the {what}; drag to rotate. The buttons give the orthographic projections: "
    "$(\\theta,\\mathrm{{Im}}\\,\\mathcal E)$ is the eye, $(\\theta,\\mathrm{{Re}}\\,\\mathcal E)$ shows the suppression, and "
    "$(\\mathrm{{Re}}\\,\\mathcal E,\\mathrm{{Im}}\\,\\mathcal E)$ is the view along $\\theta$, where each tower is an arc of "
    "a circle (axes not to scale there). Hover over a curve for {value}, its window $\\chi_{{n,m}}$ (sectors $n,\\dots,m-1$) "
    "and {hover}.",
]

def pack_towers(v, nsect, mirror=False):
    """the rows [Re, Im, n0, n1, note, colour, dash] of a tower plot, compactly: groups [n0, n1, kind, [Re, Im, note, ...]] with
    Re, Im in units of 1e-4 and tables of kinds (colour, dash) and notes.  mirror: use the reflection n -> nsect-1-n,
    b -> (red/blue) conj(b); a grey tower and its different mirror image are stored once, in `pairs`, and drawn twice."""
    rows = v["towers"]
    kinds, notes, seen = [], [], {}
    def index(table, x):
        k = (id(table), json.dumps(x))
        if k not in seen: seen[k] = len(table); table.append(x)
        return seen[k]
    def add(groups, r):
        kind = index(kinds, [r[5], r[6]]); note = index(notes, r[4])
        groups.setdefault((r[2], r[3], kind), []).extend([round(r[0] * 1e4), round(r[1] * 1e4), note])
    plain, pairs = {}, {}
    if mirror:
        W = next(complex(r[0], r[1]) for r in rows if r[5] == -1) / next(complex(r[0], r[1]) for r in rows if r[5] == -2)
        W /= abs(W)
        v = {**v, "mirror": [W.real, W.imag]}
        key = lambda z, n0, n1, note: (round(z.real * 1e4), round(z.imag * 1e4), n0, n1, note)
        where, used = {}, set()
        grey = [(i, r) for i, r in enumerate(rows) if r[5] is None]
        for i, r in grey: where.setdefault(key(complex(r[0], r[1]), *r[2:5]), []).append(i)
        for i, r in grey:
            if i in used: continue
            z = complex(r[0], r[1]); m = key(W * z.conjugate(), nsect - 1 - r[3], nsect - 1 - r[2], r[4])
            twin = next((k for k in where.get(m, []) if k != i and k not in used), None)     # none: its own image, or rounding
            used.add(i)
            if twin is None: add(plain, r)
            else: used.add(twin); add(pairs, r)
        rows = [r for r in rows if r[5] is not None]
    for r in rows: add(plain, r)
    flat = lambda g: [[*k, x] for k, x in sorted(g.items())]
    return {**{k: x for k, x in v.items() if k != "towers"}, "kinds": kinds, "notes": notes, "rows": flat(plain), "pairs": flat(pairs)}

def unpack_towers(v, nsect):
    """the inverse of pack_towers, as web/app.js does it: [Re, Im, n0, n1, note, colour, dash]"""
    out = []
    for groups, twice in ((v["rows"], False), (v["pairs"], True)):
        for n0, n1, kind, x in groups:
            for i in range(0, len(x), 3):
                z = complex(x[i], x[i + 1]) / 1e4
                out.append([z.real, z.imag, n0, n1, v["notes"][x[i + 2]], *v["kinds"][kind]])
                if twice:
                    m = complex(*v["mirror"]) * z.conjugate()
                    out.append([m.real, m.imag, nsect - 1 - n1, nsect - 1 - n0, v["notes"][x[i + 2]], *v["kinds"][kind]])
    return out

INLINE_TOWERS = 2000                                       # plots with more towers go to files, loaded when selected

def tower_files(towers, page_dir):
    """move the large plots to <page>/towers/<key>.js (scripts, so that they also load from a page opened from disk)"""
    d = os.path.join(page_dir, "towers")
    shutil.rmtree(d, ignore_errors=True)
    for i, v in enumerate(towers["variants"]):
        if v["count"] <= INLINE_TOWERS: continue
        os.makedirs(d, exist_ok=True)
        name = re.sub(r"[^0-9a-z]+", "_", v["key"].replace("-", "m")) + ".js"
        big = {k: v[k] for k in ("kinds", "notes", "rows", "pairs")}
        with open(os.path.join(d, name), "w", encoding="utf-8") as f:
            f.write(f"(window.TOWER_DATA = window.TOWER_DATA || {{}})[{json.dumps(v['key'])}] = "
                    + json.dumps(big, separators=(",", ":"), ensure_ascii=False) + ";\n")
        towers["variants"][i] = {**{k: x for k, x in v.items() if k not in big}, "src": f"towers/{name}"}

# ----------------------------------------------------------------------------------------------
# E8
# ----------------------------------------------------------------------------------------------
def build_e8(args, out_dir):
    from e8defects import claims as C
    from e8defects.claims import CLAIMS, SECTIONS, PROVIDER, Context
    from e8defects.e8 import CONTENT, MASS_INDEX, MASS_CLOSED, NBR, NBR_ORDER, E8_EDGES, masses
    from e8defects.quiver import content_latex
    from e8defects.pretty import qw_latex, defect_latex

    rec_dir = os.path.join(ROOT, "recorded", "e8")
    rec = load_json(os.path.join(rec_dir, "results.json"), {"results": {}})
    ctx = Context()

    def content_text(dims):
        return content_latex(dims).replace(r"\sigma", "σ").replace(r"\epsilon", "ε")

    def ring_mul(a, b):
        a1, s1, e1 = a; a2, s2, e2 = b
        return (a1 * a2 + s1 * s2 + e1 * e2, a1 * s2 + s1 * a2 + s1 * e2 + e1 * s2, a1 * e2 + e1 * a2 + s1 * s2)

    # node panel
    m, _ = masses()
    ctx.require(*range(1, 9))
    nodes = {}
    for a in range(1, 9):
        t1, te = ctx.T[a].loops_sigma()
        tr = lambda M: sum((M.entry(i, i) for i in range(M.m)), C.QW(0))
        nb = " ".join(f"T_{{{b}}}(u)" for b in NBR_ORDER[a])
        rows = [["defect", defect_latex(content_latex(CONTENT[a]), None) + r"(\lambda)", False],
                ["dimension vector", f"({', '.join(map(str, CONTENT[a]))})  on (1, σ, ε)", None],
                ["mass", rf"\begin{{aligned}}\frac{{m_{{{MASS_INDEX[a]}}}}}{{m_1}}&= {MASS_CLOSED[a][0]}\\ &= {m[a]:.5f}\end{{aligned}}", True],
                ["neighbours", ", ".join(map(str, NBR[a])), None],
                ["T-system", rf"T_{{{a}}}(u+1)T_{{{a}}}(u-1)=1+{nb}", True],
                ["loop traces", rf"\begin{{aligned}}\mathrm{{tr}}\,t_1&={qw_latex(tr(t1))}\\ \mathrm{{tr}}\,t_\epsilon&={qw_latex(tr(te))}\end{{aligned}}", True]]
        nodes[a] = {"content_text": content_text(CONTENT[a]), "mass_index": MASS_INDEX[a], "rows": rows,
                    "construct": PROVIDER.get(a), "tsystem": f"t{a}"}
    dynkin = {"nodes": [1, 2, 3, 4, 5, 6, 7, 8], "order": [8, 1, 7, 2, 6, 3, 5, 4], "first": 8, "odd": [], "shaded": [1, 7, 8],
              "pos": {1: [55, 150], 3: [157, 150], 4: [259, 150], 5: [361, 150], 6: [463, 150], 7: [565, 150], 8: [667, 150],
                      2: [259, 58]},
              "edges": [list(e) for e in E8_EDGES],
              "note": [PR.resolve(r"as in Figure \ref{fig:E8} of the paper"),
                       PR.resolve(r"shaded: the defects of §\ref{sec:ising}"), "click a node for its data"]}

    # explorer scans, guide, towers
    exp_path = os.path.join(rec_dir, "explorer.json")
    if args.scans or not os.path.exists(exp_path):
        from e8defects.explore import scan
        print("computing explorer scans ...")
        explorer = {}
        for a, b in SCAN_PAIRS:
            rows = scan(ctx, a, b); explorer[f"{a},{b}"] = rows
            print(f"  scan ({a},{b}): reducible at {[r['delta'] for r in rows if r['irreducible'] is not True]}")
        with open(exp_path, "w") as f: json.dump(explorer, f)
    else:
        explorer = load_json(exp_path, {})
    from e8defects.guidefile import parse
    from e8defects.runner import exec_cell
    guide = parse(os.path.join(ROOT, "guide", "guide.md"))
    for st in guide:
        first = True
        for b in st["blocks"]:
            if b["kind"] != "cell": continue
            b["recorded"] = exec_cell(st["id"], b["code"], reset=first); first = False
            if not b["recorded"]["ok"]: print(f"  guide cell in '{st['title']}' FAILED:\n{b['recorded']['error']}")
    tow_path = os.path.join(rec_dir, "towers.json")
    if args.towers or not os.path.exists(tow_path):
        from e8defects import towers as TW
        print("computing the E8 tower data (about 2 min) ...")
        t = time.time()
        towers = TW.plot_data(TW.march())
        towers["variants"] = [pack_towers(v, towers["nsect"], mirror=True) for v in towers["variants"]]
        with open(tow_path, "w") as f: json.dump(towers, f, separators=(",", ":"))
        print(f"  towers: {[(v['key'], v['count']) for v in towers['variants']]}   ({time.time() - t:.1f}s)")
    else:
        towers = load_json(tow_path, None)
    from e8defects.towers import NAME as TOWER_NAME
    tower_files(towers, os.path.join(out_dir, "e8"))
    n8 = towers["variants"][0]["count"]
    towers.update({
        "box_html": [TOWER_BOX[0].format(
                         energy="$\\mathcal E_b(\\theta)=\\frac{f}{|f_k|}\\,b\\,e^{8i\\theta/15}$ the free energy density of the term "
                                "$N^1_{ink}\\mathcal D_1e^{-fb\\lambda^{8/15}}$ of \\eqref{Ising_sub_exp2} in units of $|f_k|$, $k$ the node "
                                "(for $k=8$ this is Figure \\ref{fig:complete_Sauron}); larger $\\mathrm{Re}\\,\\mathcal E_b$ means more "
                                "suppressed",
                         lead="f_k/f", leadref="eq:E8-leading", red="\\omega^{28}f_k/f",
                         redtext="$\\omega^{28}=e^{-16\\pi i/15}$, the same exponential continued once around $\\lambda=0$ "
                                 "\\eqref{bconj2}",
                         tcsa=" (in Figure \\ref{fig:complete_Sauron} the colours are the TCSA-identified towers instead)",
                         extra=" Here $f_k/f=m_{i(k)}/m_1$ \\eqref{eq:fa-masses}; the menu lists the nodes by mass. Every tower has "
                               "IR defect $N\\,\\mathcal D_1$, $N=N^1_{ink}$: the $E_8$ T-system has no twist, so the seed and every "
                               "step produce only multiples of the identity defect. For $\\mathcal D_{1+\\sigma}$, $N=1$ except for "
                               "one tower with $N=2$; the largest $N$ grows with the mass of the node, up to 3396 at node 4. Except at nodes 8 and 1 it "
                               "jumps at a ray on some towers, which are drawn in pieces. The colours "
                               "therefore mark the role of a tower, not its IR defect; on the $E_7$ page they are the IR defects."),
                     TOWER_BOX[1].format(what="defect", value="$b$ (for $k\\neq8$: $b\\,f/f_k$, the value at $\\theta=0$ of "
                                         "$-\\mathcal E_b$)", hover="its IR defect")],
        "summary": f"Towers: D(1+σ) {n8} (blue, red and {n8 - 2} sub-leading), " +
                   ", ".join(f"D({TOWER_NAME[int(v['key'])]}) {v['count']:,}" for v in towers["variants"][1:]) +
                   ". Data: recorded/e8/towers.json, computed by e8defects/towers.py and checked by (towers) and (march) "
                   "below. All towers are drawn; the larger sets are loaded when selected and may take a few seconds.",
        "legend_title": "every tower has IR defect N D<sub>1</sub>", "buttons_x": 0.29,
        "annotation": "Drag to rotate; the buttons on the right give the exact (orthographic) projections.<br>"
                      "Click a legend entry to hide or show those towers, double-click to show only them."})

    claims, sections = claims_payload(CLAIMS, SECTIONS, rec.get("results", {}), "e8defects/claims.py")
    lib = library("e8defects", ["__init__.py", "arith.py", "quiver.py", "morphisms.py", "pretty.py", "e8.py", "report.py",
                                "claims.py", "explore.py", "runner.py", "guidefile.py", "towers.py", "coxeter.py"])
    sizes = {f"{a},{b}": sum(ring_mul(CONTENT[a], CONTENT[b])) for a in range(1, 9) for b in range(1, 9)}
    data = {"meta": meta(rec, "e8", "matrices too large to display: see data/e8_defects_paper_gauge.json (or .wl)"),
            "config": config(args, "e8defects"), "sections": sections, "claims": claims, "nodes": nodes, "dynkin": dynkin,
            "explorer": explorer, "sizes": sizes, "library": lib, "guide": guide, "towers": towers, "paper": paper_data()}
    note = recorded_note(rec)
    nrec = sum(1 for c in claims.values() if c["recorded"])
    texts = {
        "title": "The E8 T-system from perturbed Ising defects — interactive companion",
        "h1": "The E<sub>8</sub> T-system from perturbed Ising defects",
        "sub": f"Interactive companion to §\\ref{{sec:E8_1}} and §\\ref{{sec:E8_2}} of {PAPER}. Each card comes with "
               "the Python code that checks it, with links to related equations.",
        "intro": '''        <p class="lead intro">Section \\ref{sec:E8_1} of the paper builds eight defects of the $(1,2)$-perturbed Ising model from
          $\\mathcal D_{1+\\sigma}(\\lambda)$ by seven fusion relations, shows that $T_a(u)=\\mathcal D_{X_a}(\\zeta^{u/2}\\lambda)$ satisfy the
          $E_8$ T-system, and reads off the masses of Zamolodchikov's $E_8$ theory; section \\ref{sec:E8_2} derives the sub-leading
          asymptotics from it. Each card shows a calculation, its scope and its output. The rotations are inputs to the construction. The numbers next to each check are related paper references. The
          <a href="../paper/index.html">paper → code</a> page goes the other way.</p>
''' + method_box("Morphisms of quiver representations (embeddings, quotients, isomorphisms) are found by linear algebra "
                 "modulo primes $p\\equiv1$ mod 32, at the 16 roots of $x^{16}+1$, and lifted to exact matrices over $\\mathbb Q(e^{i\\pi/16})$.", note) + '''
        <p class="intro">The method is described in detail in <a href="docs/code-walkthrough.pdf">docs/code-walkthrough.pdf</a>. It was written for
          earlier scripts, so its commands no longer apply: <code>e8core.py</code> is now <code>arith.py</code>, <code>e8quiver.py</code> is
          <code>quiver.py</code>, <code>e8modular.py</code> is <code>morphisms.py</code> and <code>ising_e8.py</code> is <code>claims.py</code>. Nodes are labelled
          as in Bourbaki: the fundamental defect $\\mathcal D_{1+\\sigma}$ sits at node 8 and carries the lightest mass $m_1$.</p>''',
        "guide_intro": '''      <h2>Guide: using the code</h2>
      <p class="intro">A tutorial through the library, following §\\ref{sec:E8_1}. Every cell is editable and runs in your browser
        (the first run starts the Python engine); the output shown is the recorded one until you press <em>Run</em>.
        Cells of the same step share their variables; running a later cell first runs the earlier ones. <code>show(...)</code>
        renders its arguments as one formula (strings are LaTeX; numbers, elements and matrices of $\\mathbb Q(w)$ are converted),
        and a defect as a card. The same cells run as tests in <code>tests/</code>.</p>''',
        "build_info": (f"Built {data['meta']['built']} from e8defects; {nrec} of {len(claims)} checks recorded ({note}). "
                       "Python in the browser: Pyodide (WebAssembly) with numpy and python-flint; 3d plot: plotly.js."),
    }
    size = render("e8", data, texts, os.path.join(out_dir, "e8", "index.html"), args)

    # coupling data and docs
    P = {a: ctx.T[a].to_paper_gauge() for a in range(1, 9)}
    conv = ("paper gauge (h_{sigma eps} of the unitary gauge divided by 2); reference coupling lambda = 1; "
            "entry = (sum_k planes[k][i] w^k)/den, w = exp(i pi/16), row-major; "
            "D_a(lambda): multiply the arrows into sigma (sigma<-1, sigma<-eps) by lambda")
    js = json.dumps({"conventions": conv, "nodes": {str(a): P[a].to_json() for a in sorted(P)}})
    def wl_q(q):
        t = [f"({x.numerator}/{x.denominator}) w^{k}" for k, x in enumerate(q.c) if x != 0]
        return "(" + (" + ".join(t) if t else "0") + ")"
    wl = ["(* E8 defects of the Ising model, paper gauge; w = Exp[I Pi/16]; D_a[lam]: multiply arrows into sigma by lam *)",
          "E8Defects = <|"]
    items = []
    for a in sorted(P):
        arr = []
        for key, nm in [((0, 1), "1<-sigma"), ((1, 0), "sigma<-1"), ((1, 2), "sigma<-eps"), ((2, 1), "eps<-sigma")]:
            M = P[a].h[key]
            rows = ["{" + ",".join(wl_q(M.entry(i, j)) for j in range(M.n)) + "}" for i in range(M.m)]
            arr.append(f'"{nm}" -> {{' + ",".join(rows) + "}")
        items.append(f'  {a} -> <|"dims" -> {{{",".join(map(str, P[a].dims))}}}, ' + ", ".join(arr) + "|>")
    wl.append(",\n".join(items)); wl.append("|>;")
    for d in [os.path.join(ROOT, "data", "e8"), os.path.join(out_dir, "e8", "data")]:
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "e8_defects_paper_gauge.json"), "w") as f: f.write(js)
        with open(os.path.join(d, "e8_defects_paper_gauge.wl"), "w") as f: f.write("\n".join(wl) + "\n")
    os.makedirs(os.path.join(out_dir, "e8", "docs"), exist_ok=True)
    src = os.path.join(ROOT, "docs", "code-walkthrough.pdf")
    if os.path.exists(src): shutil.copy(src, os.path.join(out_dir, "e8", "docs", "code-walkthrough.pdf"))
    print(f"wrote site/e8/index.html ({size / 1024:.0f} kB; {nrec}/{len(claims)} claims recorded)")
    return {"claims": len(claims), "recorded": nrec, "ok": sum(1 for c in claims.values() if c["recorded"] and c["recorded"]["ok"])}

# ----------------------------------------------------------------------------------------------
# E7
# ----------------------------------------------------------------------------------------------
def build_e7(args, out_dir):
    from e7defects.claims import CLAIMS, SECTIONS, PROVIDER, Context, invariants, content
    from e7defects.e7 import CONTENT, MASS_INDEX, MASS_CLOSED, QDIM_CLOSED, NBR, NBR_ORDER, TWIST, E7_EDGES, masses, qdims
    from e7defects import towers as TW

    rec = load_json(os.path.join(ROOT, "recorded", "e7", "results.json"), {"results": {}})
    ctx = Context()
    VN = ["1", "ε", "ε′", "ε″", "σ", "σ′"]
    def content_text(dims):
        out = []
        for n, v in zip(dims, VN):
            if n: out.append(v if n == 1 else f"{n}{v}" if v != "1" else str(n))
        return "+".join(out)
    m, _ = masses(); g = qdims(); inv = invariants(ctx)
    nodes = {}
    for a in range(1, 8):
        nb = "".join(f"T_{{{b}}}(u)" for b in NBR_ORDER[a])
        rows = [["defect", rf"T_{{{a}}}=\mathcal D_{{{content(CONTENT[a])}}}", False],
                ["dimension vector", f"({', '.join(map(str, CONTENT[a]))})  on (1, ε, ε′, ε″, σ, σ′)", None],
                ["mass", rf"\begin{{aligned}}\frac{{m_{{{MASS_INDEX[a]}}}}}{{m_1}}&={MASS_CLOSED[a][0]}\\&={m[a]:.5f}\end{{aligned}}", True],
                ["quantum dimension", rf"g_{{{a}}}={QDIM_CLOSED[a]}={g[a]:.5f}", False],
                ["neighbours", ", ".join(map(str, NBR[a])), None],
                ["T-system", rf"T_{{{a}}}(u+1)T_{{{a}}}(u-1)={'J' if TWIST[a] else '1'}+{nb}", True],
                ["invariants at u = 0", r"\begin{aligned}" + r"\\".join(f"{k}&={v}" for k, v in inv[a]) + r"\end{aligned}", True]]
        nodes[a] = {"content_text": content_text(CONTENT[a]), "mass_index": MASS_INDEX[a], "rows": rows,
                    "construct": PROVIDER.get(a), "tsystem": f"t{a}"}
    dynkin = {"nodes": [1, 3, 4, 5, 6, 7, 2], "order": [7, 1, 2, 6, 3, 5, 4], "first": 7, "odd": [2, 5, 7], "shaded": [1, 6, 7],
              "pos": {1: [70, 150], 3: [190, 150], 4: [310, 150], 5: [430, 150], 6: [550, 150], 7: [670, 150], 2: [310, 58]},
              "edges": [list(e) for e in E7_EDGES],
              "note": [PR.resolve(r"as in Figure \ref{fig:E7} of the paper"),
                       PR.resolve(r"shaded: the defects of §\ref{sec:TCIM}"),
                       "double circles: n_a = 1 (σ, σ′ sector)", "click a node for its data"]}

    S = TW.solve()
    towers = TW.plot_data(S)
    cnt = {v["key"]: len(v["towers"]) for v in towers["variants"]}
    nt = {int(v["key"].split(",")[0]): v["count"] for v in towers["variants"]}
    towers["variants"] = [pack_towers(v, towers["nsect"]) for v in towers["variants"]]
    tower_files(towers, os.path.join(out_dir, "e7"))
    towers.update({
        "box_html": [
            "Each curve is one exponent $b$ of a term $e^{f_7b\\lambda^{10/9}}(A\\,\\mathcal D_1+B\\,J)$ in its window, drawn as "
            "$\\theta\\mapsto(\\theta,\\mathrm{Im}\\,\\mathcal E_b,\\mathrm{Re}\\,\\mathcal E_b)$ with "
            "$\\mathcal E_b(\\theta)=-\\frac{f_7}{f_a}\\,b\\,e^{10i\\theta/9}$, the free energy density of the term in units "
            "of $f_a$ (conventions of \\eqref{eq:E7-leading}, $f_a>0$); larger $\\mathrm{Re}\\,\\mathcal E_b$ means more "
            "suppressed. Colours are IR defects. Blue: $\\mathcal D_1$; the thick blue line is the leading tower $b=f_a/f_7$ "
            "\\eqref{eq:E7-leading}. Red: $J=\\mathcal D_{\\epsilon''}$; the thick red line is $b=\\omega^{16}f_a/f_7$, "
            "$\\omega^{16}=e^{-10\\pi i/9}$, the leading exponential seen from $-\\lambda$, since "
            "$\\mathcal D_{X_a}(-\\lambda)=J^{n_a}\\mathcal D_{X_a}(\\lambda)$. Purple: "
            "$A\\,\\mathcal D_1+B\\,J$ with $A,B>0$. Thicker lines: somewhere in their window the least suppressed tower other "
            "than the two leading ones, a prediction of which towers TCSA sees first. In the sector $J=+1$ a tower counts with "
            "weight $A+B$, in $J=-1$ with $A-B$: red towers enter with a minus sign, and towers with $A=B$ drop out. Here "
            "$f_a/f_7=m_{i(a)}/m_1$ \\eqref{eq:E7-masses}; the menu lists the nodes by mass.",
            TOWER_BOX[1].format(what="defect and the sector $J=\\pm1$",
                                value="$b$ (for $a\\neq7$: $b\\,f_7/f_a$, the value at $\\theta=0$ of $-\\mathcal E_b$)",
                                hover="its IR defect and weight; a tower whose IR defect jumps at a ray changes colour there")],
        "summary": (f"Towers on θ ∈ (0, π): D(σ) {nt[7]} (blue, red and {nt[7] - 2} sub-leading; {cnt['7,-1']} survive for J = −1), "
                    + ", ".join(f"D({TW.NAME[a]}) {nt[a]:,}" for a in TW.NODES[1:]) + ". On (π, 2π) the picture repeats with IR defects times J^(n_a). "
                    "Data computed by e7defects/towers.py and checked by (frieze) and (towers) below."),
        "legend_title": "IR defect of the tower",
        "annotation": "Drag to rotate; the buttons on the right give the exact (orthographic) projections.<br>"
                      "Click a legend entry to hide or show those towers, double-click to show only them.",
        "buttons_x": 0.38})

    claims, sections = claims_payload(CLAIMS, SECTIONS, rec.get("results", {}), "e7defects/claims.py")
    lib = library("e7defects", ["__init__.py", "cyclo.py", "gquiver.py", "tim.py", "gmorph.py", "e7.py", "pretty.py",
                                "report.py", "claims.py", "runner.py", "towers.py", "coxeter.py"])
    data = {"meta": meta(rec, "e7", "matrices too large to display: see data/e7_defects.json"),
            "config": config(args, "e7defects"), "sections": sections, "claims": claims, "nodes": nodes, "dynkin": dynkin,
            "explorer": {}, "sizes": {}, "library": lib, "guide": [], "towers": towers, "paper": paper_data()}
    note = recorded_note(rec)
    nrec = sum(1 for c in claims.values() if c["recorded"])
    texts = {
        "title": "The E7 T-system from perturbed tricritical Ising defects — interactive companion",
        "h1": "The E<sub>7</sub> T-system from perturbed tricritical Ising defects",
        "sub": f"Interactive companion to §\\ref{{sec:E7}} of {PAPER}. Each card comes with the Python code that "
               "checks it, with links to related equations.",
        "intro": '''        <p class="lead intro">For the tricritical Ising model perturbed by $\\epsilon=\\phi_{1,2}$, the defect $\\mathcal D_\\sigma(\\lambda)$
          generates by fusion seven indecomposable perturbed defects $T_1,\\dots,T_7$, one for each node of $E_7$. With
          $T_a(u)$ the defect with every coupling rotated by $e^{i\\pi u/20}$ and $J=\\mathcal D_{\\epsilon''}$, they satisfy the twisted
          level-2 T-system $T_a(u+1)T_a(u-1)=J^{\\,n_a}+\\prod_bT_b(u)^{I_{ab}}$, and the IR free energies are the masses of the $E_7$
          scattering theory. The cards show the scope and results of the individual calculations,
          and the sub-leading asymptotics that the twisted T-system implies (§\\ref{sec:E7} and §\\ref{sec:conclusions}). The numbers next to
          each check are related paper references. The <a href="../paper/index.html">paper → code</a> page goes
          the other way.</p>
''' + method_box("Morphisms of quiver representations (embeddings, quotients, isomorphisms) are found by linear algebra "
                 "modulo primes $p\\equiv1$ mod 40, at the 16 roots of $\\Phi_{40}$, and lifted to exact matrices over $\\mathbb Q(e^{i\\pi/20})$.", note) + '''
        <p class="intro">Nodes are labelled as in Bourbaki: $\\mathcal D_\\sigma$ sits at node 7 and carries the lightest mass $m_1$.
          Nodes $2,5,7$ (red) live on $\\{\\sigma,\\sigma'\\}$ and carry the twist $n_a=1$; nodes $1,3,4,6$ live on the chain
          $1-\\epsilon-\\epsilon'-\\epsilon''$. The method is the same as for $E_8$; see the
          <a href="../e8/docs/code-walkthrough.pdf">code walkthrough</a> of the $E_8$ page, which was written for earlier scripts.</p>''',
        "build_info": (f"Built {data['meta']['built']} from e7defects; {nrec} of {len(claims)} checks recorded ({note}). "
                       "Python in the browser: Pyodide (WebAssembly) with numpy and python-flint; 3d plot: plotly.js."),
    }
    size = render("e7", data, texts, os.path.join(out_dir, "e7", "index.html"), args)

    # coupling data
    ctx.require(*range(1, 7))
    conv = ("tricritical Ising, quiver vertices 0..5 = (1, eps, eps', eps'', sigma, sigma'); arrow 't<-s' is h_{ts}: V_s -> V_t; "
            "reference coupling lambda = 1, T_a(u): multiply every arrow by w^u; entry = (sum_k planes[k][i] w^k)/den, "
            "w = exp(i pi/20), basis w^0..w^15 modulo Phi_40, row-major")
    nd = {str(a): {"dims": list(ctx.T[a].dims), "arrows": {f"{t}<-{s}": M.to_json() for (t, s), M in ctx.T[a].h.items() if M.m * M.n}}
          for a in range(1, 8)}
    for d in [os.path.join(ROOT, "data", "e7"), os.path.join(out_dir, "e7", "data")]:
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "e7_defects.json"), "w") as f: json.dump({"conventions": conv, "nodes": nd}, f)
    print(f"wrote site/e7/index.html ({size / 1024:.0f} kB; {nrec}/{len(claims)} claims recorded)")
    return {"claims": len(claims), "recorded": nrec, "ok": sum(1 for c in claims.values() if c["recorded"] and c["recorded"]["ok"])}

# ----------------------------------------------------------------------------------------------
# §8: outlook
# ----------------------------------------------------------------------------------------------
def outlook_towers():
    """the 3d towers of phi_13 in M(2,q), q = 5..13, computed from the F-polynomials (outlook/cluster.py)"""
    from outlook import cluster as K
    T = K.plot_data()
    n = {v["label"]: len({(r[0], r[1]) for r in v["towers"]}) for v in T["variants"]}
    T.update({
        "after": "rates",
        "box_html": [TOWER_BOX[0].format(
                         energy="$\\mathcal E_b(\\theta)=-\\frac{b}{a_s}\\,e^{i\\alpha\\theta}$, $\\alpha=\\frac q{2(q-2)}$, for the "
                                "term $e^{b\\kappa\\lambda^\\alpha}$ of $\\mathcal D_{(1,s+1)}$ in units of its leading rate $a_s$; "
                                "larger $\\mathrm{Re}\\,\\mathcal E_b$ means more suppressed",
                         lead="a_s", leadref="eq:concl-Fib", red="e^{-2\\pi i\\alpha}a_s",
                         redtext="the same exponential continued once around $\\lambda=0$, leading next to $\\theta=2\\pi$",
                         tcsa="", extra=" Each monomial contributes a term with IR defect "
                                        "$\\mathcal D_1$; for $q=11$ a few appear twice ($2\\mathcal D_1$), see (distinct)."),
                     TOWER_BOX[1].format(what="model and defect", value="$b/a_s$", hover="its IR defect")],
        "summary": "Towers: " + ", ".join(f"{k.replace('  ', ' ')} {v}" for k, v in n.items()) +
                   ". Computed by outlook/cluster.py (plot_data) from the F-polynomials checked by (fpoly) and (rates).",
        "legend_title": "each term contributes D<sub>1</sub> before collecting equal rates",
        "annotation": "Drag to rotate; the buttons on the right give the exact (orthographic) projections.<br>"
                      "Click a legend entry to hide or show those towers, double-click to show only them."})
    return T

OUTLOOK_TEXT = {
    "deligne": dict(
        h1="The exceptional series",
        title="§8: the exceptional series and the adjoint coset field — interactive companion",
        lead="A proposed explanation for the two fundamental defects $\\mathcal D_{1+\\sigma}$ and $\\mathcal D_{1+\\epsilon}$: "
             "in the coset $(G)_1\\times(G)_1/(G)_2$ the level-two null-vector condition holds "
             "exactly on the exceptional series \\eqref{eq:concl-dimg}. With the $D$-series members and the intermediate "
             "algebras of Landsberg and Manivel.",
        compute="The dimension test uses polynomial identities at all classical ranks. The other cards give the "
                "range of each calculation.",
        certify="Exact rational arithmetic throughout.",
    ),
    "mtwo": dict(
        h1="$\\phi_{1,3}$ in $M(2,q)$", h1_html="φ<sub>1,3</sub> in <i>M</i>(2,<i>q</i>)",
        title="§8: φ1,3 in M(2,q): friezes, triangulations, F-polynomials and towers — interactive companion",
        lead="The sub-leading solution of $\\phi_{1,3}$ in $M(2,q)$, for a specified seed. The number of terms with multiplicity in each "
             "sector is a Conway–Coxeter frieze \\eqref{eq:concl-Fib} (the frieze of a triangulation of the $q$-gon), the "
             "exponentials themselves are obtained from $F$-polynomials of type $A_{q-3}$. Their rates are "
             "shown as plots and as towers in 3d.",
        compute="Finite calculations in the stated ranges, including the multiplicity formula through odd $q=101$.",
        certify="Integer Laurent polynomials (FLINT) for the friezes and $F$-polynomials; cyclotomic integers for comparing "
                "exponents. Arb intervals certify the signs. The plots are numerical.",
    ),
    "a22": dict(
        h1="The $A_2^{(2)}$ chain in $M(p,q)$", h1_html="The A<sub>2</sub><sup>(2)</sup> chain in <i>M</i>(<i>p</i>,<i>q</i>)",
        title="§8: the A2(2) chain of φ1,2 in M(p,q) — interactive companion",
        lead="The fusion chain \\eqref{eq:concl-A22} of $X=\\mathcal D_{(1,1)+(1,2)}$ for $\\phi_{1,2}$ in $M(p,q)$, in two parts: "
             "<a href='#sec-a22'>the general story</a>, with what holds in every model and the closed relation of degree $q-1$ on $X$ alone, and "
             "<a href='#sec-a22ex'>the examples</a>, the whole chain worked out in 21 models.",
        compute="The reducibility scan computes a determinant directly over the cyclotomic field. "
                "For the fusion sequences we search for maps modulo primes, as on the $E_8$ and $E_7$ pages.",
        certify="Every identity is then verified exactly over $\\mathbb Q(\\zeta_{4q})$ or, for generic $A$, over "
                "$\\mathbb Q(A)$; the closed relations are polynomial identities over $\\mathbb Z$.",
    ),
}

def build_outlook(args, out_dir):
    """three pages from the one package outlook (one per section), and site/outlook/index.html as a hub that forwards
    the links of the former single page"""
    from outlook.claims import CLAIMS, SECTIONS
    rec = load_json(os.path.join(ROOT, "recorded", "outlook", "results.json"), {})
    claims_all, sections_all = claims_payload(CLAIMS, SECTIONS, rec.get("results", {}), "outlook/claims.py")
    note = recorded_note(rec)
    common = ["__init__.py", "report.py", "claims.py", "runner.py"]
    a22files = ["a22/" + f for f in sorted(os.listdir(os.path.join(ROOT, "outlook", "a22"))) if f.endswith(".py")]
    pages = {}
    for sid, page in OUTLOOK.items():
        T = OUTLOOK_TEXT[sid]
        secs = [x for x in sections_all if SECTION_PAGE[x["id"]] == page]
        claims = {cid: claims_all[cid] for x in secs for cid in x["claims"]}
        # claims.py imports every module, so every page ships the whole package (the worker installs it)
        lib = library("outlook", common + ["deligne.py", "cluster.py", "a22runs.py"] + a22files)
        data = {"meta": meta(rec, "outlook", ""), "config": config(args, "outlook"), "sections": secs, "claims": claims,
                "nodes": {}, "dynkin": None, "explorer": {}, "sizes": {}, "library": lib, "guide": [],
                "towers": outlook_towers() if sid == "mtwo" else None, "paper": paper_data()}
        nrec = sum(1 for c in claims.values() if c["recorded"])
        others = " and ".join(f'<a href="../{OUTLOOK[o]}/index.html">{OUTLOOK_TEXT[o]["h1"]}</a>' for o in OUTLOOK if o != sid)
        texts = {
            "title": T["title"], "h1": T.get("h1_html", T["h1"]),      # the page heading is not typeset
            "sub": f"Interactive companion to §\\ref{{sec:conclusions}} of {PAPER}. Each card comes with the "
                   "Python code that checks it, with links to related equations.",
            "intro": f'        <p class="lead intro">{T["lead"]} The other parts of §\\ref{{sec:conclusions}}: {others}.</p>\n'
                     + method_box(T["compute"], note, search_title="Compute", certify=T["certify"]),
            "build_info": (f"Built {data['meta']['built']} from outlook (section {sid}); {nrec} of {len(claims)} checks "
                           f"recorded ({note}). Python in the browser: Pyodide (WebAssembly) with numpy and python-flint."),
        }
        size = render(page, data, texts, os.path.join(out_dir, page, "index.html"), args)
        print(f"wrote site/{page}/index.html ({size / 1024:.0f} kB; {nrec}/{len(claims)} claims recorded)")
        pages[page] = {"claims": len(claims), "recorded": nrec,
                       "ok": sum(1 for c in claims.values() if c["recorded"] and c["recorded"]["ok"])}
    tot = {k: sum(p[k] for p in pages.values()) for k in ("claims", "recorded", "ok")}
    tot["pages"] = pages
    return tot

def build_outlook_hub(out_dir, args, stats):
    """site/outlook/index.html: the three §8 pages as cards (as on the landing page); a link to #claim-x or #sec-x of the
    former single page goes to its new page"""
    from outlook.claims import CLAIMS
    where = {cid: SECTION_PAGE[c.section] for cid, c in CLAIMS.items()}
    secs = {f"sec-{s}": p for s, p in SECTION_PAGE.items()}
    navlinks = nav("outlook").replace('href="../', 'href="../')
    html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>§8 discussion and outlook — interactive companion</title>
<script>(function () {{
  var W = {json.dumps(where)}, S = {json.dumps(secs)}, h = decodeURIComponent(location.hash.slice(1));
  var p = h.indexOf("claim-") === 0 ? W[h.slice(6)] : S[h];
  if (p) location.replace("../" + p + "/index.html#" + h);
}})();</script>
<link rel="stylesheet" href="{args.katex_url}katex.min.css">
<script defer src="{args.katex_url}katex.min.js"></script>
<script defer src="{args.katex_url}contrib/auto-render.min.js"
  onload="renderMathInElement(document.body, {{delimiters: [{{left: '$', right: '$', display: false}}], throwOnError: false}})"></script>
{landing_style()}
<style>
  .hubnav {{ font-family: var(--sans); font-size: 13px; margin-bottom: 14px; display: flex; flex-wrap: wrap; gap: 6px; }}
  .hubnav a {{ color: #c9c6bd; border: 1px solid #3a4556; border-radius: 999px; padding: 3px 10px; }}
  .hubnav a:hover {{ color: #fff; border-color: #c9c6bd; }}
</style>
</head>
<body>
<header><div class="wrap">
  <nav class="hubnav">{navlinks}</nav>
  <h1>Discussion and outlook</h1>
  <p>§\\ref{{sec:conclusions}} of {PAPER} places the $E_8$ and $E_7$ T-systems in a wider picture. Its checks are on three
    pages; click one.</p>
</div></header>
<div class="wrap">
  <div class="cards">
{outlook_cards(stats, "../")}  </div>
  <p class="papernote"><a href="../paper/index.html#sec-sec:conclusions"><b>Paper → code</b></a>: every equation of
    §\\ref{{sec:conclusions}} with links to related calculations.</p>
</div>
</body></html>
"""
    html = PR.resolve(html)                     # numbers as text: the cards are links, and links cannot nest
    os.makedirs(os.path.join(out_dir, "outlook"), exist_ok=True)
    with open(os.path.join(out_dir, "outlook", "index.html"), "w", encoding="utf-8") as f: f.write(html)
    print("wrote site/outlook/index.html (hub)")

# ----------------------------------------------------------------------------------------------
# landing page
# ----------------------------------------------------------------------------------------------
def outlook_art():
    """the pictures on the three §8 cards, drawn from the data: the exceptional series with dim g; the triangulation of the
    heptagon next to its frieze (M(2,7)); the A2(2) chain of X with its truncation"""
    import math
    from outlook import cluster as K
    # 1. the exceptional series
    alg = [("A₁", 3), ("A₂", 8), ("G₂", 14), ("D₄", 28), ("F₄", 52), ("E₆", 78), ("E₇", 133), ("E₈", 248)]
    xs = [22 + 50.8 * i for i in range(8)]
    o = ['<svg viewBox="0 0 400 112"><g>', f'<line x1="{xs[0]}" y1="56" x2="{xs[-1]}" y2="56"/>']
    for (n, d), x in zip(alg, xs):
        r = 5 + 2.6 * math.log(d)
        hl = ' class="hl"' if n in ("E₇", "E₈") else ""
        o.append(f'<circle cx="{x:.1f}" cy="56" r="{r:.1f}"{hl}/><text x="{x:.1f}" y="{56 - r - 6:.1f}" text-anchor="middle" '
                 f'font-size="15">{d}</text><text x="{x:.1f}" y="106" text-anchor="middle" class="dlab" font-size="19">{n}</text>')
    o.append("</g></svg>")
    series = "".join(o)
    # 2. M(2,7): triangulation and frieze
    q = 7
    t, _ = K.frieze(q, nmax=2 * q); a = K.quiddity(q, t); d, _ = K.triangulate(a)
    poly = K.polygon_svg(q, d, a, size=150)
    poly = re.sub(r'^<svg viewBox="0 0 150 150" width="150" height="150" xmlns="http://www.w3.org/2000/svg" class="poly">', "", poly)[:-6]
    N = q - 3
    val = lambda s_, n: 1 if s_ in (0, N + 1) else t[s_][n]
    fr = []
    for s_ in range(0, N + 2):
        for n in range(1, 12):
            if (s_ + n) % 2: continue
            x, y = 172 + 22.5 * (n - 1), 16 + 22 * s_
            cls = ' class="q"' if s_ == 1 else ' class="b"' if s_ in (0, N + 1) else ""
            fr.append(f'<text x="{x:.1f}" y="{y + 4}" text-anchor="middle"{cls}>{val(s_, n)}</text>')
    poly = poly.replace('font-size="12"', 'font-size="17"').replace('r="3"', 'r="3.5"')
    m2q = (f'<svg viewBox="0 0 400 142"><g transform="translate(-4,-6) scale(1.02)">{poly}</g>'
           f'<g class="frz">{"".join(fr)}</g></svg>')
    # 3. the A2(2) chain
    labs = ["X", "T⁽²⁾", "T⁽³⁾", "…", "T⁽q⁻²⁾"]
    xs = [30, 105, 180, 250, 322]
    o = ['<svg viewBox="0 -4 400 120"><defs><marker id="ah" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="7" markerHeight="7" '
         'orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="#8a909a"/></marker></defs><g>']
    for i in range(4):
        o.append(f'<line x1="{xs[i] + (24 if i != 3 else 14)}" y1="50" x2="{xs[i + 1] - (27 if i != 2 else 14)}" y2="50" marker-end="url(#ah)"/>')
    for i, (l, x) in enumerate(zip(labs, xs)):
        if l == "…": o.append(f'<text x="{x}" y="56" text-anchor="middle" class="dlab" font-size="22">…</text>'); continue
        o.append(f'<circle cx="{x}" cy="50" r="{22 if i < 4 else 28}"{" class=\"hl\"" if i == 0 else ""}/>'
                 f'<text x="{x}" y="56" text-anchor="middle" class="dlab" font-size="{19 if i < 4 else 16}">{l}</text>')
    o.append('<path d="M 346 30 C 398 -4, 398 104, 346 70" fill="none" stroke="#9b3b3b" stroke-width="2" marker-end="url(#ah)"/>'
             '<text x="200" y="108" text-anchor="middle" font-size="15">fuse with X: (C)₁, (C)₂, …   then the chain closes</text>')
    o.append("</g></svg>")
    # inline styles: the card stylesheet sets a font size for svg text, which beats a font-size attribute
    big = lambda h: re.sub(r'font-size="([\d.]+)"', r'style="font-size:\1px"', h)
    return {"{{ART_SERIES}}": big(series), "{{ART_M2Q}}": big(m2q), "{{ART_A22}}": big("".join(o))}

def outlook_cards(stats, root):
    """web/outlook_cards.html with links relative to root ("" on the landing page, "../" on the hub) and the claim counts"""
    html = open(os.path.join(ROOT, "web", "outlook_cards.html"), encoding="utf-8").read().split("-->\n", 1)[1]
    def st(p):
        s = stats.get("outlook", {}).get("pages", {}).get(p)
        return f"{s['claims']} statements, {s['ok']} of them passing in the recorded run" if s else ""
    for k, v in list(outlook_art().items()) + [("{{ROOT}}", root), ("{{STATS_SERIES}}", st("outlook-series")), ("{{STATS_M2Q}}", st("outlook-m2q")),
                 ("{{STATS_A22}}", st("outlook-a22"))]:
        html = html.replace(k, v)
    return html

def landing_style():
    s = open(os.path.join(ROOT, "web", "landing.html"), encoding="utf-8").read()
    return s[s.index("<style>"):s.index("</style>") + len("</style>")]

def build_landing(out_dir, stats, args, coverage=None):
    web = os.path.join(ROOT, "web")
    page = open(os.path.join(web, "landing.html"), encoding="utf-8").read()
    def st(m):
        s = stats.get(m)
        if not s: return ""
        return f"{s['claims']} statements, {s['ok']} of them passing in the recorded run"
    built = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    page = re.sub(r"<!--TEMPLATE-->.*?<!--/TEMPLATE-->\n", "", page, flags=re.S)   # the note shown only in the raw template
    page = page.replace("{{OUTLOOK_CARDS}}", outlook_cards(stats, ""))
    for k, v in [("{{PAPER}}", PAPER), ("{{STATS_E8}}", st("e8")), ("{{STATS_E7}}", st("e7")),
                 ("{{BUILT}}", built),
                 ("{{KATEX_URL}}", args.katex_url), ("{{COVERAGE}}", coverage_summary(coverage))]:
        page = page.replace(k, v)
    page = PR.resolve(page)
    with open(os.path.join(out_dir, "index.html"), "w", encoding="utf-8") as f: f.write(page)
    print("wrote site/index.html")

# ----------------------------------------------------------------------------------------------
# paper -> code
# ----------------------------------------------------------------------------------------------
STATUS_TEXT = {"linked": "linked", "context": "context", "definition": "definition", "argument": "argument in the text",
               "literature": "known result", "numerics": "TCSA numerics", "todo": "not checked yet",
               "unclassified": "unclassified"}

def coverage_summary(r):
    if not r: return ""
    from collections import Counter
    cnt = Counter(x["status"] for x in r["rows"])
    open_ = cnt["todo"] + cnt["unclassified"]
    return (f"{cnt['linked']} of {len(r['rows'])} linked to calculations, {len(r['rows']) - cnt['linked'] - open_} classified separately"
            + (f", {open_} not checked yet" if open_ else ""))

def build_paper(out_dir, args):
    """site/paper/index.html: every equation, table and figure of the sections in scope, with the checks citing it"""
    r = COV.report()
    L, cfg = PR.labels(), COV.config()
    e = _html.escape
    link = link_to("")
    titles = {m: {cid: c.title for cid, c in COV.claims(m)[0].items()} for m in COV.PACKAGES}

    def chk(model, cid):
        t = PR.resolve(titles[model][cid], link=None)
        return f'<a class="chk" href="../{page_of(model, cid)}/index.html#claim-{e(cid)}" title="{e(t)}">{model.upper()} · {e(cid)}</a>'

    def body(row):
        if row.get("tex"):
            return f'<div class="eq">$$ {e(display_tex(row["tex"]))} $$</div>'
        if row.get("caption"):
            return f'<div class="cap">{PR.resolve(PR.prose(row["caption"]), link=link)}</div>'
        return ""

    def entry(row, show_where=False):
        num = {"table": "Table ", "figure": "Figure "}.get(row["kind"], "") + (
            f'({row["number"]})' if row["kind"] == "equation" else row["number"])
        st = row["status"]
        links = " ".join(chk(m, c) for m, c in row["claims"])
        note = PR.resolve(row.get("note", ""), link=link)
        where = f'<div class="where">{e(clean_title(row["section_titles"][-1]))}</div>' if show_where and row.get("section_titles") else ""
        return (f'<div class="pe {st}" id="{e(row["label"], quote=True)}"><div class="pn"><a href="#{e(row["label"], quote=True)}">{num}</a>'
                f'<span class="lab">{e(row["label"])}</span></div><div class="pb">{where}{body(row)}'
                f'<div class="ps"><span class="st {st}">{STATUS_TEXT[st]}</span> {links} <span class="note">{note}</span></div></div></div>')

    # sections in scope, grouped by their sub-sections
    parts = []
    from collections import Counter, OrderedDict
    cnt = Counter(x["status"] for x in r["rows"])
    todo = [x for x in r["rows"] if x["status"] in ("todo", "unclassified")]
    for sc in cfg["scope"]:
        sec = L[sc["section"]]
        rows = [x for x in r["rows"] if sc["section"] in x["sections"] and x["model"] == sc["model"]]
        groups = OrderedDict()
        for x in rows:
            depth = x["sections"].index(sc["section"])
            sub = x["section_titles"][depth + 1] if len(x["section_titles"]) > depth + 1 else ""
            groups.setdefault(sub, []).append(x)
        model_link = f'<a href="../{sc["model"]}/index.html">{LABEL[sc["model"]]} page</a>'
        parts.append(f'<h2 id="sec-{e(sc["section"], quote=True)}"><span id="{e(sc["section"], quote=True)}"></span>§{sec["number"]} {e(clean_title(sec.get("title", "")))}'
                     f' <span class="mlink">{model_link}</span></h2>')
        if not rows:
            parts.append('<p class="intro">This section has no separately labelled equations, figures or tables.</p>')
        for sub, xs in groups.items():
            if sub: parts.append(f'<h3>{e(clean_title(sub))}</h3>')
            parts += [entry(x) for x in xs]

    # labels outside the scope that checks cite
    in_scope = {x["label"] for x in r["rows"]}
    other = OrderedDict()
    context = {lab for note in cfg["notes"].values() for lab in PR.refs_in(note.get("note"))}
    for m in COV.PACKAGES:
        claims, sections = COV.claims(m)
        for sec in sections.values():
            context.update(PR.refs_in(sec["intro"], sec["title"]))
        for cid, c in claims.items():
            context.update(PR.refs_in(c.how, c.title, c.statement))
            for lab in c.paper:
                if lab not in in_scope and lab in L:
                    other.setdefault(lab, []).append((m, cid))
    # Explanatory references in notes and introductions need actual anchors too.
    # So do the references in the captions shown on the page, including those of the entries added here.
    pending = context | in_scope | set(other)
    seen = set()
    while pending:
        lab = pending.pop()
        if lab in seen or lab not in L: continue
        seen.add(lab)
        if lab not in in_scope: other.setdefault(lab, [])
        pending.update(PR.refs_in(L[lab].get("caption")))
    orows = []
    for lab in sorted(other, key=lambda k: (L[k]["line"])):
        v = L[lab]
        if v["kind"] == "section":
            continue
        orows.append(entry({"label": lab, "number": v["number"], "kind": v["kind"], "tex": v.get("tex"),
                            "caption": v.get("caption"), "status": "linked" if other[lab] else "context", "claims": other[lab],
                            "section_titles": [f'§{L[v["sections"][-1]]["number"]} ' + clean_title(L[v["sections"][-1]].get("title", ""))]
                                              if v["sections"] else v["section_titles"]}, show_where=True))
    beyond = "".join(f'<li>{chk(m, cid)} {PR.resolve(t, link=link)}</li>' for m, cid, t in r["beyond"])
    secs_cited = sorted({lab for lab in other if L[lab]["kind"] == "section"}, key=lambda k: L[k]["line"])
    anchors = {sc["section"] for sc in cfg["scope"]}
    def section_id(lab):
        return "" if lab in anchors else f' id="{e(lab, quote=True)}"'
    sec_list = "".join(f'<li{section_id(lab)}>§{L[lab]["number"]} {e(clean_title(L[lab].get("title", "")))} '
                       + " ".join(chk(m, c) for m, c in other[lab]) + "</li>" for lab in secs_cited)

    p = r["paper"]
    summary = ", ".join(f'{cnt[k]} {STATUS_TEXT[k]}' for k in STATUS_TEXT if cnt[k])
    open_items = "".join(f'<li><a href="#{e(x["label"], quote=True)}">({x["number"]})</a> {PR.resolve(x.get("note", ""), link=link)}</li>'
                         for x in todo)
    scope_txt = ", ".join(f'<a href="#sec-{e(sc["section"], quote=True)}">§{L[sc["section"]]["number"]}</a>' for sc in cfg["scope"])
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Paper → code — interactive companion</title>
<link rel="stylesheet" href="{args.katex_url}katex.min.css">
<script defer src="{args.katex_url}katex.min.js"></script>
<script defer src="{args.katex_url}contrib/auto-render.min.js"></script>
<style>
{open(os.path.join(ROOT, "web", "style.css"), encoding="utf-8").read()}
</style>
</head>
<body class="paperpage">
<header class="top"><div class="wrap"><div>
  <nav class="sitenav">{nav("paper")}</nav>
  <h1>Paper → code</h1>
  <div class="sub">Every equation, table and figure of {scope_txt} of {PAPER}, with links to related calculations.</div>
</div></div></header>
<main class="wrap paper-main">
  <p class="lead">A link identifies a calculation that cites the item. Read its scope and assumptions to see
    which part of the statement it supports. {summary}.</p>
  <p class="meta">The main TeX source <code>{e(p.get("file", ""))}</code> has SHA-256
    <code style="overflow-wrap:anywhere">{e(p.get("sha256", "unavailable"))}</code>.
    Numbers come from the compiled paper via <code>paper/extract_labels.py</code>.</p>
  {f'<div class="open"><b>Not checked yet</b><ul>{open_items}</ul></div>' if open_items else ''}
  {''.join(parts)}
  <h2 id="other">Other places in the paper that the checks use</h2>
  <p class="intro">The fusion rule, the fusion relations of the Ising and tricritical Ising models, and the appendix on Ising
    fusion, as far as the checks cite them.</p>
  {''.join(orows)}
  {f'<p class="intro">Cited as whole sections:</p><ul class="plain">{sec_list}</ul>' if sec_list else ''}
  <h2 id="beyond">Beyond the paper</h2>
  <p class="intro">Checks that cite no equation of the paper: results the pages add.</p>
  <ul class="plain">{beyond}</ul>
</main>
<script>
document.addEventListener("DOMContentLoaded", function () {{
  renderMathInElement(document.body, {{ delimiters: [{{ left: "$$", right: "$$", display: true }}, {{ left: "$", right: "$", display: false }}],
    throwOnError: false, strict: "ignore", macros: {json.dumps(katex_macros())} }});
  if (location.hash) {{ const t = document.getElementById(decodeURIComponent(location.hash.slice(1))); if (t) {{ t.scrollIntoView(); t.classList.add("flash"); }} }}
}});
</script>
</body>
</html>
"""
    html = "\n".join(line.rstrip(" \t") for line in html.split("\n"))
    os.makedirs(os.path.join(out_dir, "paper"), exist_ok=True)
    with open(os.path.join(out_dir, "paper", "index.html"), "w", encoding="utf-8") as f: f.write(html)
    print(f"wrote site/paper/index.html ({len(r['rows'])} entries in scope: {summary})")
    return r

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=MODELS + ["all"], default="all")
    ap.add_argument("--scans", action="store_true", help="recompute the recorded E8 explorer scans")
    ap.add_argument("--towers", action="store_true", help="recompute the E8 tower data")
    ap.add_argument("--out", default=os.path.join(ROOT, "site"), help="output directory")
    ap.add_argument("--pyodide-url", default=PYODIDE_URL)
    ap.add_argument("--katex-url", default=KATEX_URL)
    ap.add_argument("--plotly-url", default=PLOTLY_URL)
    ap.add_argument("--flint", default=None, help="comma-separated micropip specs/URLs for python-flint")
    ap.add_argument("--release", action="store_true", help="require complete passing recordings for current sources")
    args = ap.parse_args()
    if args.release:
        if args.model != "all":
            ap.error("--release builds all models together")
        for model in MODELS:
            require_release(model, load_json(os.path.join(ROOT, "recorded", model, "results.json"), {}))
    stats_path = os.path.join(ROOT, "recorded", "pages.json")            # claim counts per page, for the landing page
    stats = load_json(stats_path, {})
    for m in (MODELS if args.model == "all" else [args.model]):
        stats[m] = {"e8": build_e8, "e7": build_e7, "outlook": build_outlook}[m](args, args.out)
    os.makedirs(args.out, exist_ok=True)
    with open(stats_path, "w") as f: json.dump(stats, f, indent=1)
    cov = build_paper(args.out, args)
    build_outlook_hub(args.out, args, stats)
    build_landing(args.out, stats, args, cov)

if __name__ == "__main__":
    main()
