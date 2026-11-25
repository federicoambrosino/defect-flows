#!/usr/bin/env python3
"""
Build the companion website: a landing page and one interactive page per model.

    site/index.html        landing page
    site/e8/index.html     E8: (1,2)-perturbed Ising defects (§6.2 and appendix)    package e8defects
    site/e7/index.html     E7: (1,2)-perturbed tricritical Ising defects            package e7defects

    python run_all.py --record [--model e8|e7] [--node4]   # record the outputs first
    python build_site.py                                   # then build every page
    python build_site.py --model e7                        # one page (and the landing page)
    python build_site.py --scans                           # (re)compute the recorded E8 explorer scans
    python build_site.py --towers                          # (re)compute the E8 tower data (E7 is computed on the fly)
    python build_site.py --aux path/to/paper.aux           # show the paper's equation numbers

Each page is a single self-contained HTML file (plus data/ and docs/): the Python sources, the statements and the
recorded outputs are embedded, and KaTeX, Pyodide and plotly are loaded from a CDN.  The pages work from a web server
(e.g. GitHub Pages) and when opened directly from disk; they link to each other with relative links.
"""
import argparse, datetime, html as _html, inspect, json, os, re, shutil, sys, textwrap, time
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

PYODIDE_URL = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/"
KATEX_URL = "https://cdn.jsdelivr.net/npm/katex@0.19.1/dist/"
PLOTLY_URL = "https://cdn.jsdelivr.net/npm/plotly.js-dist-min@4.1.1/plotly.min.js"
FLINT = ["python-flint==0.9.0",
         "https://files.pythonhosted.org/packages/2f/6b/660e6982354b07080fc23459b0e30e02b84076dc7876c48de07e30e1da4b/"
         "python_flint-0.9.0-cp314-cp314-pyemscripten_2026_0_wasm32.whl"]
PAPER = ("F. Ambrosino, A. Konechny, I. Runkel, G. M. T. Watts, "
         "<em>Infrared fixed points of defect flows from fusing relations</em>")
MODELS = ["e8", "e7"]
LABEL = {"e8": "E<sub>8</sub> · Ising", "e7": "E<sub>7</sub> · tricritical Ising"}
SCAN_PAIRS = [(8, 8), (8, 1), (8, 7), (8, 2), (8, 6), (8, 3), (8, 5), (1, 1), (1, 7), (1, 2), (1, 6), (1, 3),
              (7, 7), (7, 2), (7, 6), (2, 2)]

# ----------------------------------------------------------------------------------------------
# common
# ----------------------------------------------------------------------------------------------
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

def load_json(path, default):
    if os.path.exists(path):
        with open(path) as f: return json.load(f)
    return default

def recorded_note(rec):
    env = rec.get("environment", {})
    return (f"{rec.get('date', 'not recorded')}, python-flint {env.get('python_flint', '?')}, "
            f"{env.get('modulus_bits', '?')}-bit primes") if rec.get("date") else "no recorded outputs yet"

def claims_payload(CLAIMS, SECTIONS, results, labels, module):
    claims = {}
    for cid, c in CLAIMS.items():
        claims[cid] = {"id": cid, "title": c.title, "statement": c.statement, "paper": c.paper,
                       "paper_number": labels.get(c.paper) if c.paper else None, "how": c.how,
                       "live": c.live, "cost": c.cost, "section": c.section, "source": claim_source(c),
                       "module": module, "recorded": results.get(cid)}
    sections = [dict(s, claims=[cid for cid, c in CLAIMS.items() if c.section == sid]) for sid, s in SECTIONS.items()]
    return claims, sections

def library(package, names):
    out = {}
    for name in names:
        with open(os.path.join(ROOT, package, name)) as f: out[f"{package}/{name}"] = f.read()
    return out

def nav(model):
    links = ['<a href="../index.html">all pages</a>']
    for m in MODELS:
        cls = ' class="here"' if m == model else ""
        links.append(f'<a{cls} href="../{m}/index.html">{LABEL[m]}</a>')
    return " ".join(links)

def render(model, data, texts, out_path, args):
    web = os.path.join(ROOT, "web")
    read = lambda n: open(os.path.join(web, n), encoding="utf-8").read()
    page = read("template.html")
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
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

def method_box(search, rec_note):
    return f'''        <div class="method">
          <div><b>Search</b>{search}</div>
          <div><b>Certify</b>Every identity a statement rests on is then proved exactly: denominators cleared, coefficients bounded by $B$,
            vanishing checked modulo independent primes until their product exceeds $2B$. A wrong search can only cause a retry.</div>
          <div><b>Run</b>The outputs shown were recorded with the native code ({rec_note}). <em>Run</em> re-executes a check in
            your browser: Pyodide (Python in WebAssembly) with numpy and python-flint, started on first use. If it does not
            start from a page opened from disk, serve the folder (<code>python3 -m http.server</code> in <code>site/</code>).</div>
        </div>'''

TOWER_BOX = [
    "Blue: $c=M_a$, the leading exponential in $S_0$. Red: $c=w\\,M_a$, {red}. Coloured: somewhere in its window, the least "
    "suppressed tower other than blue and red, i.e. a prediction of which towers TCSA sees first{tcsa}. Grey: all other "
    "sub-leading towers. Here $M_a$ is the mass at node $a$: {masses}.{extra}",
    "The menu selects the {what}; drag to rotate. The buttons give the orthographic projections: $(\\theta,\\mathrm{{Im}}\\,f)$ "
    "is the eye, $(\\theta,\\mathrm{{Re}}\\,f)$ shows the suppression, and $(\\mathrm{{Re}}\\,f,\\mathrm{{Im}}\\,f)$ is the view "
    "along $\\theta$, where each tower is an arc of a circle (axes not to scale there). Hover over a curve for $c/M_a$, its "
    "sectors and {hover}.",
]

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
    dynkin = {"nodes": [1, 2, 3, 4, 5, 6, 7, 8], "order": [8, 1, 7, 2, 6, 3, 5, 4], "first": 8, "odd": [],
              "pos": {1: [55, 62], 3: [157, 62], 4: [259, 62], 5: [361, 62], 6: [463, 62], 7: [565, 62], 8: [667, 62], 2: [259, 152]},
              "edges": [list(e) for e in E8_EDGES], "note": ["Bourbaki labels; node 8 = D₁₊σ", "click a node for its data"]}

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
        print("computing the E8 tower data (about 1.5 min) ...")
        t = time.time()
        towers = TW.plot_data(TW.march())
        with open(tow_path, "w") as f: json.dump(towers, f, separators=(",", ":"))
        print(f"  towers: {[(v['key'], len(v['towers'])) for v in towers['variants']]}   ({time.time() - t:.1f}s)")
    else:
        towers = load_json(tow_path, None)
    ntw = [len({(r[0], r[1]) for r in v["towers"]}) for v in towers["variants"]]     # rows are pieces of towers
    n8 = ntw[0]
    towers.update({
        "box_html": [TOWER_BOX[0].format(red="$w=e^{-16\\pi i/15}$, the same exponential continued once around $\\lambda=0$",
                                         tcsa=" (in the eye figure of the paper the colours are the TCSA-identified towers instead)",
                                         masses="$M_8=m_1$, $M_1=m_2$, $M_7=m_3$",
                                         extra=" Every tower here has IR defect $k\\,\\mathcal D_1$: the $E_8$ T-system has no "
                                               "twist, so the seed and every step produce only multiples of the identity defect. For "
                                               "$\\mathcal D_{1+\\sigma}$, $k=1$ except for one tower with $k=2$; for the other two "
                                               "defects $k$ goes up to 8, and for $\\mathcal D_{1+2\\sigma+\\epsilon}$ it jumps at a "
                                               "ray on 17 towers (drawn in pieces). The colours therefore mark the role of a tower, "
                                               "not its IR defect; on the $E_7$ page they are the IR defects."),
                     TOWER_BOX[1].format(what="defect", hover="its IR defect")],
        "summary": f"Towers: D(1+σ) {n8} (blue, red and {n8 - 2} sub-leading), D(1+σ+ε) {ntw[1]}, "
                   f"D(1+2σ+ε) {ntw[2]}. Data: recorded/e8/towers.json, computed by "
                   "e8defects/towers.py and checked by (towers) and (march) below.",
        "legend_title": "every tower has IR defect k D<sub>1</sub>",
        "annotation": "Drag to rotate; the buttons on the right give the exact (orthographic) projections.<br>"
                      "Click a legend entry to hide or show those towers, double-click to show only them."})

    labels = read_aux(args.aux)
    claims, sections = claims_payload(CLAIMS, SECTIONS, rec.get("results", {}), labels, "e8defects/claims.py")
    lib = library("e8defects", ["__init__.py", "arith.py", "quiver.py", "morphisms.py", "pretty.py", "e8.py", "report.py",
                                "claims.py", "explore.py", "runner.py", "guidefile.py", "towers.py"])
    sizes = {f"{a},{b}": sum(ring_mul(CONTENT[a], CONTENT[b])) for a in range(1, 9) for b in range(1, 9)}
    data = {"meta": meta(rec, "e8", "matrices too large to display: see data/e8_defects_paper_gauge.json (or .wl)"),
            "config": config(args, "e8defects"), "sections": sections, "claims": claims, "nodes": nodes, "dynkin": dynkin,
            "explorer": explorer, "sizes": sizes, "library": lib, "guide": guide, "towers": towers}
    note = recorded_note(rec)
    nrec = sum(1 for c in claims.values() if c["recorded"])
    texts = {
        "title": "The E8 T-system from perturbed Ising defects — interactive companion",
        "h1": "The E<sub>8</sub> T-system from perturbed Ising defects",
        "sub": f"Interactive companion to §6.2 and the appendix of {PAPER}. Every statement below comes with the Python code that checks it.",
        "intro": '''        <p class="lead intro">Section 6.2 of the paper builds eight defects of the $(1,2)$-perturbed Ising model from
          $\\mathcal D_{1+\\sigma}(\\lambda)$ by seven fusing relations, shows that $T_a(u)=\\mathcal D_{X_a}(\\zeta^{u/2}\\lambda)$ satisfy the
          $E_8$ T-system, and reads off the masses of Zamolodchikov's $E_8$ theory. This page lists every computational statement
          of that section and of the appendix, each with the code that checks it and the output of that code.</p>
''' + method_box("Morphisms of quiver representations (embeddings, quotients, isomorphisms) are found by linear algebra "
                 "modulo primes $p\\equiv1$ mod 32, at the 16 roots of $x^{16}+1$, and lifted to exact matrices over $\\mathbb Q(e^{i\\pi/16})$.", note) + '''
        <p class="intro">The method is described in detail in <a href="docs/code-walkthrough.pdf">docs/code-walkthrough.pdf</a>. Nodes are labelled
          as in Bourbaki: the fundamental defect $\\mathcal D_{1+\\sigma}$ sits at node 8 and carries the lightest mass $m_1$.</p>''',
        "guide_intro": '''      <h2>Guide: using the code</h2>
      <p class="intro">A tutorial through the library, following §6.2. Every cell is editable and runs in your browser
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
    dynkin = {"nodes": [1, 3, 4, 5, 6, 7, 2], "order": [7, 1, 2, 6, 3, 5, 4], "first": 7, "odd": [2, 5, 7],
              "pos": {1: [70, 62], 3: [190, 62], 4: [310, 62], 5: [430, 62], 6: [550, 62], 7: [670, 62], 2: [310, 152]},
              "edges": [list(e) for e in E7_EDGES],
              "note": ["Bourbaki labels; node 7 = Dσ", "red: n_a = 1 (σ, σ′ sector)", "click a node for its data"]}

    S = TW.solve()
    towers = TW.plot_data(S)
    cnt = {v["key"]: len(v["towers"]) for v in towers["variants"]}
    nt = {a: len(TW.towers(S["C"][a])) for a in (7, 1, 2)}
    towers.update({
        "box_html": [
            "Colours are IR defects. Blue: $\\mathcal D_1$; the thick blue line is the leading tower $c=M_a$. Red: "
            "$J=\\mathcal D_{\\epsilon''}$; the thick red line is $c=w\\,M_a$, $w=e^{-10\\pi i/9}$, the leading exponential "
            "seen from $-\\lambda$, since $\\mathcal D_{X_a}(-\\lambda)=J^{n_a}\\mathcal D_{X_a}(\\lambda)$. Purple: "
            "$A\\,\\mathcal D_1+B\\,J$ with $A,B>0$. Thicker lines: somewhere in their window the least suppressed tower other "
            "than the two leading ones, a prediction of which towers TCSA sees first. In the sector $J=+1$ a tower counts with "
            "weight $A+B$, in $J=-1$ with $A-B$: red towers enter with a minus sign, and towers with $A=B$ drop out. Here $M_a$ "
            "is the mass at node $a$: $M_7=m_1$, $M_1=m_2$, $M_2=m_3$.",
            TOWER_BOX[1].format(what="defect and the sector $J=\\pm1$",
                                hover="its IR defect and weight; a tower whose IR defect jumps at a ray changes colour there")],
        "summary": (f"Towers on θ ∈ (0, π): D(σ) {nt[7]} (blue, red and {nt[7] - 2} sub-leading; {cnt['7,-1']} survive for J = −1), "
                    f"D(1+ε) {nt[1]}, D(σ+σ′) {nt[2]}. On (π, 2π) the picture repeats with IR defects times J^(n_a). "
                    "Data computed by e7defects/towers.py and checked by (frieze) and (towers) below."),
        "legend_title": "IR defect of the tower",
        "annotation": "Drag to rotate; the buttons on the right give the exact (orthographic) projections.<br>"
                      "Click a legend entry to hide or show those towers, double-click to show only them.",
        "buttons_x": 0.3})

    labels = read_aux(args.aux)
    claims, sections = claims_payload(CLAIMS, SECTIONS, rec.get("results", {}), labels, "e7defects/claims.py")
    lib = library("e7defects", ["__init__.py", "cyclo.py", "gquiver.py", "tim.py", "gmorph.py", "e7.py", "pretty.py",
                                "report.py", "claims.py", "runner.py", "towers.py"])
    data = {"meta": meta(rec, "e7", "matrices too large to display: see data/e7_defects.json"),
            "config": config(args, "e7defects"), "sections": sections, "claims": claims, "nodes": nodes, "dynkin": dynkin,
            "explorer": {}, "sizes": {}, "library": lib, "guide": [], "towers": towers}
    note = recorded_note(rec)
    nrec = sum(1 for c in claims.values() if c["recorded"])
    texts = {
        "title": "The E7 T-system from perturbed tricritical Ising defects — interactive companion",
        "h1": "The E<sub>7</sub> T-system from perturbed tricritical Ising defects",
        "sub": f"Interactive companion to the E<sub>7</sub> subsection of {PAPER}. Every statement below comes with the Python code that checks it.",
        "intro": '''        <p class="lead intro">For the tricritical Ising model perturbed by $\\epsilon=\\phi_{1,2}$, the defect $\\mathcal D_\\sigma(\\lambda)$
          generates by fusion seven indecomposable perturbed defects $T_1,\\dots,T_7$, one for each node of $E_7$. With
          $T_a(u)$ the defect with every coupling rotated by $e^{i\\pi u/20}$ and $J=\\mathcal D_{\\epsilon''}$, they satisfy the twisted
          level-2 T-system $T_a(u+1)T_a(u-1)=J^{\\,n_a}+\\prod_bT_b(u)^{I_{ab}}$, and the IR free energies are the masses of the $E_7$
          scattering theory. This page lists every computational statement behind that, each with the code that checks it,
          and the sub-leading asymptotics that the twisted T-system implies.</p>
''' + method_box("Morphisms of quiver representations (embeddings, quotients, isomorphisms) are found by linear algebra "
                 "modulo primes $p\\equiv1$ mod 40, at the 16 roots of $\\Phi_{40}$, and lifted to exact matrices over $\\mathbb Q(e^{i\\pi/20})$.", note) + '''
        <p class="intro">Nodes are labelled as in Bourbaki: $\\mathcal D_\\sigma$ sits at node 7 and carries the lightest mass $m_1$.
          Nodes $2,5,7$ (red) live on $\\{\\sigma,\\sigma'\\}$ and carry the twist $n_a=1$; nodes $1,3,4,6$ live on the chain
          $1-\\epsilon-\\epsilon'-\\epsilon''$. The method is the same as for $E_8$; see the
          <a href="../e8/docs/code-walkthrough.pdf">code walkthrough</a> of the $E_8$ page.</p>''',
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
# landing page
# ----------------------------------------------------------------------------------------------
def build_landing(out_dir, stats, args):
    web = os.path.join(ROOT, "web")
    page = open(os.path.join(web, "landing.html"), encoding="utf-8").read()
    def st(m):
        s = stats.get(m)
        if not s: return ""
        return f"{s['claims']} statements, {s['ok']} of them passing in the recorded run"
    built = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    for k, v in [("{{PAPER}}", PAPER), ("{{STATS_E8}}", st("e8")), ("{{STATS_E7}}", st("e7")), ("{{BUILT}}", built),
                 ("{{KATEX_URL}}", args.katex_url)]:
        page = page.replace(k, v)
    with open(os.path.join(out_dir, "index.html"), "w", encoding="utf-8") as f: f.write(page)
    print("wrote site/index.html")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=MODELS + ["all"], default="all")
    ap.add_argument("--scans", action="store_true", help="recompute the recorded E8 explorer scans")
    ap.add_argument("--towers", action="store_true", help="recompute the E8 tower data")
    ap.add_argument("--aux", default=None, help="LaTeX .aux file of the paper (equation numbers)")
    ap.add_argument("--out", default=os.path.join(ROOT, "site"), help="output directory")
    ap.add_argument("--pyodide-url", default=PYODIDE_URL)
    ap.add_argument("--katex-url", default=KATEX_URL)
    ap.add_argument("--plotly-url", default=PLOTLY_URL)
    ap.add_argument("--flint", default=None, help="comma-separated micropip specs/URLs for python-flint")
    args = ap.parse_args()
    stats_path = os.path.join(ROOT, "recorded", "pages.json")            # claim counts per page, for the landing page
    stats = load_json(stats_path, {})
    for m in (MODELS if args.model == "all" else [args.model]):
        stats[m] = {"e8": build_e8, "e7": build_e7}[m](args, args.out)
    os.makedirs(args.out, exist_ok=True)
    with open(stats_path, "w") as f: json.dump(stats, f, indent=1)
    build_landing(args.out, stats, args)

if __name__ == "__main__":
    main()
