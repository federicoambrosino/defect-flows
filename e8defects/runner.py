"""
runner.py -- entry points used by the command line (run_all.py) and by the web page (Pyodide).
"""
import json, sys, time, traceback, platform
from .claims import CLAIMS, SECTIONS, Context
from .report import Report
from .arith import MODULUS_BITS

_CTX = None

def context():
    global _CTX
    if _CTX is None: _CTX = Context()
    return _CTX

def environment():
    import numpy, flint
    return {"python": platform.python_version(), "platform": sys.platform, "numpy": numpy.__version__,
            "python_flint": flint.__version__, "modulus_bits": MODULUS_BITS}

def run_claim(cid, echo=True, ctx=None):
    """run one check; exceptions are reported as a failed check."""
    ctx = ctx or context()
    c = CLAIMS[cid]
    out = Report(echo=echo)
    if echo:
        print(f"[{cid}] {c.title}"); sys.stdout.flush()
    try:
        c.fn(ctx, out)
    except Exception as e:
        out.check(f"exception: {type(e).__name__}: {e}", False)
        if echo: traceback.print_exc()
    d = out.to_dict()
    d["id"] = cid
    if echo:
        print(f"    -> {'PASS' if d['ok'] else 'FAIL'} in {d['elapsed']:.2f}s"); sys.stdout.flush()
    return d

def run_claim_json(cid):
    return json.dumps(run_claim(cid))

def explore(a, b, delta=None, echo=True):
    """decompose T_a(delta) T_b(0), or scan all delta if delta is None."""
    from .explore import decompose, scan, Decomposer
    ctx = context()
    def progress(r):
        if not echo: return
        tag = "irreducible" if r["irreducible"] else ("reducible: " + r.get("tstatement", "constituents not identified"))
        print(f"  Delta = {r['delta']:2d}: {tag}   ({r['elapsed']:.2f}s)"); sys.stdout.flush()
    if delta is None:
        return scan(ctx, a, b, progress=progress)
    r = decompose(ctx, a, b, delta)
    progress(r)
    return [r]

def explore_json(a, b, delta=None):
    if delta is not None and type(delta).__name__ == "JsNull": delta = None     # JavaScript null
    return json.dumps(explore(int(a), int(b), None if delta is None else int(delta)))

# ----------------------------------------------------------------------------------------------
# guide cells: user-editable code run in a namespace per guide step
# ----------------------------------------------------------------------------------------------
_GUIDE_NS = {}

def _show_factory(rep):
    """show(*args): strings are LaTeX, other arguments are rendered (QW, QMat, Rep, dict of maps, numbers);
    everything in one call becomes one displayed formula, a Rep is shown as a representation card."""
    from .arith import QW, QMat
    from .quiver import Rep, VNAME
    from .pretty import qw_latex, mat_latex
    from fractions import Fraction
    def show(*args):
        parts = []
        for x in args:
            if isinstance(x, Rep):
                if parts: rep.math("".join(parts)); parts = []
                rep.rep(x, f"${x.content()}$" + (f" ({x.name})" if x.name else ""), max_entries=12)
            elif isinstance(x, str): parts.append(x)
            elif isinstance(x, QW): parts.append(qw_latex(x))
            elif isinstance(x, QMat): parts.append(mat_latex(x, 16, 16))
            elif isinstance(x, dict) and all(isinstance(v, QMat) for v in x.values()):
                parts.append(r",\quad ".join(rf"{VNAME.get(k, k)}:\ {mat_latex(v, 16, 16)}" for k, v in x.items() if v.m * v.n))
            elif isinstance(x, (int, Fraction)): parts.append(qw_latex(QW(x)))
            else: parts.append(r"\text{" + str(x).replace("_", r"\_") + "}")
        if parts: rep.math("".join(parts))
    return show

def exec_cell(step, code, reset=False):
    import io, contextlib
    if reset or step not in _GUIDE_NS: _GUIDE_NS[step] = {"__name__": f"guide_{step}"}
    ns = _GUIDE_NS[step]
    rep = Report(echo=False)
    ns["show"] = _show_factory(rep)
    buf = io.StringIO()
    t0 = time.time()
    ok, err = True, None
    try:
        with contextlib.redirect_stdout(buf):
            exec(compile(code, f"<guide:{step}>", "exec"), ns)
    except Exception as e:
        ok = False
        frames = traceback.extract_tb(e.__traceback__)
        lines = [f"cell line {f.lineno}" for f in frames if f.filename.startswith("<guide:")]
        last = frames[-1] if frames else None
        if last is not None and not last.filename.startswith("<guide:"):
            lines.append(f"in {last.filename.split('/')[-1]}, {last.name}()")
        lines.append(f"{type(e).__name__}: {e}")
        err = "\n".join(lines)
    return {"ok": ok, "stdout": buf.getvalue(), "items": rep.items, "error": err, "elapsed": round(time.time() - t0, 3)}

def exec_cell_json(step, code, reset=False):
    return json.dumps(exec_cell(step, code, bool(reset)))
