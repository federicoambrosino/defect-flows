"""
runner.py -- entry points used by the command line (run_all.py) and by the web page (Pyodide).
"""
import json, sys, time, traceback, platform
from .claims import CLAIMS, Context
from .report import Report
from .cyclo import MODULUS_BITS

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
    ctx = ctx or context()
    c = CLAIMS[cid]
    out = Report(echo=echo)
    if echo: print(f"[{cid}] {c.title}"); sys.stdout.flush()
    try:
        c.fn(ctx, out)
    except Exception as e:
        out.check(f"exception: {type(e).__name__}: {e}", False)
        if echo: traceback.print_exc()
    d = out.to_dict(); d["id"] = cid
    if echo: print(f"    -> {'PASS' if d['ok'] else 'FAIL'} in {d['elapsed']:.2f}s"); sys.stdout.flush()
    return d

def run_claim_json(cid):
    return json.dumps(run_claim(cid))
