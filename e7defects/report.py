"""
report.py -- structured output of a check (items rendered by the web page, plain text on the console).
Text items may contain inline LaTeX between $...$.
"""
import sys, time, re
from .tim import CAT
from .pretty import mat_latex

VTEX = CAT.tex                                     # 1, eps, eps', eps'', sigma, sigma'
def arrow_latex(key):
    t, s = key
    return rf"h_{{{VTEX[t]}{VTEX[s]}}}"

def _plain(s):
    s = s.replace("$", "")
    s = re.sub(r"\\frac\{([^{}]*)\}\{([^{}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\tfrac\{([^{}]*)\}\{([^{}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\mathrm\{([^{}]*)\}", r"\1", s)
    for a, b in [(r"\mathcal D", "D"), (r"\cong", " ~ "), (r"\mathbb C", "C"), (r"\to", " -> "), (r"\in", " in "),
                 (r"\dim", "dim "), (r"\sigma", "s"), (r"\epsilon", "e"), (r"\varphi", "phi"), (r"\sqrt2", "sqrt2"),
                 (r"\cos", "cos"), (r"\pi", "pi"), (r"\lambda", "lambda"), (r"\mu", "mu"), (r"\,", " "), (r"\ ", " "),
                 (r"\le", "<="), (r"\approx", "~"), (r"\Delta", "Delta"), (r"\ne", "!=")]:
        s = s.replace(a, b)
    return s

class Report:
    def __init__(self, echo=True):
        self.items, self.ok, self.echo, self.t0 = [], True, echo, time.time()
    def _print(self, s):
        if self.echo: print(s); sys.stdout.flush()
    def check(self, label, ok, detail=""):
        ok = bool(ok); self.ok = self.ok and ok
        self.items.append({"kind": "check", "label": label, "ok": ok, "detail": detail})
        self._print(f"  [{'PASS' if ok else 'FAIL'}] {_plain(label)}" + (f"   ({detail})" if detail else ""))
        return ok
    def text(self, s):
        self.items.append({"kind": "text", "text": s}); self._print("  " + _plain(s))
    def math(self, latex, caption=None):
        self.items.append({"kind": "math", "latex": latex, "caption": caption})
        if caption: self._print("  " + _plain(caption))
    def table(self, header, rows, caption=None):
        self.items.append({"kind": "table", "header": header, "rows": rows, "caption": caption})
        if caption: self._print("  " + _plain(caption))
        for r in rows: self._print("    " + " | ".join(_plain(str(c)) for c in r))
    def html(self, html, caption=None):
        """a figure (SVG/HTML), drawn by the page as given"""
        self.items.append({"kind": "html", "html": html, "caption": caption})
        if caption: self._print("  " + _plain(caption) + "  [figure]")
    def rep(self, R, title, max_entries=6, note=None):
        """a representation: dimension vector and its arrows (only the non-empty ones)."""
        arrows, large = {}, False
        for key in CAT.arrows:
            M = R.h.get(key)
            if M is None or M.m * M.n == 0: continue
            if M.m > max_entries or M.n > max_entries: large = True; continue
            arrows[arrow_latex(key)] = mat_latex(M, max_entries, max_entries)
        self.items.append({"kind": "rep", "title": title, "dims": list(R.dims), "content": R.content(),
                           "arrows": {} if large else arrows, "labels": {}, "note": note, "large": large})
    def elapsed(self): return time.time() - self.t0
    def to_dict(self): return {"ok": self.ok, "items": self.items, "elapsed": round(self.elapsed(), 3)}
