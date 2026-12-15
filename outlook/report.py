"""
report.py -- structured output of a check (items rendered by the web page, plain text on the console).
Text items may contain inline LaTeX between $...$; html items are SVG/HTML drawn by the page as given.
"""
import sys, time, re

def _plain(s):
    s = s.replace("$", "")
    s = re.sub(r"\\t?frac\{([^{}]*)\}\{([^{}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\(mathrm|text)\{([^{}]*)\}", r"\2", s)
    for a, b in [(r"\mathcal D", "D"), (r"\to", " -> "), (r"\in", " in "), (r"\le", "<="), (r"\ge", ">="), (r"\ne", "!="),
                 (r"\phi", "phi"), (r"\zeta", "zeta"), (r"\,", " "), (r"\ ", " "), (r"\cdot", "*"), (r"\dim", "dim"),
                 (r"\mathfrak g", "g"), (r"\vee", "v"), (r"\sigma", "s"), (r"\epsilon", "e")]:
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
    def math(self, latex, caption=None, collapsed=False, scroll=False):
        it = {"kind": "math", "latex": latex, "caption": caption}
        if collapsed: it["collapsed"] = True
        if scroll: it["scroll"] = True                  # long formulas: shown in a box of fixed height
        self.items.append(it)
        if caption: self._print("  " + _plain(caption))
    def table(self, header, rows, caption=None):
        self.items.append({"kind": "table", "header": header, "rows": rows, "caption": caption})
        if caption: self._print("  " + _plain(caption))
        for r in rows: self._print("    " + " | ".join(_plain(str(c)) for c in r))
    def html(self, html, caption=None):
        self.items.append({"kind": "html", "html": html, "caption": caption})
        if caption: self._print("  " + _plain(caption) + "  [figure]")
    def elapsed(self): return time.time() - self.t0
    def to_dict(self): return {"ok": self.ok, "items": self.items, "elapsed": round(self.elapsed(), 3)}
