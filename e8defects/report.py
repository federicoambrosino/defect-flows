"""
report.py -- structured output of a check.

A Report collects items (checks, text, displayed formulas, representations, tables) that the
web page renders, and echoes a plain-text version to stdout for the command line.
Text items may contain inline LaTeX between $...$; html items are figures.
"""
import sys, time
from .quiver import ARROWS, VNAME
from .pretty import mat_latex, qw_latex

ARROW_LATEX = {(0, 1): r"h_{1\sigma}", (1, 0): r"h_{\sigma 1}", (1, 2): r"h_{\sigma\epsilon}", (2, 1): r"h_{\epsilon\sigma}"}

def _plain(s):
    """console version of a label with inline LaTeX"""
    import re
    s = s.replace("$", "")
    s = re.sub(r"\\frac\{([^{}]*)\}\{([^{}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\tfrac\{([^{}]*)\}\{([^{}]*)\}", r"(\1)/(\2)", s)
    s = re.sub(r"\\mathrm\{([^{}]*)\}", r"\1", s)
    for a, b in [(r"\mathcal D", "D"), (r"\cong", " ~ "), (r"\mathbb C", "C"), (r"\notin", " not in "), (r"\to", " -> "),
                 (r"\in", " in "), (r"\dim", "dim "), (r"\mathbf 1", "1"), (r"\Delta", "Delta"), (r"\sigma", "s"),
                 (r"\epsilon", "e"), (r"\sqrt2", "sqrt2"), (r"\cos", "cos"), (r"\pi", "pi"), (r"\kappa", "kappa"),
                 (r"\det", "det"), (r"\mu", "mu"), (r"\lambda", "lambda"), (r"\zeta", "zeta"), (r"\,", " "), (r"\ ", " "),
                 (r"\pm", "+-"), (r"\le", "<="), (r"\ge", ">="), (r"\sim", "~"), (r"\approx", "~")]:
        s = s.replace(a, b)
    return s

class Report:
    def __init__(self, echo=True):
        self.items = []
        self.ok = True
        self.echo = echo
        self.t0 = time.time()

    def _print(self, s):
        if self.echo:
            print(s); sys.stdout.flush()

    def check(self, label, ok, detail=""):
        ok = bool(ok)
        self.ok = self.ok and ok
        self.items.append({"kind": "check", "label": label, "ok": ok, "detail": detail})
        self._print(f"  [{'PASS' if ok else 'FAIL'}] {_plain(label)}" + (f"   ({detail})" if detail else ""))
        return ok

    def text(self, s):
        self.items.append({"kind": "text", "text": s})
        self._print("  " + s.replace("$", ""))

    def math(self, latex, caption=None):
        self.items.append({"kind": "math", "latex": latex, "caption": caption})
        if caption: self._print("  " + caption.replace("$", ""))

    def html(self, html, caption=None):
        """a figure (SVG/HTML), drawn by the page as given"""
        self.items.append({"kind": "html", "html": html, "caption": caption})
        if caption: self._print("  " + caption.replace("$", "") + "  [figure]")

    def table(self, header, rows, caption=None):
        """header: list of str; rows: list of lists of str (cells may contain $...$)."""
        self.items.append({"kind": "table", "header": header, "rows": rows, "caption": caption})
        if caption: self._print("  " + caption.replace("$", ""))
        for r in rows: self._print("    " + " | ".join(str(c).replace("$", "") for c in r))

    def rep(self, R, title, max_entries=10, show_labels=True, note=None):
        """display a representation: dimension vector, basis labels and the four arrows."""
        arrows = {}
        small = all(R.h[a].m <= max_entries and R.h[a].n <= max_entries for a in ARROWS)
        if small:
            for a in ARROWS:
                if R.h[a].m * R.h[a].n: arrows[ARROW_LATEX[a]] = mat_latex(R.h[a], max_entries, max_entries)
        labels = {VNAME[v]: R.labels[v] for v in range(3)} if show_labels else {}
        self.items.append({"kind": "rep", "title": title, "dims": list(R.dims), "content": R.content(),
                           "arrows": arrows, "labels": labels, "note": note, "large": not small})

    def elapsed(self):
        return time.time() - self.t0

    def to_dict(self):
        return {"ok": self.ok, "items": self.items, "elapsed": round(self.elapsed(), 3)}
