"""
pretty.py -- LaTeX rendering of elements and matrices over K = Q(w), w = e^{i pi/20}.

A real element is written, in order of preference, in the bases
    {1, phi}                         (Q(sqrt5), phi = golden ratio)
    {1, phi, sqrt2, sqrt2 phi}       (Q(sqrt2, sqrt5))
    {1, cos(j pi/20), j = 1..7}      (the whole real subfield)
choosing the shortest.  A complex element is written as r e^{i k pi/20} with r real when possible,
otherwise as x + i y.
"""
from fractions import Fraction as Fr
from .cyclo import D
from .tim import F40

W = F40.w
def conj(x):
    out = F40.zero()
    for k, a in enumerate(x.c):
        if a: out = out + W(-k) * a
    return out
def is_real(x): return (x - conj(x)).is_zero()

PHI = W(4) + W(-4)
SQ2 = W(5) + W(-5)
S52 = (W(2) + W(-2)) * (W(4) + W(-4))          # sqrt(5 + 2 sqrt5) = 2 cos(pi/10) * phi
_COSK = {j: (W(j) + W(-j)) * Fr(1, 2) for j in range(1, 8)}
_COSN = {1: r"\cos\tfrac{\pi}{20}", 2: r"\cos\tfrac{\pi}{10}", 3: r"\cos\tfrac{3\pi}{20}", 4: r"\cos\tfrac{\pi}{5}",
         5: r"\cos\tfrac{\pi}{4}", 6: r"\cos\tfrac{3\pi}{10}", 7: r"\cos\tfrac{7\pi}{20}"}
BASES = [
    [(F40.one(), None), (PHI, r"\varphi")],
    [(F40.one(), None), (PHI, r"\varphi"), (SQ2, r"\sqrt2"), (SQ2 * PHI, r"\sqrt2\,\varphi")],
    [(F40.one(), None), (PHI, r"\varphi"), (S52, r"\sqrt{5+2\sqrt5}"), (S52 * PHI, r"\varphi\sqrt{5+2\sqrt5}")],
    [(F40.one(), None)] + [(_COSK[j], _COSN[j]) for j in range(1, 8)],
]

def _solve(x, basis):
    """rational coefficients a with x = sum a_j b_j, or None"""
    cols = [b.c for b, _ in basis]
    n = len(cols)
    A = [[cols[j][i] for j in range(n)] + [x.c[i]] for i in range(D)]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, D) if A[i][c] != 0), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [v * inv for v in A[r]]
        for i in range(D):
            if i != r and A[i][c] != 0:
                f = A[i][c]; A[i] = [vi - f * vr for vi, vr in zip(A[i], A[r])]
        piv.append(c); r += 1
    if any(A[i][n] != 0 for i in range(r, D)): return None
    a = [Fr(0)] * n
    for i, c in enumerate(piv): a[c] = A[i][n]
    return a

def frac_latex(q):
    q = Fr(q)
    if q.denominator == 1: return str(q.numerator)
    s = "-" if q < 0 else ""
    return rf"{s}\tfrac{{{abs(q.numerator)}}}{{{q.denominator}}}"

def _join(parts):
    out = ""
    for i, (sg, body) in enumerate(parts):
        out += (("-" if sg < 0 else "") if i == 0 else (" - " if sg < 0 else " + ")) + body
    return out

def _real_parts(x):
    best = None
    for basis in BASES:
        a = _solve(x, basis)
        if a is None: continue
        parts = []
        for c, (_, sym) in zip(a, basis):
            if c == 0: continue
            sg, c = (-1 if c < 0 else 1), abs(c)
            body = frac_latex(c) if sym is None else (sym if c == 1 else frac_latex(c) + sym)
            parts.append((sg, body))
        if best is None or len(parts) < len(best): best = parts
    return best or []

def real_latex(x):
    p = _real_parts(x)
    return _join(p) if p else "0"

def _phase(k):
    """e^{i k pi/20}, k in (-10, 10]"""
    if k == 0: return ""
    if k == 10: return "i"
    f = Fr(k, 20)
    num = "" if abs(f.numerator) == 1 else str(abs(f.numerator))
    sg = "-" if f < 0 else ""
    return rf"e^{{{sg}{num}\pi i/{f.denominator}}}"

def felem_latex(a):
    if isinstance(a, (int, Fr)): a = F40.const(a)
    if a.is_zero(): return "0"
    best = None
    for k in range(-9, 11):                      # a = r w^k with r real (r may be negative)
        r = a * W(-k)
        if not is_real(r): continue
        parts = _real_parts(r)
        key = (len(parts) + (1 if k else 0), abs(k), k < 0)
        if best is None or key < best[0]: best = (key, k, parts)
    if best is not None:
        _, k, parts = best
        ph = _phase(k)
        if not ph: return _join(parts)
        if len(parts) == 1:
            sg, body = parts[0]
            return ("-" if sg < 0 else "") + (ph if body == "1" else body + r"\," + ph)
        return r"\big(" + _join(parts) + r"\big)\," + ph
    x = (a + conj(a)) * Fr(1, 2)
    y = (a - conj(a)) * W(-10) * Fr(1, 2)
    xy = real_latex(x) + (r" + i\big(" + real_latex(y) + r"\big)" if not y.is_zero() else "")
    parts = []
    for k, c in enumerate(a.c):
        if c == 0: continue
        sg, cc = (-1 if c < 0 else 1), abs(c)
        wk = "w" if k == 1 else rf"w^{{{k}}}"
        parts.append((sg, frac_latex(cc) if k == 0 else (wk if cc == 1 else frac_latex(cc) + wk)))
    raw = _join(parts)
    return raw if len(raw) < len(xy) else xy

def mat_latex(M, max_rows=8, max_cols=8):
    if M.m == 0 or M.n == 0: return r"\varnothing"
    if M.m > max_rows or M.n > max_cols: return rf"\text{{({M.m}\(\times\){M.n} matrix)}}"
    if M.m == 1 and M.n == 1: return felem_latex(M.entry(0, 0))
    rows = [" & ".join(felem_latex(M.entry(i, j)) for j in range(M.n)) for i in range(M.m)]
    return r"{\def\arraystretch{1.45}\begin{pmatrix}" + r" \\ ".join(rows) + r"\end{pmatrix}}"

def coupling_latex(u):
    """the coupling e^{i pi u/20} lambda, u modulo 40"""
    u = ((u + 19) % 40) - 19                     # (-20, 20]
    if u == 0: return r"\lambda"
    if u == 20: return r"-\lambda"
    sg = ""
    if u > 10: u, sg = u - 20, "-"
    elif u <= -10: u, sg = u + 20, "-"
    return sg + _phase(u) + r"\lambda"
