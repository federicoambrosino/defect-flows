"""
pretty.py -- LaTeX rendering of elements and matrices over K = Q(w), w = e^{i pi/16} = zeta^{1/2}.

Real elements are written in the basis 1, cos(j pi/16) (j = 1..7), with cos(pi/4) = sqrt2/2;
complex elements as r * zeta^{k/2} with r real whenever such a form exists, otherwise as the
shorter of  x + i y  and  sum_k a_k zeta^{k/2}.
"""
from fractions import Fraction as Fr
from .arith import QW, QMat, NW

_COS = {1: r"\cos\tfrac{\pi}{16}", 2: r"\cos\tfrac{\pi}{8}", 3: r"\cos\tfrac{3\pi}{16}",
        5: r"\cos\tfrac{5\pi}{16}", 6: r"\cos\tfrac{3\pi}{8}", 7: r"\cos\tfrac{7\pi}{16}"}

def frac_latex(q):
    q = Fr(q)
    if q.denominator == 1: return str(q.numerator)
    s = "-" if q < 0 else ""
    return rf"{s}\tfrac{{{abs(q.numerator)}}}{{{q.denominator}}}"

def _real_terms(a):
    """a real: a = a_0 + sum_{j=1}^{7} 2 a_j cos(j pi/16); the j = 4 term is sqrt2 * a_4."""
    terms = []
    if a.c[0] != 0: terms.append((a.c[0], None))
    for j in range(1, 8):
        if a.c[j] == 0: continue
        if j == 4: terms.append((a.c[4], "sqrt2"))
        else: terms.append((2 * a.c[j], j))
    return terms

def _term(c, sym):
    """LaTeX of c * sym without its sign; returns (sign, body)."""
    sign = -1 if c < 0 else 1
    c = abs(Fr(c))
    if sym is None:
        return sign, frac_latex(c)
    if sym == "sqrt2":
        if c == 1: return sign, r"\sqrt2"
        if c.numerator == 1 and c.denominator % 2 == 0:
            d = c.denominator // 2
            return sign, (r"\tfrac{1}{\sqrt2}" if d == 1 else rf"\tfrac{{1}}{{{d}\sqrt2}}")
        return sign, frac_latex(c) + r"\sqrt2"
    base = _COS[sym]
    return sign, (base if c == 1 else frac_latex(c) + base)

def _join(parts):
    out = ""
    for i, (sg, body) in enumerate(parts):
        if i == 0: out += ("-" if sg < 0 else "") + body
        else: out += (" - " if sg < 0 else " + ") + body
    return out

def _phase(k):
    """w^k = zeta^{k/2} for k in (-8, 8]"""
    if k == 0: return ""
    if k == 8: return "i"
    if k % 2 == 0:
        e = k // 2
        return r"\zeta" if e == 1 else rf"\zeta^{{{e}}}"
    return rf"\zeta^{{{k}/2}}"

def real_latex(a):
    terms = _real_terms(a)
    if not terms: return "0"
    return _join([_term(c, s) for c, s in terms])

def qw_latex(a):
    """LaTeX for an element of Q(w)."""
    if isinstance(a, (int, Fr)): a = QW(a)
    if a.is_zero(): return "0"
    best = None
    for k in range(-7, 9):
        r = a * QW.w(-k)
        if not r.is_real(): continue
        terms = _real_terms(r)
        key = (len(terms) + (1 if k else 0), abs(k), k < 0)
        if best is None or key < best[0]: best = (key, k, terms)
    if best is not None:
        _, k, terms = best
        ph = _phase(k)
        if not ph: return _join([_term(c, s) for c, s in terms])
        if len(terms) == 1:
            c, s = terms[0]
            sg, body = _term(c, s)
            body = ph if body == "1" else body + ph
            return ("-" if sg < 0 else "") + body
        return "(" + _join([_term(c, s) for c, s in terms]) + ")" + ph
    # no real multiple of a single phase: compare two general forms
    x = (a + a.conj()) * Fr(1, 2)
    y = (a - a.conj()) * QW.w(-8) * Fr(1, 2)
    xy = real_latex(x) + (" + i(" + real_latex(y) + ")" if not y.is_zero() else "")
    parts = []
    for k in range(NW):
        c = a.c[k]
        if c == 0: continue
        kk, cc = (k, c) if k <= 8 else (k - NW, -c)
        ph = _phase(kk)
        sg, body = _term(cc, None)
        parts.append((sg, (ph if body == "1" else body + ph) if ph else body))
    raw = _join(parts)
    return raw if len(raw) <= len(xy) else xy

def mat_latex(M, max_rows=10, max_cols=10):
    """pmatrix of a QMat (or a placeholder for large / empty matrices)."""
    if M.m == 0 or M.n == 0: return r"\varnothing"
    if M.m > max_rows or M.n > max_cols:
        return rf"\text{{({M.m}\(\times\){M.n} matrix)}}"
    if M.m == 1 and M.n == 1: return qw_latex(M.entry(0, 0))
    rows = [" & ".join(qw_latex(M.entry(i, j)) for j in range(M.n)) for i in range(M.m)]
    return r"{\def\arraystretch{1.45}\begin{pmatrix}" + r" \\ ".join(rows) + r"\end{pmatrix}}"

def coupling_latex(u):
    """the coupling zeta^{u/2} lambda, with u taken modulo 32 in (-16, 16]."""
    u = ((u + 15) % 32) - 15
    if u == 0: return r"\lambda"
    if u == 16: return r"-\lambda"
    if u == 8: return r"\zeta^{4}\lambda"
    return _phase(u) + r"\lambda" if -8 < u <= 8 else (rf"\zeta^{{{u // 2}}}\lambda" if u % 2 == 0 else rf"\zeta^{{{u}/2}}\lambda")

def defect_latex(content, u=None):
    """\\mathcal{D}_{content}(zeta^{u/2} lambda)"""
    if content in ("1",): return r"\mathcal{D}_{1}"
    if content == r"\epsilon": return r"\mathcal{D}_{\epsilon}"
    s = rf"\mathcal{{D}}_{{{content}}}"
    return s if u is None else s + "(" + coupling_latex(u) + ")"

def shift_rep(u):
    """representative of u modulo 32 in (-16, 16]"""
    return ((u + 15) % 32) - 15
