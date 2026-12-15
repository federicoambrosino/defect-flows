"""
quiver.py -- the Ising (1,2)-perturbation quiver, its representations, and their fusion.

Vertices 0 = 1, 1 = sigma, 2 = epsilon; arrows 1 <-> sigma <-> epsilon.  A representation has
multiplicity spaces V_0, V_1, V_2 and four arrows
    h[(0,1)] : V_1 -> V_0   (h_{1 sigma})        h[(1,0)] : V_0 -> V_1   (h_{sigma 1})
    h[(1,2)] : V_2 -> V_1   (h_{sigma eps})      h[(2,1)] : V_1 -> V_2   (h_{eps sigma})
stored as exact QMat with rows = target and columns = source.

Fusion uses the unitary gauge of the Ising category,
    F^{sss}_s = (1/sqrt2)[[1,1],[1,-1]] (channels 1, eps),  F^{ese}_s = F^{ses}_e = -1, others 1,
    R^{ss}_1 = zeta^{-1}, R^{ss}_e = zeta^3, R^{se}_s = R^{es}_s = -i, R^{ee}_1 = -1,
and the fusion rule (eq. (4.10) of the paper in this gauge)
    f_{uv}|_{(c,d)->(c',d')} = delta_{dd'} F^{s c d}_u[c',v] h^A_{c'c} (x) 1
                              + delta_{cc'} R^{d'c}_u / R^{dc}_v  F^{s d c}_u[d',v] 1 (x) h^B_{d'd} .
The paper's conventions differ from this gauge by h_{sigma eps} -> h_{sigma eps}/2 on every object
(Rep.to_paper_gauge); statements about isomorphism classes are gauge independent.

Every representation carries basis labels (LaTeX strings), so that one can always say which vector
of which fused space a basis vector of a defect comes from.
"""
from fractions import Fraction
from .arith import QW, QMat, qkron, qblock, ONE, ZETA, SQRT2, I_, NW

ARROWS = [(0, 1), (1, 0), (1, 2), (2, 1)]
VNAME = {0: "1", 1: r"\sigma", 2: r"\epsilon"}
FUS = {
    (0, 0): {0}, (0, 1): {1}, (0, 2): {2},
    (1, 0): {1}, (1, 1): {0, 2}, (1, 2): {1},
    (2, 0): {2}, (2, 1): {1}, (2, 2): {0},
}
def N(a, b, c): return 1 if c in FUS[(a, b)] else 0
SIG = 1

_inv_sqrt2 = SQRT2 * Fraction(1, 2)
def F(a, b, c, d, e, f):
    """F^{abc}_d[e,f]: (ab)->e, (bc)->f.  Unitary Ising gauge."""
    assert N(a, b, e) and N(b, c, f) and N(e, c, d) and N(a, f, d), (a, b, c, d, e, f)
    if (a, b, c, d) == (1, 1, 1, 1):
        sign = -1 if (e == 2 and f == 2) else 1
        return _inv_sqrt2 * sign
    if (a, b, c, d) in [(2, 1, 2, 1), (1, 2, 1, 2)]:
        return QW(-1)
    return ONE

def R(a, b, c):
    """R^{ab}_c (unitary gauge)."""
    assert N(a, b, c)
    if a == 0 or b == 0: return ONE
    if (a, b, c) == (1, 1, 0): return QW.w(-2)      # zeta^{-1}
    if (a, b, c) == (1, 1, 2): return QW.w(6)       # zeta^3
    if (a, b) in [(1, 2), (2, 1)]: return -I_       # -i
    if (a, b, c) == (2, 2, 0): return QW(-1)
    raise ValueError

def content_latex(dims):
    """UV content n_1 1 + n_s sigma + n_e eps as a LaTeX subscript, e.g. 1+2\\sigma+\\epsilon."""
    terms = []
    for n, s in zip(dims, ["1", r"\sigma", r"\epsilon"]):
        if n == 0: continue
        if s == "1": terms.append(str(n))
        else: terms.append(s if n == 1 else f"{n}{s}")
    return "+".join(terms) if terms else "0"

class Rep:
    """quiver representation with exact arrows and basis labels"""
    def __init__(self, dims, arrows, name="", labels=None):
        self.dims = tuple(int(x) for x in dims)
        self.h = {}
        for (t, s) in ARROWS:
            A = arrows.get((t, s))
            if A is None: A = QMat.zeros(self.dims[t], self.dims[s])
            assert (A.m, A.n) == (self.dims[t], self.dims[s]), (name, t, s, A.m, A.n, self.dims)
            self.h[(t, s)] = A
        self.name = name
        if labels is None:
            labels = {v: [f"e_{{{VNAME[v]},{i + 1}}}" for i in range(self.dims[v])] for v in range(3)}
        self.labels = {v: list(labels[v]) for v in range(3)}
    def total(self): return sum(self.dims)
    def named(self, name):
        return Rep(self.dims, self.h, name, self.labels)
    def content(self): return content_latex(self.dims)
    def shift(self, u):
        """lambda -> w^u lambda (i.e. T(u) = D(zeta^{u/2} lambda)): multiply the arrows *into* sigma by w^u."""
        if u == 0: return self
        h = dict(self.h)
        for (t, s) in ARROWS:
            if t == 1: h[(t, s)] = self.h[(t, s)].scale(QW.w(u))
        return Rep(self.dims, h, f"{self.name}({u:+d})", self.labels)
    def scaled(self, q):
        """uniform scaling of all arrows by q"""
        return Rep(self.dims, {k: v.scale(q) for k, v in self.h.items()}, self.name, self.labels)
    def to_paper_gauge(self):
        h = dict(self.h); h[(1, 2)] = self.h[(1, 2)].scale(Fraction(1, 2))
        return Rep(self.dims, h, self.name, self.labels)
    def from_paper_gauge(self):
        h = dict(self.h); h[(1, 2)] = self.h[(1, 2)].scale(2)
        return Rep(self.dims, h, self.name, self.labels)
    def dual(self):
        """dual representation: V_v^*, with h*_{ba} = (h_{ab})^T.  Sub-objects of X* <-> quotients of X."""
        h = {(b, a): self.h[(a, b)].T() for (a, b) in ARROWS}
        lab = {v: [x + "^*" for x in self.labels[v]] for v in range(3)}
        return Rep(self.dims, h, self.name + "*", lab)
    def mod(self, p, r):
        return {k: v.mod(p, r) for k, v in self.h.items()}
    def loops_sigma(self):
        """t_1 = h_{s1} h_{1s} and t_e = h_{se} h_{es} on V_sigma (exact)."""
        T1 = self.h[(1, 0)] * self.h[(0, 1)]
        Te = self.h[(1, 2)] * self.h[(2, 1)]
        return T1, Te
    def to_json(self):
        names = {(0, 1): "1<-sigma", (1, 0): "sigma<-1", (1, 2): "sigma<-eps", (2, 1): "eps<-sigma"}
        return {"name": self.name, "dims": list(self.dims),
                "arrows": {names[k]: v.to_json() for k, v in self.h.items()}}

def unit():
    """the identity defect D_1: V = (C, 0, 0), no arrows"""
    return Rep((1, 0, 0), {}, "1", {0: [r"\mathbf{1}"], 1: [], 2: []})

def eps_defect():
    """the topological defect D_epsilon: V = (0, 0, C), no arrows"""
    return Rep((0, 0, 1), {}, "eps", {0: [], 1: [], 2: [r"\boldsymbol{\epsilon}"]})

def fundamental(lam=ONE):
    """D_{1+sigma}(lam): V = (C, C, 0), h_{1 sigma} = 1, h_{sigma 1} = lam (a choice of gauge: only
    the product h_{1 sigma} h_{sigma 1} = lam is invariant)."""
    return Rep((1, 1, 0), {(0, 1): QMat.from_entries([[1]]), (1, 0): QMat.from_entries([[lam]])}, "X8",
               {0: ["e_1"], 1: [r"e_\sigma"], 2: []})

def channels(A, B):
    """fused multiplicity spaces: for each vertex u the ordered list of (c, d, size)."""
    ch = {}
    for u in range(3):
        ch[u] = [(c, d, A.dims[c] * B.dims[d]) for c in range(3) for d in range(3)
                 if N(c, d, u) and A.dims[c] * B.dims[d] > 0]
    return ch

def _wrap(x):
    if x.startswith("[") and x.endswith("]"): return x
    return x if (" " not in x and r"\otimes" not in x) else f"({x})"

def fuse(A, B, name=None):
    """exact fused representation A (x) B, i.e. the defect operator D_A D_B (B acts first on states).
    Basis of V_u: e^A_{c,i} (x) e^B_{d,j} over the channels (c,d) with N_{cd}^u = 1, in lexicographic
    order of (c,d) and, inside a channel, with i the outer and j the inner index."""
    ch = channels(A, B)
    dims = tuple(sum(sz for (_, _, sz) in ch[u]) for u in range(3))
    arrows = {}
    for (u, v) in ARROWS:
        blocks = {}
        for J, (c, d, szs) in enumerate(ch[v]):
            for I, (c2, d2, szt) in enumerate(ch[u]):
                terms = []
                # first term: arrow on the first factor, d' = d
                if d2 == d and (c2, c) in A.h and A.dims[c2] and A.dims[c]:
                    coef = F(SIG, c, d, u, c2, v)
                    eye = QMat.identity(B.dims[d])
                    terms.append(qkron(A.h[(c2, c)], eye).scale(coef))
                # second term: arrow on the second factor, c' = c
                if c2 == c and (d2, d) in B.h and B.dims[d2] and B.dims[d]:
                    coef = R(d2, c, u) / R(d, c, v) * F(SIG, d, c, u, d2, v)
                    eye = QMat.identity(A.dims[c])
                    terms.append(qkron(eye, B.h[(d2, d)]).scale(coef))
                if terms:
                    T = terms[0]
                    for t in terms[1:]: T = T + t
                    blocks[(I, J)] = T
        arrows[(u, v)] = qblock(blocks, [sz for (_, _, sz) in ch[u]], [sz for (_, _, sz) in ch[v]])
    labels = {u: [f"{_wrap(x)}\\otimes {_wrap(y)}" for (c, d, _) in ch[u]
                  for x in A.labels[c] for y in B.labels[d]] for u in range(3)}
    Z = Rep(dims, arrows, name or f"({A.name})({B.name})", labels)
    Z.channels = ch
    return Z

def channels_latex(Z):
    """V_u = (+)_{(c,d)} V_c (x) V_d for a fused representation, as LaTeX strings per vertex."""
    out = {}
    for u in range(3):
        parts = [f"({VNAME[c]},{VNAME[d]})" + (rf"^{{\oplus {sz}}}" if sz > 1 else "") for (c, d, sz) in Z.channels[u]]
        out[u] = rf"V_{{{VNAME[u]}}}=" + (r"\oplus".join(parts) if parts else "0")
    return out

def fuse_all(reps):
    """left-nested fusion ((R1 R2) R3) ..."""
    out = reps[0]
    for r in reps[1:]: out = fuse(out, r)
    return out
