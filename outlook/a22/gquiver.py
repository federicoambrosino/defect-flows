"""
gquiver.py -- quiver representations for a general multiplicity-free braided fusion category and
perturbing label P, and their fusion (label fusion_couplings of the paper).

A Category provides: labels (index 0 = unit), N(a,b,c), F(a,b,c,d,e,f) and Rratio(d2,c,u,d,v)
= R^{d2 c}_u / R^{d c}_v (elements of a cyclotomic field), the perturbing label P and the field.
Vertices of the quiver are the labels; there is an arrow s -> t iff N(P, s, t) = 1 (loops allowed).
"""
from .cyclo import FMat, fkron, fblock

class Rep:
    def __init__(self, cat, dims, arrows, name="", labels=None):
        self.cat = cat
        self.dims = tuple(int(x) for x in dims)
        self.h = {}
        for (t, s) in cat.arrows:
            A = arrows.get((t, s))
            if A is None: A = FMat.zeros(cat.F, self.dims[t], self.dims[s])
            assert (A.m, A.n) == (self.dims[t], self.dims[s]), (name, t, s)
            self.h[(t, s)] = A
        self.name = name
        if labels is None:
            labels = {v: [f"e_{{{cat.tex[v]},{i + 1}}}" for i in range(self.dims[v])] for v in range(cat.nv)}
        self.labels = {v: list(labels[v]) for v in range(cat.nv)}
    def total(self): return sum(self.dims)
    def named(self, name): return Rep(self.cat, self.dims, self.h, name, self.labels)
    def content(self): return self.cat.content_latex(self.dims)
    def shift(self, u):
        """rotation of the coupling by w^(u * cat.shift_weight[arrow]) on every arrow"""
        if u == 0: return self
        h = {a: M.scale(self.cat.F.w(u * self.cat.shift_weight[a])) for a, M in self.h.items()}
        return Rep(self.cat, self.dims, h, f"{self.name}({u:+d})", self.labels)
    def scaled_arrows(self, factors):
        h = {a: (M.scale(factors[a]) if a in factors else M) for a, M in self.h.items()}
        return Rep(self.cat, self.dims, h, self.name, self.labels)
    def dual(self):
        h = {(b, a): self.h[(a, b)].T() for (a, b) in self.cat.arrows}
        return Rep(self.cat, self.dims, h, self.name + "*", {v: [x + "^*" for x in self.labels[v]] for v in range(self.cat.nv)})
    def mod(self, p, r):
        return {k: v.mod(p, r) for k, v in self.h.items()}

def topological(cat, label, name=None):
    dims = [0] * cat.nv; dims[label] = 1
    return Rep(cat, dims, {}, name or cat.names[label],
               {v: ([rf"\mathbf{{{cat.tex[v]}}}"] if v == label else []) for v in range(cat.nv)})

def channels(A, B):
    cat = A.cat
    return {u: [(c, d, A.dims[c] * B.dims[d]) for c in range(cat.nv) for d in range(cat.nv)
                if cat.N(c, d, u) and A.dims[c] * B.dims[d] > 0] for u in range(cat.nv)}

def _wrap(x):
    if x.startswith("[") and x.endswith("]"): return x
    return x if (" " not in x and r"\otimes" not in x) else f"({x})"

def fuse(A, B, name=None):
    cat = A.cat
    P = cat.P
    ch = channels(A, B)
    dims = tuple(sum(sz for (_, _, sz) in ch[u]) for u in range(cat.nv))
    arrows = {}
    for (u, v) in cat.arrows:
        blocks = {}
        for J, (c, d, _) in enumerate(ch[v]):
            for I, (c2, d2, _) in enumerate(ch[u]):
                terms = []
                if d2 == d and (c2, c) in A.h and A.dims[c2] and A.dims[c]:
                    coef = cat.F_(P, c, d, u, c2, v)
                    terms.append(fkron(A.h[(c2, c)], FMat.identity(cat.F, B.dims[d])).scale(coef))
                if c2 == c and (d2, d) in B.h and B.dims[d2] and B.dims[d]:
                    coef = cat.Rratio(d2, c, u, d, v) * cat.F_(P, d, c, u, d2, v)
                    terms.append(fkron(FMat.identity(cat.F, A.dims[c]), B.h[(d2, d)]).scale(coef))
                if terms:
                    T = terms[0]
                    for t in terms[1:]: T = T + t
                    blocks[(I, J)] = T
        arrows[(u, v)] = fblock(cat.F, blocks, [sz for (_, _, sz) in ch[u]], [sz for (_, _, sz) in ch[v]])
    labels = {u: [f"{_wrap(x)}\\otimes {_wrap(y)}" for (c, d, _) in ch[u] for x in A.labels[c] for y in B.labels[d]]
              for u in range(cat.nv)}
    Z = Rep(cat, dims, arrows, name or f"({A.name})({B.name})", labels)
    Z.channels = ch
    return Z

def fuse_all(reps):
    out = reps[0]
    for r in reps[1:]: out = fuse(out, r)
    return out
