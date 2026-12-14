"""
row.py -- the (1,s) row of M(p,q) as a braided fusion category for gquiver: labels a = s-1 = 0..q-2
(U_q(sl2) at level q-2), Kauffman-Lins F-symbols and braiding with A = e^{i pi p/(2q)} in Q(zeta_{4q}).
The perturbing label is P = 1, i.e. phi_(1,2).
"""
import sys, os
from .kl import KL
from .cyclo import field
from fractions import Fraction

class Row:
    def __init__(self, p, q, P=1, nmax=None):
        self.p, self.q = p, q
        self.n = 4 * q
        self.F = field(self.n)
        self.k = q - 2                                  # level
        self.nv = self.k + 1 if nmax is None else min(nmax, self.k) + 1
        A = self.F.w(p)                                 # e^{2 pi i p/(4q)} = e^{i pi p/(2q)}
        self.A = A
        self.KL = KL(A, self.F.one(), level=self.k)
        self.P = P
        self.names = [f"(1,{a + 1})" for a in range(self.nv)]
        self.tex = [f"({a + 1})" for a in range(self.nv)]
        self.arrows = [(t, s) for s in range(self.nv) for t in range(self.nv) if self.N(P, s, t)]
        # closed paths: lambda counts up-steps of the (1,2) field (weight 1 on arrows s -> s+1)
        self.shift_weight = {(t, s): (1 if t > s else 0) for (t, s) in self.arrows}
    def N(self, a, b, c):
        if max(a, b, c) >= self.nv: return 0
        return 1 if self.KL.adm(a, b, c) else 0
    def F_(self, a, b, c, d, e, f):
        return self.KL.sixj(a, b, f, c, d, e)
    def R(self, a, b, c): return self.KL.rexp(a, b, c)
    def Rratio(self, d2, c, u, d, v):
        return self.KL.rexp(d2, c, u) / self.KL.rexp(d, c, v)
    def content_latex(self, dims):
        t = []
        for a, m in enumerate(dims):
            if m: t.append(("" if m == 1 else str(m)) + f"({a + 1})")
        return "+".join(t) if t else "0"
    def h(self, a):
        s = a + 1
        return Fraction((s - 1) * (self.p * (s + 1) - 2 * self.q), 4 * self.q)
