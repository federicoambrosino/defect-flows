"""Kauffman-Lins recoupling data for the (1,s) row: labels a = s-1 (twice the spin), parameter A.
All quantities are rational functions of A; evaluated in any field supplied via `one` (scalar 1) and A."""
from functools import lru_cache
import itertools

def _pow(x, n, one):
    r = one
    for _ in range(n): r = r * x
    return r

class KL:
    def __init__(self, A, one, level=None):
        self.A, self.one, self.level = A, one, level
        self.Ainv = one / A
        self._qi = {}; self._fact = {}; self._6j = {}; self._th = {}
    def qint(self, n):
        """[n] = (A^{2n} - A^{-2n})/(A^2 - A^{-2})"""
        if n not in self._qi:
            A2 = self.A * self.A; iA2 = self.Ainv * self.Ainv
            m = abs(n)
            num = _pow(A2, m, self.one) - _pow(iA2, m, self.one)
            if n < 0: num = -num
            self._qi[n] = num / (A2 - iA2)
        return self._qi[n]
    def qfact(self, n):
        if n not in self._fact:
            r = self.one
            for k in range(1, n + 1): r = r * self.qint(k)
            self._fact[n] = r
        return self._fact[n]
    def delta(self, n): return (-1) ** n * self.qint(n + 1)
    def adm(self, a, b, c):
        if (a + b + c) % 2 or c > a + b or a > b + c or b > a + c: return False
        if self.level is not None and (a + b + c > 2 * self.level or max(a, b, c) > self.level): return False
        return True
    def theta(self, a, b, c):
        m, n, p = (a + b - c) // 2, (b + c - a) // 2, (a + c - b) // 2
        return (-1) ** (m + n + p) * self.qfact(m + n + p + 1) * self.qfact(m) * self.qfact(n) * self.qfact(p) / (
            self.qfact(m + n) * self.qfact(n + p) * self.qfact(m + p))
    def tet(self, A_, B, E, C, D, F):
        a = [(A_ + D + E) // 2, (B + C + E) // 2, (A_ + B + F) // 2, (C + D + F) // 2]
        b = [(B + D + E + F) // 2, (A_ + C + E + F) // 2, (A_ + B + C + D) // 2]
        I = self.one
        for i in a:
            for j in b: I = I * self.qfact(j - i)
        Ef = self.qfact(A_) * self.qfact(B) * self.qfact(C) * self.qfact(D) * self.qfact(E) * self.qfact(F)
        s_tot = 0 * self.one
        for s in range(max(a), min(b) + 1):
            den = self.one
            for i in a: den = den * self.qfact(s - i)
            for j in b: den = den * self.qfact(j - s)
            s_tot = s_tot + (-1) ** s * self.qfact(s + 1) / den
        return I / Ef * s_tot
    def sixj(self, a, b, i, c, d, j):
        """{a b i ; c d j}"""
        key = (a, b, i, c, d, j)
        if key not in self._6j:
            self._6j[key] = self.tet(a, b, i, c, d, j) * self.delta(i) / (self.theta(a, d, i) * self.theta(b, c, i))
        return self._6j[key]
    def rexp(self, a, b, c):
        """braiding eigenvalue lambda^{ab}_c = (-1)^{(a+b-c)/2} A^{(c(c+2)-a(a+2)-b(b+2))/2}"""
        e = (c * (c + 2) - a * (a + 2) - b * (b + 2))
        assert e % 2 == 0
        x = _pow(self.A, e // 2, self.one) if e >= 0 else _pow(self.Ainv, -e // 2, self.one)
        return x if ((a + b - c) // 2) % 2 == 0 else -x
