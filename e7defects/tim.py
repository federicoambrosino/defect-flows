"""
tim.py -- the tricritical Ising model M(4,5) as a braided fusion category, for (1,2)-perturbations.

TIM is the product Ising_7 x Fib_{3/5}: the first factor has labels 1, s' (h = 7/16), e'' (h = 3/2),
the second 1, t (h = 3/5).  The primaries are
    1 = (1,1),  eps = (e'',t),  eps' = (1,t),  eps'' = (e'',1),  sigma = (s',t),  sigma' = (s',1),
with weights 0, 1/10, 3/5, 3/2, 3/80, 7/16 modulo integers.  F and R are products of those of the two
factors.  The Fibonacci F-symbol is used in the gauge
    F^{ttt}_t = [[phi^-1, phi^-1], [1, -phi^-1]]      (rows e, columns f, in the basis 1, t)
so that all data lie in the cyclotomic field Q(w), w = exp(i pi/20).  R^{ab}_c = exp(i pi (h_c - h_a - h_b))
with the component weights (h_{e''} = 3/2, h_{s'} = 7/16, h_t = 3/5), checked against the hexagon.

The perturbing label is P = eps = phi_(1,2).  The quiver has the chain 1 - eps - eps' - eps'' and the
pair sigma' - sigma with a loop at sigma.  A rotation lambda -> e^{i pi u/20} lambda of the coupling of
D_sigma multiplies every arrow by w^u (closed paths of length l pick up w^(u l)).
"""
from fractions import Fraction
import cmath, math, itertools
from .cyclo import field, FMat
from .gquiver import Rep, topological

F40 = field(40)
w = F40.w
SQRT2 = w(5) + w(-5)
PHI = w(4) + w(-4)                       # golden ratio 2 cos(pi/5)

# component data
I_FUS = {(0, 0): {0}, (0, 1): {1}, (0, 2): {2}, (1, 0): {1}, (1, 1): {0, 2}, (1, 2): {1},
         (2, 0): {2}, (2, 1): {1}, (2, 2): {0}}
F_FUS = {(0, 0): {0}, (0, 1): {1}, (1, 0): {1}, (1, 1): {0, 1}}
I_H = {0: Fraction(0), 1: Fraction(7, 16), 2: Fraction(3, 2)}
F_H = {0: Fraction(0), 1: Fraction(3, 5)}

def _FI(a, b, c, d, e, f):
    if (a, b, c, d) == (1, 1, 1, 1):
        return SQRT2 * Fraction(1, 2) * (-1 if (e == 2 and f == 2) else 1)
    if (a, b, c, d) in [(2, 1, 2, 1), (1, 2, 1, 2)]:
        return F40.const(-1)
    return F40.one()

def _FF(a, b, c, d, e, f):
    if (a, b, c, d) == (1, 1, 1, 1):
        pinv = PHI - 1                    # phi^-1
        return {(0, 0): pinv, (0, 1): pinv, (1, 0): F40.one(), (1, 1): -pinv}[(e, f)]
    return F40.one()

class TIM:
    names = ["1", "eps", "eps'", "eps''", "sigma", "sigma'"]
    tex = ["1", r"\epsilon", r"\epsilon'", r"\epsilon''", r"\sigma", r"\sigma'"]
    comp = [(0, 0), (2, 1), (0, 1), (2, 0), (1, 1), (1, 0)]
    weights = [Fraction(0), Fraction(1, 10), Fraction(3, 5), Fraction(3, 2), Fraction(3, 80), Fraction(7, 16)]
    def __init__(self):
        self.F = F40
        self.nv = 6
        self.index = {c: i for i, c in enumerate(self.comp)}
        self.P = 1                                          # eps
        self.arrows = [(t, s) for s in range(6) for t in range(6) if self.N(self.P, s, t)]
        self.shift_weight = {a: 1 for a in self.arrows}
    def N(self, a, b, c):
        (a1, a2), (b1, b2), (c1, c2) = self.comp[a], self.comp[b], self.comp[c]
        return 1 if (c1 in I_FUS[(a1, b1)] and c2 in F_FUS[(a2, b2)]) else 0
    def fusion(self, a, b):
        return [c for c in range(6) if self.N(a, b, c)]
    def F_(self, a, b, c, d, e, f):
        assert self.N(a, b, e) and self.N(b, c, f) and self.N(e, c, d) and self.N(a, f, d), (a, b, c, d, e, f)
        A, B, C, Dd, E, Fx = (self.comp[x] for x in (a, b, c, d, e, f))
        return _FI(A[0], B[0], C[0], Dd[0], E[0], Fx[0]) * _FF(A[1], B[1], C[1], Dd[1], E[1], Fx[1])
    def h(self, x):
        c1, c2 = self.comp[x]
        return I_H[c1] + F_H[c2]
    def R_exp(self, a, b, c):
        """R^{ab}_c = exp(i pi * R_exp)"""
        return self.h(c) - self.h(a) - self.h(b)
    def Rratio(self, d2, c, u, d, v):
        x = self.R_exp(d2, c, u) - self.R_exp(d, c, v)
        k = x * 20
        assert k.denominator == 1, (d2, c, u, d, v, x)
        return self.F.w(int(k))
    def content_latex(self, dims):
        terms = []
        for n, s in zip(dims, self.tex):
            if n == 0: continue
            terms.append((str(n) if s == "1" else (s if n == 1 else f"{n}{s}")))
        return "+".join(terms) if terms else "0"

CAT = TIM()

def check_category(cat=CAT, tol=1e-10):
    """numerical pentagon and hexagon checks (complex floats)"""
    L = range(cat.nv)
    def Fc(a, b, c, d, e, f):
        if not (cat.N(a, b, e) and cat.N(b, c, f) and cat.N(e, c, d) and cat.N(a, f, d)): return None
        return cat.F_(a, b, c, d, e, f).to_complex()
    def R(a, b, c):
        return cmath.exp(1j * math.pi * float(cat.R_exp(a, b, c)))
    bad_p = 0
    for a, b, c, d, e in itertools.product(L, repeat=5):
        # pentagon: F^{fcd}_e[g,l] F^{abl}_e[f,k] = sum_h F^{abc}_g[f,h] F^{ahd}_e[g,k] F^{bcd}_k[h,l]
        for f, g, l, k in itertools.product(L, repeat=4):
            x1, x2 = Fc(f, c, d, e, g, l), Fc(a, b, l, e, f, k)
            if x1 is None or x2 is None: continue
            lhs = x1 * x2
            rhs = 0
            for hh in L:
                y1, y2, y3 = Fc(a, b, c, g, f, hh), Fc(a, hh, d, e, g, k), Fc(b, c, d, k, hh, l)
                if None in (y1, y2, y3): continue
                rhs += y1 * y2 * y3
            if abs(lhs - rhs) > tol: bad_p += 1
    bad_h = 0
    for a, b, c, d in itertools.product(L, repeat=4):
        # hexagon: R^{ca}_e F^{acb}_d[e,g] R^{cb}_g = sum_f F^{cab}_d[e,f] R^{cf}_d F^{abc}_d[f,g]
        for e, g in itertools.product(L, repeat=2):
            x = Fc(a, c, b, d, e, g)
            if x is None or not cat.N(c, a, e) or not cat.N(c, b, g): continue
            lhs = R(c, a, e) * x * R(c, b, g)
            rhs = 0
            for f in L:
                y1, y2 = Fc(c, a, b, d, e, f), Fc(a, b, c, d, f, g)
                if y1 is None or y2 is None or not cat.N(c, f, d): continue
                rhs += y1 * R(c, f, d) * y2
            if abs(lhs - rhs) > tol: bad_h += 1
    return bad_p, bad_h

def D_sigma(lam=None):
    """D_sigma(lambda): V_sigma = C with the loop h_{sigma sigma} = lambda (default 1)"""
    lam = lam if lam is not None else F40.one()
    dims = [0] * 6; dims[4] = 1
    return Rep(CAT, dims, {(4, 4): FMat.from_entries(F40, [[lam]])}, "Ds", {v: ([r"e_\sigma"] if v == 4 else []) for v in range(6)})

def D_1eps(lam=None):
    """D_{1+eps}(lambda): h_{1 eps} = 1, h_{eps 1} = lambda"""
    lam = lam if lam is not None else F40.one()
    dims = [1, 1, 0, 0, 0, 0]
    return Rep(CAT, dims, {(0, 1): FMat.from_entries(F40, [[1]]), (1, 0): FMat.from_entries(F40, [[lam]])}, "D1e",
               {0: ["e_1"], 1: [r"e_\epsilon"], 2: [], 3: [], 4: [], 5: []})

def J():
    return topological(CAT, 3, "J")
