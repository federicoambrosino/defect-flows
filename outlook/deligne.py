"""
deligne.py -- the exceptional (Deligne) series and the adjoint coset field of (G)_1 x (G)_1 / (G)_2 (§8, eqs.
concl-coset, cfixed, concl-dimg), in exact rational arithmetic.

For each algebra: the dual Coxeter number h, the dimension, the dual Kac labels (comarks, a_0 = 1 first) and the order of
the centre.  E_{7+1/2} (Landsberg-Manivel) has no root system: only h and dim enter.
"""
from fractions import Fraction as Fr
from math import gcd

SERIES = [  # name, LaTeX, h^vee, dim, comarks (affine first) or None, |Z(G)|
    ("A1", "A_1", 2, 3, (1, 1), 2),
    ("A2", "A_2", 3, 8, (1, 1, 1), 3),
    ("G2", "G_2", 4, 14, (1, 2, 1), 1),
    ("D4", "D_4", 6, 28, (1, 1, 2, 1, 1), 4),
    ("F4", "F_4", 9, 52, (1, 2, 3, 2, 1), 1),
    ("E6", "E_6", 12, 78, (1, 1, 2, 3, 2, 1, 2), 3),
    ("E7", "E_7", 18, 133, (1, 2, 3, 4, 3, 2, 1, 2), 2),
    ("E8", "E_8", 30, 248, (1, 2, 3, 4, 5, 6, 4, 2, 3), 1),
]
INTERMEDIATE = ("E7.5", "E_{7+\\frac12}", 24, 190)

def h_adj(h): return Fr(2, h + 2)
def c_coset(h, dim): return Fr(2 * dim, (h + 1) * (h + 2))
def c_null(ha): return 2 * ha * (5 - 8 * ha) / (2 * ha + 1)            # eq:cfixed
def dim_formula(h): return Fr(2 * (h + 1) * (5 * h - 6), h + 6)        # eq:concl-dimg

def c_min(p, q): return 1 - Fr(6 * (p - q) ** 2, p * q)
def h_kac(p, q, r, s): return Fr((q * r - p * s) ** 2 - (q - p) ** 2, 4 * p * q)

def identify(ha, c, pmax=40):
    """minimal models M(p,q), p < q coprime, with central charge c in which h_(1,2) or h_(2,1) equals ha"""
    out = []
    for p in range(2, pmax):
        for q in range(p + 1, pmax):
            if gcd(p, q) != 1 or c_min(p, q) != c: continue
            if h_kac(p, q, 1, 2) == ha: out.append((p, q, "1,2"))
            if h_kac(p, q, 2, 1) == ha: out.append((p, q, "2,1"))
    return out

def h_c1(r, s):
    """h_(r,s) at c = 1: the Kac formula ((r - s t)^2 - (1 - t)^2)/(4t), c = 13 - 6t - 6/t, at t = 1"""
    return Fr((r - s) ** 2, 4)

def orbifold_fields(N):
    """chiral weights (with multiplicity) of the Z_2 orbifold of the compact boson at r^2 = N/2 (self-dual circle:
    r^2 = 1/2), N integer: 1, j, two of weight N/4, k^2/(4N) for 0 < k < N, and two twist fields each of weight 1/16, 9/16
    (Dijkgraaf-Vafa-Verlinde-Verlinde); N + 7 in all.  N = 4, r = sqrt 2, is the four-state Potts model"""
    return sorted([Fr(0), Fr(1), Fr(N, 4), Fr(N, 4)] + [Fr(k * k, 4 * N) for k in range(1, N)] + 2 * [Fr(1, 16), Fr(9, 16)])

def level_count(comarks, k):
    """integrable highest weights of (G)_k: solutions of sum_i a_i lambda_i = k, lambda_i >= 0"""
    def rec(i, rest):
        if i == len(comarks): return 1 if rest == 0 else 0
        return sum(rec(i + 1, rest - a * m) for m in range(rest // comarks[i] + 1) for a in [comarks[i]])
    return rec(0, k)

def frac_tex(x):
    x = Fr(x)
    return str(x.numerator) if x.denominator == 1 else rf"\tfrac{{{x.numerator}}}{{{x.denominator}}}"

# ----------------------------------------------------------------------------------------------
# the D-series modular invariant of M(p,q), counted directly
# ----------------------------------------------------------------------------------------------
def dseries_blocks(p, q):
    """the D-series invariant of M(p,q) along the label N in {p, q} with N = 2 mod 4 (type I, D_{N/2+1}):
    Z = 1/2 sum_{r, s odd} |chi_{r,s} + chi_{r,N-s}|^2, with (r,s) ~ (M-r, N-s).  Returns (N, M, blocks, mult): each block is
    the set of Virasoro fields (canonical Kac labels (r,s), r the M-label) in one extended character, mult = 2 for the
    fixed point s = N/2, whose block resolves into two extended primaries."""
    N, M = (q, p) if q % 4 == 2 else (p, q)
    assert N % 4 == 2
    canon = lambda r, s: min((r, s), (M - r, N - s))
    blocks = {}
    for r in range(1, M):
        for s in range(1, N, 2):
            b = frozenset({canon(r, s), canon(r, N - s)})
            blocks[b] = 2 if len(b) == 1 else 1
    return N, M, blocks

def h_lab(N, M, r, s):
    """h of the field with label r in 1..M-1 and s in 1..N-1 (the Kac formula is symmetric in (M,r) <-> (N,s))"""
    return h_kac(M, N, r, s)

def dseries_primaries(p, q):
    N, M, blocks = dseries_blocks(p, q)
    return sum(blocks.values())

def dseries_integral(p, q):
    """T-invariance: the fields in one extended character differ in h by integers"""
    N, M, blocks = dseries_blocks(p, q)
    return all((h_lab(N, M, *a) - h_lab(N, M, *b)).denominator == 1 for blk in blocks for a in blk for b in blk)

def dseries_hJ(p, q):
    """the extending current: the other field in the vacuum block, (1, N-1)"""
    N, M, _ = dseries_blocks(p, q)
    return h_lab(N, M, 1, N - 1)

# ----------------------------------------------------------------------------------------------
# the Freudenthal–Tits magic chart of Landsberg–Manivel: g(A,B), a = dim A, b = dim B; a = 6 is the sextonionic row
# ----------------------------------------------------------------------------------------------
def lm_dim(a, b):
    """Landsberg–Manivel, The sextonions and E_{7 1/2}, eq. (14)"""
    a, b = Fr(a), Fr(b)
    return 3 * (4 * a + a * b + 4 * b - 4) * (2 * a + a * b + 2 * b) / ((a + 4) * (b + 4))

def lm_hvee(a, b):
    """t = h^vee on the chart (Vogel parameters (-2, a+4, 2a+4) on the column b = 8): (a+4)(b+4)/4 - 6"""
    return Fr((a + 4) * (b + 4), 4) - 6

MAGIC = {  # (a, b): (name, h^vee, dim) of the simple algebras in the chart, a, b >= 2 and the row/column a = 1 for b >= 4
    (2, 2): ("A_2\\times A_2", 3, 16), (2, 4): ("A_5", 6, 35), (2, 8): ("E_6", 12, 78),
    (4, 4): ("D_6", 10, 66), (4, 8): ("E_7", 18, 133), (8, 8): ("E_8", 30, 248),
    (1, 4): ("C_3", 4, 21), (1, 8): ("F_4", 9, 52),
}
