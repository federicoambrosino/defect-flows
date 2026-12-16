"""
towers.py -- the asymptotic towers of the eight defects in the 32 sectors of the lambda-plane (§6.3), exactly.

Notation of §6.3.  In sector n, n pi/16 < theta < (n+1) pi/16 with theta = arg lambda in (0, 2 pi), the defect of node k
behaves as (eq. Ising_sub_exp2)

    D_{X_k}(lambda) ~ sum_i N^1_{ink} D_1 exp(-f b_1(i,n,k) lambda^{8/15}),   lambda^{8/15} = |lambda|^{8/15} e^{8 i theta/15},

with f = f_8 < 0 (eq. E8-leading).  B_k[n] is the multiset of exponents b = b_1(i,n,k) of sector n, with multiplicities
N^1_{ink}, so |B_k[n]| = t_k[n] (Table solutionII).  A step u -> u+1 of T_k(u) = D_{X_k}(zeta^{u/2} lambda) moves one sector
and multiplies lambda^{8/15} by omega = e^{i pi/30}.  For the exponents the T-system therefore reads

    omega B_k[n+1]  (+)  omega^{-1} B_k[n-1]  =  {0}  u  (+)_{l~k} B_l[n]          ((+): sums, with multiplicities)

with the seed B_k[-1] = B_k[0] = {f_k/f}, f_k/f = m_{i(k)}/m_1 (eq. fa-masses): only the leading exponential in the two
sectors next to lambda > 0.  With y_k[n] = sum_{b in omega^n B_k[n]} e^b this is the E8 T-system

    y_k[n+1] y_k[n-1] = 1 + prod_{l~k} y_l[n]

over the group semiring N[C]; at e^b -> 1 it is the frieze (eq. T-mult).  It is solved exactly: y_k[n] is a Laurent
polynomial in the seed variables u_l = y_l[-1], v_l = y_l[0] (Laurent phenomenon), computed with flint's fmpz_mpoly by
exact division, and then specialised to u_l -> e^{omega^{-1} f_l/f}, v_l -> e^{f_l/f}.  Exponents are elements of
Z[omega] = Z[x]/Phi_60(x), stored as 16 integer coordinates, so coincidences are decided exactly.

A tower is one exponent b, followed through its window chi_{n,m} (the sectors n, ..., m-1 where it is present).  It is
drawn as theta -> (theta, Im E_b, Re E_b) with E_b(theta) = (f/|f_k|) b e^{8 i theta/15}, the free energy density of the
term in units of |f_k|: |exp(-f b lambda^{8/15})| = exp(-|f_k| Re E_b |lambda|^{8/15}), so larger Re E_b means more
suppressed.  Blue is b = f_k/f, red is b = omega^28 f_k/f, omega^28 = e^{-16 pi i/15}, the same exponential continued
once around lambda = 0 (eq. bconj2).

In the code a node is `a`, an exponent `c` (= b), B_k[n] is `C[n]` = sectors(y, k), MASS[k] = f_k/f in Z[omega] and
W = omega^28.
"""
import cmath, math
import numpy as np
import flint

from .e8 import NBR

ALPHA = 8 / 15
NSECT = 32

# ----------------------------------------------------------------------------------------------
# Z[omega], omega = e^{i pi/30}: tuples of 16 integers in the basis 1, omega, ..., omega^15
# ----------------------------------------------------------------------------------------------
PHI60 = [int(c) for c in flint.fmpz_poly.cyclotomic(60).coeffs()]          # x^16 + x^14 - x^10 - ... + 1

def zred(coeffs):
    c = [int(x) for x in coeffs] + [0] * max(0, 16 - len(coeffs))
    for k in range(len(c) - 1, 15, -1):
        t = c[k]
        if t:
            for i in range(17): c[k - 16 + i] -= t * PHI60[i]
    return tuple(c[:16])

def zmul(a, b):
    p = [0] * 31
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: p[i + j] += x * y
    return zred(p)

def zadd(a, b): return tuple(x + y for x, y in zip(a, b))
def zsub(a, b): return tuple(x - y for x, y in zip(a, b))
def wpow(k): k %= 60; return zred([0] * k + [1])                            # omega^k
ZERO, ONE = (0,) * 16, wpow(0)
W = wpow(-32)                                                               # w = e^{-16 pi i/15}
_POW = np.array([cmath.exp(1j * math.pi * k / 30) for k in range(16)])

def zconj(a):
    r = ZERO
    for i, x in enumerate(a):
        if x: r = zadd(r, tuple(x * y for y in wpow(-i)))
    return r

def zval(a): return complex(np.dot(np.array(a, dtype=float), _POW))

def is_positive_real(z):
    """exact: z = conj(z); then the sign numerically"""
    return z == zconj(z) and zval(z).real > 1e-9

def _mat(k):
    """matrix of multiplication by omega^k on row vectors"""
    return np.array([wpow(i + k) for i in range(16)], dtype=np.int64)
_CONJ = np.array([wpow(-i) for i in range(16)], dtype=np.int64)             # complex conjugation on row vectors

# ----------------------------------------------------------------------------------------------
# masses: closed forms in Z[omega], m_8 = m_1 = 1
# ----------------------------------------------------------------------------------------------
def _two_cos(k): return zadd(wpow(k), wpow(-k))                            # 2 cos(k pi/30)
_c6 = _two_cos(6)                                                           # 2 cos(pi/5)
MASS = {8: ONE, 1: _c6, 7: _two_cos(1), 2: zmul(_c6, _two_cos(7)), 6: zmul(_c6, _two_cos(4)),
        3: zmul(_c6, _two_cos(1)), 5: zmul(zmul(_c6, _c6), _two_cos(7)), 4: zmul(zmul(_c6, _c6), _two_cos(4))}

def perron_frobenius_ok():
    """sum_{l~k} f_l = 2 cos(pi/30) f_k (eq. PF2), exactly in Z[omega]"""
    ok = True
    for a in range(1, 9):
        s = ZERO
        for b in NBR[a]: s = zadd(s, MASS[b])
        ok &= s == zmul(_two_cos(1), MASS[a])
    return ok

# seed exponents of u_1..u_8, v_1..v_8 (Y-normalisation): u_b -> omega^{-1} m_b, v_b -> m_b
SEED = np.array([zmul(wpow(-1), MASS[b]) for b in range(1, 9)] + [MASS[b] for b in range(1, 9)], dtype=np.int64)

# ----------------------------------------------------------------------------------------------
# the T-system over Laurent polynomials: an element is (Q, E) = Q * s^E, Q without monomial factor
# ----------------------------------------------------------------------------------------------
_CTX = flint.fmpz_mpoly_ctx.get(("s", 16), "degrevlex")      # s_0..s_7 = u_1..u_8, s_8..s_15 = v_1..v_8
_Z16 = (0,) * 16

def _mono(e): return _CTX.term(exp_vec=tuple(e))

def _norm(Q, E):
    g = Q.term_content(); gm = g.monoms()[0]
    if any(gm):
        Q = Q / g; E = tuple(a + b for a, b in zip(E, gm))
    return Q, E

def _lmul(A, B): return A[0] * B[0], tuple(a + b for a, b in zip(A[1], B[1]))

def _one_plus(A):
    Q, E = A
    Ep = tuple(max(e, 0) for e in E); Em = tuple(max(-e, 0) for e in E)
    return _norm(_mono(Em) + Q * _mono(Ep), tuple(-e for e in Em))

def _ldiv(A, B):
    """exact division; raises DomainError if the quotient is not a Laurent polynomial"""
    return _norm(A[0] / B[0], tuple(a - b for a, b in zip(A[1], B[1])))

def seed():
    y = {a: {} for a in range(1, 9)}
    for a in range(1, 9):
        e = [0] * 16; e[a - 1] = 1; y[a][-1] = (_CTX.constant(1), tuple(e))
        e = [0] * 16; e[8 + a - 1] = 1; y[a][0] = (_CTX.constant(1), tuple(e))
    return y

def cone(targets):
    """the entries (a, n), n >= 1, that the T-system needs to reach the targets"""
    need, stack = set(), list(targets)
    while stack:
        a, n = stack.pop()
        if n <= 0 or (a, n) in need: continue
        need.add((a, n))
        stack.append((a, n - 2)); stack.extend((b, n - 1) for b in NBR[a])
    return need

def march(nmax=NSECT, targets=None):
    """y[a][n] for n = -1..nmax (all nodes), or only on the cone of the targets"""
    y = seed()
    need = cone(targets) if targets else {(a, n) for a in range(1, 9) for n in range(1, nmax + 1)}
    for n in range(0, max(m for _, m in need)):
        for a in range(1, 9):
            if (a, n + 1) not in need: continue
            P = (_CTX.constant(1), _Z16)
            for b in NBR[a]: P = _lmul(P, y[b][n])
            y[a][n + 1] = _ldiv(_one_plus(P), y[a][n - 1])
    return y

def size(Y): return sum(int(c) for c in Y[0].coeffs())              # = value at u = v = 1
def is_positive(Y): return all(int(c) > 0 for c in Y[0].coeffs())

# ----------------------------------------------------------------------------------------------
# exponents
# ----------------------------------------------------------------------------------------------
def exponents(Y, n):
    """B_k[n] from y_k[n]: {b: multiplicity N}, b in Z[omega]; also whether monomial -> exponent is injective"""
    Q, E = Y
    mons = np.array(Q.monoms(), dtype=np.int64) + np.array(E, dtype=np.int64)
    C = (mons @ SEED) @ _mat(-n)
    out = {}
    for row, k in zip(C.tolist(), Q.coeffs()):
        c = tuple(row); out[c] = out.get(c, 0) + int(k)
    return out, len(out) == len(mons)

def reflect(Cn):
    """B_k[31-n] = omega^28 conj B_k[n]  (eq. bconj2: reality, D(conj lambda) = conj D(lambda))"""
    return {zmul(W, zconj(c)): k for c, k in Cn.items()}

def sectors(y, a, full=True):
    """B_k[n], n = 0..31: from the march (full) or from n <= 15 and the reflection"""
    if full:
        return {n: exponents(y[a][n], n)[0] for n in range(NSECT)}
    C = {n: exponents(y[a][n], n)[0] for n in range(NSECT // 2)}
    for n in range(NSECT // 2): C[NSECT - 1 - n] = reflect(C[n])
    return C

def towers(C):
    """exponent -> [(n, multiplicity), ...] over the sectors where it is present"""
    T = {}
    for n in range(NSECT):
        for c, k in C[n].items(): T.setdefault(c, []).append((n, k))
    return T

def contiguous(T): return all([n for n, _ in v] == list(range(v[0][0], v[-1][0] + 1)) for v in T.values())

def switchings(C):
    """every change of a tower at a ray theta = r pi/16 -- switching on or off, or a jump of its multiplicity: is it
    phase-aligned with and subdominant to another tower present on both sides, E_c - E_d in R_{>0}, i.e.
    (d - c) omega^r in R_{>0} (exact)?  -> (number of changes, failures)
    With x = b omega^r this says x_d - conj x_d = x_c - conj x_c (compared exactly) and Re x_d > Re x_c, so it is enough to
    know, for each value of x - conj x, the largest Re x among the towers present on both sides."""
    num, bad = 0, []
    for r in range(1, NSECT):
        L, R = C[r - 1], C[r]
        changed = [c for c in set(L) | set(R) if L.get(c, 0) != R.get(c, 0)]
        top = {}
        for im, re in zip(*_im_re([d for d in L if d in R], r)): top[im] = max(top.get(im, -math.inf), re)
        num += len(changed)
        bad += [(r, c) for c, im, re in zip(changed, *_im_re(changed, r)) if not top.get(im, -math.inf) - re > 1e-9]
    return num, bad

def _im_re(cs, r):
    """for x = c omega^r: x - conj x (exact, as bytes) and Re x"""
    if not cs: return [], []
    x = np.array(cs, dtype=np.int64) @ _mat(r)
    return [row.tobytes() for row in x - x @ _CONJ], (x @ _POW).real.tolist()

def f_value(c, a, theta):
    """E_b(theta) = (f/|f_k|) b e^{8 i theta/15} = -(b f/f_k) e^{8 i theta/15}"""
    return -zval(c) / zval(MASS[a]).real * cmath.exp(1j * ALPHA * theta)

def eye(T, a, samples=8):
    """Im E_blue < Im E_b < Im E_red at interior points of every sector of every sub-leading window -> (points, failures)"""
    blue, red = MASS[a], zmul(W, MASS[a])
    pts = bad = 0
    for c, v in T.items():
        if c in (blue, red): continue
        for n, _ in v:
            for j in range(1, samples):
                th = (n + j / samples) * math.pi / 16
                pts += 1
                bad += not (f_value(blue, a, th).imag < f_value(c, a, th).imag < f_value(red, a, th).imag)
    return pts, bad

def least_suppressed(C, a, samples=64):
    """towers that are, somewhere in their window, the least suppressed (smallest Re f) among the towers present
    other than blue and red, in order of first appearance in theta"""
    blue, red = MASS[a], zmul(W, MASS[a])
    vals = {}
    first = []
    for n in range(NSECT):
        pres = [c for c in C[n] if c not in (blue, red)]
        if not pres: continue
        for c in pres:
            if c not in vals: vals[c] = zval(c) / zval(MASS[a]).real
        for j in range(1, samples):
            e = cmath.exp(1j * ALPHA * (n + j / samples) * math.pi / 16)
            best = min(pres, key=lambda c: (-vals[c] * e).real)
            if best not in first: first.append(best)
    return first

# ----------------------------------------------------------------------------------------------
# data for the 3d plot
# ----------------------------------------------------------------------------------------------
NODES = (8, 1, 7, 2, 6, 3, 5, 4)                                            # by mass
NAME = {8: "1+σ", 1: "1+σ+ε", 7: "1+2σ+ε", 2: "1+2σ+2ε", 6: "2+3σ+3ε", 3: "2+4σ+3ε", 5: "4+6σ+5ε", 4: "8+12σ+8ε"}

def plot_data(y, nodes=NODES):
    """the 3d plot (web/app.js): one variant per node k, each tower b as
    [Re, Im of b f/f_k, first sector, last sector, note, colour, dash],
    colour: -2 blue, -1 red, 0.. index among the least suppressed sub-leading towers, None grey"""
    variants = []
    for a in nodes:
        C = sectors(y, a)
        T = towers(C)
        col = {c: k for k, c in enumerate(least_suppressed(C, a))}
        blue, red = MASS[a], zmul(W, MASS[a])
        ma = zval(MASS[a]).real
        rows = []
        for c, v in sorted(T.items(), key=lambda t: (t[1][0][0], t[1][-1][0])):
            z = zval(c) / ma
            colour = -2 if c == blue else -1 if c == red else col.get(c)
            seg = []                                      # split where the multiplicity jumps
            for n, k in v:
                if seg and seg[-1][2] == k: seg[-1][1] = n
                else: seg.append([n, n, k])
            for n0, n1, k in seg:
                rows.append([round(z.real, 6), round(z.imag, 6), n0, n1,
                             "IR defect " + ("" if k == 1 else f"N = {k}: {k}") + "D<sub>1</sub>", colour, "solid"])
        sub = NAME[a]
        variants.append({"key": str(a), "label": f"D({sub}), node k = {a}", "count": len(T),
                         "title": f"Ising, D<sub>{sub}</sub> (node k = {a}): towers θ ↦ (θ, Im ℰ<sub>b</sub>, Re ℰ<sub>b</sub>),  "
                                  f"ℰ<sub>b</sub> = (f/|f<sub>{a}</sub>|) b e<sup>iαθ</sup>,  α = 8/15",
                         "value_label": "b" if a == 8 else f"b f/f<sub>{a}</sub>", "counts": [sum(C[n].values()) for n in range(NSECT)],
                         "towers": rows})
    return {"alpha": ALPHA, "alpha_text": "8/15", "nsect": NSECT, "theta_max": 2, "variants": variants}
