"""
towers.py -- sub-leading asymptotics of the seven defects: exact exponents and IR defects in the 20 sectors.

Notation as in §7 (eq. E7-leading, where T_a ~ D_{IR,a} exp(f_a lambda^{10/9}) with f_a > 0), extended to the sub-leading
terms in the way §6.3 does for E8.  A step u -> u+1 of T_a(u) rotates every coupling by e^{i pi/20}: it moves one sector
n pi/20 < theta < (n+1) pi/20 of theta = arg lambda (lambda the coupling of D_sigma) and multiplies lambda^{10/9} by
omega = e^{i pi/18}.  In sector n

    T_a ~ sum_{b in B_a[n]} exp(f_7 b lambda^{10/9}) (A_b D_1 + B_b J),      J = D_{eps''},

and for y_a[n] = sum_{b in omega^n B_a[n]} e^b (A_b + B_b J) the twisted T-system becomes

    y_a[n+1] y_a[n-1] = J^{n_a} + prod_{b~a} y_b[n]          in N[Z_2][C],  n_a = 1 at nodes 2, 5, 7,

with the seed B_a[-1] = B_a[0] = {f_a/f_7}, IR defect D_1 (f_a/f_7 = m_{i(a)}/m_1, eq. E7-masses).  The T-system is
invariant under T_a -> J T_a on nodes 2, 5, 7, so the other seed (IR defect J on those nodes) only multiplies their IR
defects by J.  Z[Z_2] embeds in Z x Z by J -> +1, -1, i.e. (A + B, A - B).  In each sector J = +-1 the T-system is solved
exactly as Laurent polynomials with integer coefficients in u_b = y_b[-1], v_b = y_b[0] (flint fmpz_mpoly, exact division;
Z[C] is a domain, so the quotients are unique), specialised to u_b -> e^{omega^{-1} f_b/f_7}, v_b -> e^{f_b/f_7}; then
A, B = (t+ +- t-)/2.  Exponents live in Z[omega] = Z[x]/Phi_36(x), 12 integer coordinates, so coincidences are decided
exactly.  D_a(-lambda) = J^{n_a} D_a(lambda): theta in (0, pi), 20 sectors, is a full period (it is the whole circle of
lambda^2, the coupling of D_{1+eps}); theta in (pi, 2 pi) repeats the same exponents with IR defects multiplied by J^{n_a}.

A tower b is drawn as theta -> (theta, Im E_b, Re E_b), E_b(theta) = -(f_7/f_a) b e^{10 i theta/9}, the free energy density
of the term in units of f_a: |exp(f_7 b lambda^{10/9})| = exp(-f_a Re E_b |lambda|^{10/9}).  Blue is b = f_a/f_7, red is
b = omega^16 f_a/f_7, omega^16 = e^{-10 pi i/9}.

In the code an exponent is `c` (= b), B_a[n] is `C[a][n]`, MASS[a] = f_a/f_7 in Z[omega] and W = omega^16.
"""
import cmath, math
import numpy as np
import flint

from .e7 import NBR, TWIST

H = 18
NSECT = 20
ALPHA = 10 / 9
DEG = 12

# ----------------------------------------------------------------------------------------------
# Z[omega], omega = e^{i pi/18}
# ----------------------------------------------------------------------------------------------
PHI36 = [int(c) for c in flint.fmpz_poly.cyclotomic(36).coeffs()]

def zred(coeffs):
    c = [int(x) for x in coeffs] + [0] * max(0, DEG - len(coeffs))
    for k in range(len(c) - 1, DEG - 1, -1):
        t = c[k]
        if t:
            for i in range(DEG + 1): c[k - DEG + i] -= t * PHI36[i]
    return tuple(c[:DEG])

def zmul(a, b):
    p = [0] * (2 * DEG)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: p[i + j] += x * y
    return zred(p)

def zadd(a, b): return tuple(x + y for x, y in zip(a, b))
def zsub(a, b): return tuple(x - y for x, y in zip(a, b))
def wpow(k): k %= 2 * H; return zred([0] * k + [1])
ZERO, ONE = (0,) * DEG, wpow(0)
W = wpow(-NSECT)                                                   # w = e^{-10 pi i/9}: lambda -> e^{-i pi} lambda
_POW = np.array([cmath.exp(1j * math.pi * k / H) for k in range(DEG)])

def zconj(a):
    r = ZERO
    for i, x in enumerate(a):
        if x: r = zadd(r, tuple(x * y for y in wpow(-i)))
    return r

def zval(a): return complex(np.dot(np.array(a, dtype=float), _POW))
def is_positive_real(z): return z == zconj(z) and zval(z).real > 1e-9
def _mat(k): return np.array([wpow(i + k) for i in range(DEG)], dtype=np.int64)
_CONJ = np.array([wpow(-i) for i in range(DEG)], dtype=np.int64)   # complex conjugation on row vectors

def _two_cos(k): return zadd(wpow(k), wpow(-k))                   # 2 cos(k pi/18)
MASS = {7: ONE, 1: _two_cos(5), 2: _two_cos(2), 6: _two_cos(1), 3: zmul(_two_cos(1), _two_cos(5)),
        5: zmul(_two_cos(2), _two_cos(4)), 4: zmul(_two_cos(1), _two_cos(2))}

def perron_frobenius_ok():
    """sum_{b~a} f_b = 2 cos(pi/18) f_a, exactly"""
    ok = True
    for a in range(1, 8):
        s = ZERO
        for b in NBR[a]: s = zadd(s, MASS[b])
        ok &= s == zmul(_two_cos(1), MASS[a])
    return ok

SEED = np.array([zmul(wpow(-1), MASS[b]) for b in range(1, 8)] + [MASS[b] for b in range(1, 8)], dtype=np.int64)

# ----------------------------------------------------------------------------------------------
# Laurent polynomials (Q, E) = Q * s^E in s_0..s_6 = u_1..u_7, s_7..s_13 = v_1..v_7
# ----------------------------------------------------------------------------------------------
_CTX = flint.fmpz_mpoly_ctx.get(("s", 14), "degrevlex")
_Z = (0,) * 14
def _mono(e): return _CTX.term(exp_vec=tuple(e))

def _norm(Q, E):
    g = Q.term_content(); gm = g.monoms()[0]
    if any(gm):
        Q = Q / g; E = tuple(a + b for a, b in zip(E, gm))
    return Q, E

def _lmul(A, B): return A[0] * B[0], tuple(a + b for a, b in zip(A[1], B[1]))

def _ladd(A, B):
    E = tuple(min(a, b) for a, b in zip(A[1], B[1]))
    return _norm(A[0] * _mono(tuple(a - e for a, e in zip(A[1], E))) + B[0] * _mono(tuple(b - e for b, e in zip(B[1], E))), E)

def _ldiv(A, B):
    """exact division; raises DomainError if the quotient is not a Laurent polynomial"""
    return _norm(A[0] / B[0], tuple(a - b for a, b in zip(A[1], B[1])))

def seed_var(a, n):
    e = [0] * 14; e[a - 1 + (7 if n == 0 else 0)] = 1
    return (_CTX.constant(1), tuple(e))

def march(J, nmax=NSECT):
    """the T-system in the sector J = +1 or -1: y[a][n], n = -1..nmax"""
    y = {a: {-1: seed_var(a, -1), 0: seed_var(a, 0)} for a in range(1, 8)}
    for n in range(0, nmax):
        for a in range(1, 8):
            P = (_CTX.constant(1), _Z)
            for b in NBR[a]: P = _lmul(P, y[b][n])
            one = (_CTX.constant(J if TWIST[a] else 1), _Z)
            y[a][n + 1] = _ldiv(_ladd(one, P), y[a][n - 1])
    return y

def closes(y, J):
    """periodicity y_a(19) = J^{n_a} u_a, y_a(20) = J^{n_a} v_a"""
    ok = True
    for a in range(1, 8):
        s = J if TWIST[a] else 1
        ok &= y[a][NSECT - 1] == (y[a][-1][0] * s, y[a][-1][1]) and y[a][NSECT] == (y[a][0][0] * s, y[a][0][1])
    return ok

def _coeffs(Y):
    Q, E = Y
    return {tuple(int(m) + int(x) for m, x in zip(mm, E)): int(c) for mm, c in zip(Q.monoms(), Q.coeffs())}

def combine(yp, ym):
    """C[a][n] = {c: (A, B)} from the two sectors; also (integral and non-negative, monomial -> exponent injective)"""
    C, ok, inj = {}, True, True
    for a in range(1, 8):
        C[a] = {}
        for n in range(NSECT):
            P, M = _coeffs(yp[a][n]), _coeffs(ym[a][n])
            keys = sorted(set(P) | set(M))
            ex = (np.array(keys, dtype=np.int64) @ SEED) @ _mat(-n)
            d = {}
            for e, row in zip(keys, ex.tolist()):
                p, m = P.get(e, 0), M.get(e, 0)
                ok &= (p + m) % 2 == 0 and p + m >= 0 and p - m >= 0
                c = tuple(row)
                inj &= c not in d
                d[c] = ((p + m) // 2, (p - m) // 2)
            C[a][n] = d
    return C, ok, inj

def solve():
    yp, ym = march(+1), march(-1)
    C, ok, inj = combine(yp, ym)
    return {"yp": yp, "ym": ym, "C": C, "integral": ok, "injective": inj}

def reflect(Cn, a):
    """B_a[19-n] = omega^16 conj B_a[n], IR defects times J^{n_a} (reality and D(-lambda) = J^{n_a} D(lambda))"""
    return {zmul(W, zconj(c)): ((k[1], k[0]) if TWIST[a] else k) for c, k in Cn.items()}

def weight(k, J): return k[0] + J * k[1]

def towers(Ca):
    """exponent -> [(n, (A, B)), ...] over the sectors where it is present"""
    T = {}
    for n in range(NSECT):
        for c, k in Ca[n].items(): T.setdefault(c, []).append((n, k))
    return T

def contiguous(T): return all([n for n, _ in v] == list(range(v[0][0], v[-1][0] + 1)) for v in T.values())

def stokes(Ca, J):
    """at every ray theta = r pi/20 every change of a tower's weight A + J B (switching on or off, or a jump) must happen
    where it is phase-aligned with and subdominant to a tower d present on both sides, (d - c) omega^r in R_{>0}.
    With x = b omega^r: x_d - conj x_d = x_c - conj x_c (compared exactly) and Re x_d > Re x_c, so only the largest Re x
    for each value of x - conj x is needed."""
    num, bad = 0, []
    for r in range(1, NSECT):
        L = {c: weight(k, J) for c, k in Ca[r - 1].items() if weight(k, J)}
        R = {c: weight(k, J) for c, k in Ca[r].items() if weight(k, J)}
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
    return -zval(c) / zval(MASS[a]).real * cmath.exp(1j * ALPHA * theta)

def eye(T, a, J, samples=8):
    """Im E_blue < Im E_b < Im E_red inside every window, for the towers present in the sector J"""
    blue, red = MASS[a], zmul(W, MASS[a])
    pts = bad = 0
    for c, v in T.items():
        if c in (blue, red): continue
        for n, k in v:
            if not weight(k, J): continue
            for j in range(1, samples):
                th = (n + j / samples) * math.pi / NSECT
                pts += 1
                bad += not (f_value(blue, a, th).imag < f_value(c, a, th).imag < f_value(red, a, th).imag)
    return pts, bad

def least_suppressed(Ca, a, J, samples=64):
    blue, red = MASS[a], zmul(W, MASS[a])
    vals, first = {}, []
    for n in range(NSECT):
        pres = [c for c, k in Ca[n].items() if weight(k, J) and c not in (blue, red)]
        if not pres: continue
        for c in pres:
            if c not in vals: vals[c] = zval(c) / zval(MASS[a]).real
        for j in range(1, samples):
            e = cmath.exp(1j * ALPHA * (n + j / samples) * math.pi / NSECT)
            best = min(pres, key=lambda c: (-vals[c] * e).real)
            if best not in first: first.append(best)
    return first

# ----------------------------------------------------------------------------------------------
# multiplicities: the twisted frieze over Z[Z_2]
# ----------------------------------------------------------------------------------------------
def counts(S):
    """T_a[n] = A + B J = sum of the IR defects in S_n (the augmentation e^c -> 1 of y_a(n)), n = -1..20, from both sectors"""
    out = {}
    for a in range(1, 8):
        out[a] = {}
        for n in range(-1, NSECT + 1):
            p = sum(int(c) for c in S["yp"][a][n][0].coeffs()); m = sum(int(c) for c in S["ym"][a][n][0].coeffs())
            out[a][n] = ((p + m) // 2, (p - m) // 2)
    return out

def zz2_mul(x, y): return (x[0] * y[0] + x[1] * y[1], x[0] * y[1] + x[1] * y[0])     # (A + B J)(A' + B' J), J^2 = 1

def mesh_ok(T):
    """T_a[n+1] T_a[n-1] = J^{n_a} + prod_b T_b[n] in Z[Z_2], n = 0..19"""
    ok = True
    for a in range(1, 8):
        for n in range(0, NSECT):
            rhs = (1, 0)
            for b in NBR[a]: rhs = zz2_mul(rhs, T[b][n])
            rhs = (rhs[0], rhs[1] + 1) if TWIST[a] else (rhs[0] + 1, rhs[1])
            ok &= zz2_mul(T[a][n + 1], T[a][n - 1]) == rhs
    return ok

def zz2_text(k):
    if k[1] == 0: return str(k[0])
    if k[0] == 0: return ("" if k[1] == 1 else str(k[1])) + "J"
    return f"{k[0]}+" + ("" if k[1] == 1 else str(k[1])) + "J"

def defect_text(k, html=True):
    """A D_1 + B D_{eps''}"""
    e2 = "ε″"
    parts = []
    if k[0]: parts.append(("" if k[0] == 1 else str(k[0])) + ("D<sub>1</sub>" if html else "D_1"))
    if k[1]: parts.append(("" if k[1] == 1 else str(k[1])) + (f"D<sub>{e2}</sub>" if html else f"D_{e2}"))
    return " + ".join(parts) if parts else "0"

# ----------------------------------------------------------------------------------------------
# data for the 3d plot
# ----------------------------------------------------------------------------------------------
NODES = (7, 1, 2, 6, 3, 5, 4)                                       # by mass
NAME = {7: "σ", 1: "1+ε", 2: "σ+σ′", 6: "1+ε+ε′", 3: "1+2ε+ε′", 5: "2σ+2σ′", 4: "2+3ε+3ε′+ε″"}

# colours by IR defect: blue family D_1, red family J, purple both; borders thick, least suppressed sub-leading thicker
STYLE = {"blue": ["#1c2fd8", 7, "D<sub>1</sub>: leading tower, b = f<sub>a</sub>/f<sub>7</sub>", 1],
         "red": ["#e3241b", 7, "J = D<sub>ε″</sub>: b = ω<sup>16</sup> f<sub>a</sub>/f<sub>7</sub>", 2],
         "D1": ["#6f8fe6", 2, "D<sub>1</sub>", 3], "J": ["#e58a8a", 2, "J = D<sub>ε″</sub>", 4],
         "both": ["#8e44ad", 3, "D<sub>1</sub> + J", 5],
         "D1*": ["#2f5fe0", 5, "D<sub>1</sub>, least suppressed", 6], "J*": ["#d9423a", 5, "J, least suppressed", 7],
         "both*": ["#7a2a9e", 5, "D<sub>1</sub> + J, least suppressed", 8]}

def plot_data(S=None, nodes=NODES):
    S = S or solve()
    C = S["C"]
    variants = []
    for a in nodes:
        T = towers(C[a])
        blue, red = MASS[a], zmul(W, MASS[a])
        ma = zval(MASS[a]).real
        for J in (+1, -1):
            least = set(least_suppressed(C[a], a, J))
            rows = []
            for c, v in sorted(T.items(), key=lambda t: (t[1][0][0], t[1][-1][0])):
                z = zval(c) / ma
                seg = []                                  # split where the IR defect changes
                for n, k in v:
                    if seg and seg[-1][2] == k: seg[-1][1] = n
                    else: seg.append([n, n, k])
                for n0, n1, k in seg:
                    if not weight(k, J): continue
                    if c == blue: st = "blue"
                    elif c == red: st = "red"
                    else: st = ("D1" if k[1] == 0 else "J" if k[0] == 0 else "both") + ("*" if c in least else "")
                    rows.append([round(z.real, 6), round(z.imag, 6), n0, n1,
                                 f"IR defect {defect_text(k)}, weight {weight(k, J):+d}", STYLE[st], "solid"])
            sub = NAME[a]
            variants.append({"key": f"{a},{J}", "count": len(T), "label": f"D({sub}), node {a}, J = {'+1' if J > 0 else '−1'}",
                             "title": f"Tricritical Ising, D<sub>{sub}</sub> (node {a}), sector J = {'+1' if J > 0 else '−1'}: "
                                      f"towers θ ↦ (θ, Im ℰ<sub>b</sub>, Re ℰ<sub>b</sub>),  ℰ<sub>b</sub> = −(f<sub>7</sub>/f<sub>{a}</sub>) b e<sup>iαθ</sup>,  α = 10/9",
                             "value_label": "b" if a == 7 else f"b f<sub>7</sub>/f<sub>{a}</sub>", "towers": rows})
    return {"alpha": ALPHA, "alpha_text": "10/9", "nsect": NSECT, "theta_max": 1, "variants": variants}
