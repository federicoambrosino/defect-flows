"""
cluster.py -- phi_{1,3} in M(2,q): the A_{q-3} T-system of the defects D_(1,s), its frieze, the Conway-Coxeter
triangulation of the q-gon, and the F-polynomials that give the sub-leading exponents (§8, eq. concl-Fib).

Node s = 1..N, N = q-3, carries D_(1,s+1); D_(1,1) = 1 and D_(1,q-1) = J = 1 bound the chain.  With T_s(n) the defect in
sector n, 2 pi n/q < arg(mu) < 2 pi (n+1)/q, the Hirota relation (eq. concl-A1) reads

    T_s(n+1) T_s(n-1) = 1 + T_{s-1}(n) T_{s+1}(n).

Exactly as for E8 and E7, with the seed T_s(-1) = e^{zeta^{-1} a_s}, T_s(0) = e^{a_s} (one exponential next to mu > 0),
zeta = e^{i pi/(q-2)} (one sector multiplies mu^alpha, alpha = q/(2(q-2)), by zeta) and a_s = [s+1]-type masses
a_s = sin(s pi/(q-2)) / sin(pi/(q-2)), every T_s(n) = sum_{c in zeta^n B_s[n]} e^c is a Laurent polynomial in the seed.

The T-system splits by the parity of s+n into two copies of the cluster algebra of type A_N (bipartite belt).  In each,
the cluster variables with principal coefficients obey the separation formula of Fomin-Zelevinsky (CA IV)

    x = x^g F(y^),      y^_j = y_j prod_i x_i^{b_ij},

so every exponent of T_s(n) is (g + B m) . log(seed) for a monomial y^m of the F-polynomial F.  Integer multiplicities
are the coefficients of F, and setting every exponential to 1 gives the frieze.
"""
import cmath, math
import flint

# ----------------------------------------------------------------------------------------------
# integers: frieze, Fibonacci, Conway-Coxeter
# ----------------------------------------------------------------------------------------------
def fib(k):
    a, b = 0, 1
    for _ in range(k): a, b = b, a + b
    return a

def frieze(q, nmax=None):
    """t[s][n], s = 1..q-3, n = -1..nmax: the T-system from 1's (every exponential -> 1); also whether every division is exact"""
    N, nmax = q - 3, nmax if nmax is not None else 2 * q
    t = {s: {-1: 1, 0: 1} for s in range(1, N + 1)}
    exact = True
    for n in range(0, nmax):
        for s in range(1, N + 1):
            num = 1
            for l in (s - 1, s + 1):
                if 1 <= l <= N: num *= t[l][n]
            exact &= (1 + num) % t[s][n - 1] == 0
            t[s][n + 1] = (1 + num) // t[s][n - 1]
    return t, exact

def count_formula(s, n, q):
    """(8.6): the number of exponentials of D_(1,s) in sector n"""
    m = min(n, q - 1 - n)
    return fib(2 * m + 1) if m < s else fib(2 * s)

def quiddity(q, t):
    """a_k = t_1(2k+1), k = 0..q-1: the D_(1,2) row read at odd n"""
    return [t[1][(2 * k + 1) % q] for k in range(q)]

def conway_coxeter(a):
    """m[(i, j)], 0 <= i < q, i <= j <= i + q: the frieze of the quiddity sequence a"""
    q, m = len(a), {}
    for i in range(q):
        m[(i, i)], m[(i, i + 1)] = 0, 1
        for j in range(i + 1, i + q):
            m[(i, j + 1)] = a[j % q] * m[(i, j)] - m[(i, j - 1)]
    return m

def half(x, q):
    """x/2 mod q (q odd)"""
    return (x * (q + 1) // 2) % q

def cc_entry(m, i, j, q):
    i %= q; j = i + ((j - i) % q)
    return m[(i, j)]

def triangulate(a):
    """ear clipping: a vertex with a_k = 1 is an ear; returns (diagonals, ok)"""
    a = list(a); verts = list(range(len(a))); diags = []
    while len(verts) > 3:
        k = next((idx for idx, v in enumerate(verts) if a[v] == 1), None)
        if k is None: return diags, False
        p, nx = verts[k - 1], verts[(k + 1) % len(verts)]
        diags.append(tuple(sorted((p, nx)))); a[p] -= 1; a[nx] -= 1; verts.pop(k)
    return diags, all(a[v] == 1 for v in verts)

def triangles_at(q, diags):
    """number of triangles of the triangulation incident to each vertex"""
    deg = [0] * q
    for i, j in diags: deg[i] += 1; deg[j] += 1
    return [d + 1 for d in deg]

def polygon_svg(q, diags, labels, size=230):
    """the q-gon with its diagonals; vertex k labelled with labels[k]"""
    r, c = size * 0.36, size / 2
    pt = lambda k: (c + r * math.sin(2 * math.pi * k / q), c - r * math.cos(2 * math.pi * k / q))
    s = [f'<svg viewBox="0 0 {size} {size}" width="{size}" height="{size}" xmlns="http://www.w3.org/2000/svg" class="poly">']
    P = [pt(k) for k in range(q)]
    s.append('<polygon fill="#fbfaf6" stroke="#1f2328" stroke-width="1.6" points="' +
             " ".join(f"{x:.1f},{y:.1f}" for x, y in P) + '"/>')
    for i, j in diags:
        s.append(f'<line x1="{P[i][0]:.1f}" y1="{P[i][1]:.1f}" x2="{P[j][0]:.1f}" y2="{P[j][1]:.1f}" stroke="#2f7f95" stroke-width="1.6"/>')
    for k, (x, y) in enumerate(P):
        lx, ly = c + (x - c) * 1.2, c + (y - c) * 1.2
        s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="#1f2328"/>')
        s.append(f'<text x="{lx:.1f}" y="{ly + 4:.1f}" text-anchor="middle" font-size="12" fill="#1f2328">{labels[k]}</text>')
    s.append("</svg>")
    return "".join(s)

# ----------------------------------------------------------------------------------------------
# Laurent polynomials (P, E) = P * z^E over flint's fmpz_mpoly
# ----------------------------------------------------------------------------------------------
class Laurent:
    def __init__(self, nvars):
        self.ctx = flint.fmpz_mpoly_ctx.get(("z", nvars), "degrevlex")
        self.n = nvars
        self.zero_e = (0,) * nvars
    def mono(self, e): return self.ctx.term(exp_vec=tuple(e))
    def one(self): return (self.ctx.constant(1), self.zero_e)
    def var(self, i, power=1):
        e = [0] * self.n; e[i] = power
        return (self.ctx.constant(1), tuple(e))
    def monomial(self, e):
        """z^e with e any integer vector"""
        return (self.ctx.constant(1), tuple(e))
    def norm(self, P, E):
        if P == 0: return P, self.zero_e
        g = P.term_content(); gm = g.monoms()[0]
        if any(gm): P = P / g; E = tuple(a + b for a, b in zip(E, gm))
        return P, E
    def mul(self, A, B): return A[0] * B[0], tuple(a + b for a, b in zip(A[1], B[1]))
    def add(self, A, B):
        E = tuple(min(a, b) for a, b in zip(A[1], B[1]))
        return self.norm(A[0] * self.mono([a - e for a, e in zip(A[1], E)]) + B[0] * self.mono([b - e for b, e in zip(B[1], E)]), E)
    def div(self, A, B):
        """exact; raises if the quotient is not a Laurent polynomial"""
        return self.norm(A[0] / B[0], tuple(a - b for a, b in zip(A[1], B[1])))
    def terms(self, A):
        """{exponent vector: coefficient}"""
        P, E = A
        return {tuple(int(m) + int(x) for m, x in zip(mm, E)): int(c) for mm, c in zip(P.monoms(), P.coeffs())}

# ----------------------------------------------------------------------------------------------
# the coefficient-free T-system in the 2N seed variables u_s = T_s(-1), v_s = T_s(0)
# ----------------------------------------------------------------------------------------------
def march(q, nmax=None):
    """T[s][n], n = -1..nmax, as Laurent polynomials in z_0..z_{N-1} = u_1..u_N, z_N..z_{2N-1} = v_1..v_N"""
    N = q - 3; nmax = nmax if nmax is not None else q
    L = Laurent(2 * N)
    T = {s: {-1: L.var(s - 1), 0: L.var(N + s - 1)} for s in range(1, N + 1)}
    for n in range(0, nmax):
        for s in range(1, N + 1):
            P = L.one()
            for l in (s - 1, s + 1):
                if 1 <= l <= N: P = L.mul(P, T[l][n])
            T[s][n + 1] = L.div(L.add(L.one(), P), T[s][n - 1])
    return L, T

# ----------------------------------------------------------------------------------------------
# principal coefficients in the bipartite belt
# ----------------------------------------------------------------------------------------------
def belt(q, cls, nmax=None):
    """The parity class s + n = cls mod 2 as a cluster algebra of type A_N with principal coefficients.
    Initial cluster x_s = T_s(n_s), n_s in {-1, 0} with s + n_s = cls mod 2; nodes with n_s = -1 mutate first.
    Returns (L, B0, nseed, X) with X[(s, n)] the cluster variable T_s(n) as a Laurent polynomial in
    z_0..z_{N-1} = x_1..x_N and z_N..z_{2N-1} = y_1..y_N."""
    N = q - 3; nmax = nmax if nmax is not None else q
    L = Laurent(2 * N)
    nseed = {s: (-1 if (s - 1 + cls) % 2 == 0 else 0) for s in range(1, N + 1)}
    first = {s for s in nseed if nseed[s] == -1}
    B = [[0] * N for _ in range(N)]
    for i in range(1, N + 1):
        for k in (i - 1, i + 1):
            if 1 <= k <= N: B[i - 1][k - 1] = 1 if k in first else -1          # b_ik
    B0 = [row[:] for row in B]
    C = [[1 if i == j else 0 for j in range(N)] for i in range(N)]             # C[j] = c-vector of y_j
    x = {s: L.var(s - 1) for s in range(1, N + 1)}
    at = dict(nseed)                                                            # current n of node s
    X = {(s, nseed[s]): x[s] for s in range(1, N + 1)}
    order = sorted(first) + sorted(set(nseed) - first)
    while min(at.values()) < nmax - 1:
        for group in (sorted(first), sorted(set(nseed) - first)):
            for k in group:
                kk = k - 1
                ck = C[kk]
                plus, minus = L.monomial([0] * N + [max(c, 0) for c in ck]), L.monomial([0] * N + [max(-c, 0) for c in ck])
                for i in range(N):
                    b = B[i][kk]
                    if b > 0: plus = L.mul(plus, x[i + 1])
                    elif b < 0: minus = L.mul(minus, x[i + 1])
                xk = L.div(L.add(plus, minus), x[k])
                # mutate the c-vectors and B
                newC = [row[:] for row in C]
                newC[kk] = [-c for c in ck]
                for j in range(N):
                    if j == kk: continue
                    bkj = B[kk][j]
                    newC[j] = [C[j][r] + max(bkj, 0) * ck[r] - bkj * min(ck[r], 0) for r in range(N)]
                newB = [row[:] for row in B]
                for i in range(N):
                    for j in range(N):
                        if i == kk or j == kk: newB[i][j] = -B[i][j]
                        else: newB[i][j] = B[i][j] + (1 if B[i][kk] > 0 else -1 if B[i][kk] < 0 else 0) * max(B[i][kk] * B[kk][j], 0)
                C, B = newC, newB
                x[k] = xk; at[k] += 2
                X[(k, at[k])] = xk
    return L, B0, nseed, X

def separate(L, B0, A, N):
    """F-polynomial and g-vector of a principal-coefficient cluster variable A; also whether A = x^g F(y^)"""
    terms = L.terms(A)
    F, g = {}, None
    for e, c in terms.items():
        ex, ey = e[:N], e[N:]
        F[ey] = F.get(ey, 0) + c
        if not any(ey): g = ex
    if g is None: return None, None, False
    rebuilt = {}
    for m, c in F.items():
        ex = tuple(g[i] + sum(B0[i][j] * m[j] for j in range(N)) for i in range(N))
        rebuilt[ex + m] = rebuilt.get(ex + m, 0) + c
    return F, g, rebuilt == terms

def fpoly_latex(F, N):
    """F as LaTeX in y_1..y_N, terms by total degree"""
    def mono(m):
        s = "".join(f"y_{{{j + 1}}}" + (f"^{{{k}}}" if k > 1 else "") for j, k in enumerate(m) if k)
        return s or "1"
    items = sorted(F.items(), key=lambda t: (sum(t[0]), [-k for k in t[0]]))
    out = []
    for m, c in items:
        out.append((str(c) if c != 1 else "") + mono(m) if mono(m) != "1" else str(c))
    return "+".join(out)

def masses(q):
    """a_s = sin(s pi/(q-2)) / sin(pi/(q-2)), s = 1..q-3 (node s = D_(1,s+1))"""
    return {s: math.sin(s * math.pi / (q - 2)) / math.sin(math.pi / (q - 2)) for s in range(1, q - 2)}

def exponents(q, s, n, terms, nseed):
    """B_s[n] = zeta^{-n} {log of each monomial}, for terms over the cluster x_t = T_t(n_t) (dict exponent -> mult)"""
    zeta = cmath.exp(1j * math.pi / (q - 2)); a = masses(q); N = q - 3
    logx = [zeta ** nseed[t] * a[t] for t in range(1, N + 1)]
    out = []
    for e, c in terms.items():
        z = sum(e[i] * logx[i] for i in range(N))
        out += [z * zeta ** (-n)] * c
    return out

def exact_key(q, e, nseed):
    """an exact label of the exponent of the monomial x^e (up to the common factor zeta^{-n}/(zeta - zeta^{-1})):
    sum_t e_t zeta^{n_t} (zeta^t - zeta^{-t}) in Z[zeta] = Z[x]/Phi_{2(q-2)}, zeta = e^{i pi/(q-2)}"""
    M = 2 * (q - 2)
    coef = [0] * M
    for t, k in enumerate(e, start=1):
        if not k: continue
        coef[(nseed[t] + t) % M] += k
        coef[(nseed[t] - t) % M] -= k
    r = flint.fmpz_poly(coef) % flint.fmpz_poly.cyclotomic(M)
    return tuple(int(c) for c in r.coeffs())

def sector_data(q, cls):
    """{(s, n): (F, g, separated, terms over the cluster)} for 0 <= n <= q-1 in the parity class cls"""
    N = q - 3
    L, B0, nseed, X = belt(q, cls, nmax=q)
    out = {}
    for (s, n), A in X.items():
        if not 0 <= n <= q - 1: continue
        F, g, sep = separate(L, B0, A, N)
        mons = {}
        for m, c in F.items():
            ex = tuple(g[i] + sum(B0[i][j] * m[j] for j in range(N)) for i in range(N))
            mons[ex] = mons.get(ex, 0) + c
        out[(s, n)] = (F, g, sep, mons)
    return L, B0, nseed, X, out
