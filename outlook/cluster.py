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
    """Number of terms with multiplicity, including reflected labels and periodic sectors."""
    n %= q
    return fib(min(2 * min(s, q - s), 2 * min(n, q - 1 - n) + 1))


def rate_counts(q, nseed, terms):
    """Return the term count and the multiplicity of every distinct cyclotomic rate."""
    from collections import Counter
    keys = Counter()
    for e, c in terms.items():
        keys[exact_key(q, e, nseed)] += c
    return sum(keys.values()), keys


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

# ----------------------------------------------------------------------------------------------
# the frieze of F-polynomials, and the rates of the exponentials (pictures for the page)
# ----------------------------------------------------------------------------------------------
def fpoly_frieze(q, cls):
    """{(s, n): F} for -1 <= n <= q-1, s + n = cls mod 2, with the seed; and nseed"""
    N = q - 3
    L, B0, nseed, X = belt(q, cls, nmax=q)
    out = {}
    for (s, n), A in X.items():
        if -1 <= n <= q - 1:
            out[(s, n)] = separate(L, B0, A, N)[0]
    return out, nseed

def frieze_html(q, cls):
    """the frieze of one parity class as a staggered table: row s (D_(1,s+1)), column n (sector); F_{s,n}(y) with its
    value at y = 1 underneath; rows of 1's for D_(1,1) and D_(1,q-1) = J; the seed cluster x_s marked"""
    N = q - 3
    Fs, nseed = fpoly_frieze(q, cls)
    ns = list(range(-1, q))
    head = "<tr><th></th>" + "".join(f"<th>{n}</th>" for n in ns) + "</tr>"
    rows = []
    for s in range(0, N + 2):
        lab = "$\\mathcal D_{(1,1)}$" if s == 0 else "$J$" if s == N + 1 else f"$\\mathcal D_{{(1,{s + 1})}}$"
        cells = []
        for n in ns:
            if (s + n - cls) % 2:
                cells.append("<td></td>"); continue
            if s in (0, N + 1):
                cells.append('<td class="one">1</td>'); continue
            F = Fs.get((s, n))
            if F is None:
                cells.append("<td></td>"); continue
            if n == nseed[s]:
                cells.append(f'<td class="seed">$x_{{{s}}}$</td>'); continue
            cells.append(f'<td>${fpoly_latex(F, N)}$<span class="m">{sum(F.values())}</span></td>')
        rows.append(f"<tr><th>{lab}</th>" + "".join(cells) + "</tr>")
    return f'<div class="frieze-wrap"><table class="frieze">{head}{"".join(rows)}</table></div>'

def rates(q, s):
    """exponentials of D_(1,s+1) (node s): {b: sorted list of sectors n where it occurs}, and the per-sector lists of b,
    b complex with |e^{b kappa lambda^alpha}| = e^{kappa |lambda|^alpha Re(b e^{i alpha theta})}, alpha = q/(2(q-2))"""
    per = {}
    for cls in (0, 1):
        L, B0, nseed, X, D = sector_data(q, cls)
        for (t, n), (F, g, sep, mons) in D.items():
            if t == s: per[n] = exponents(q, s, n, mons, nseed)
    key = lambda b: (round(b.real, 9), round(b.imag, 9))
    support, rep = {}, {}
    for n in range(q):
        for b in per[n]:
            k = key(b); rep[k] = b; support.setdefault(k, set()).add(n)
    return {rep[k]: sorted(v) for k, v in support.items()}, per

def rate(b, theta, q):
    return (b * cmath.exp(1j * q / (2 * (q - 2)) * theta)).real

def leading(q, per, theta):
    """the largest rate among the exponentials per[n] of the sector containing theta"""
    n = min(int(theta / (2 * math.pi / q)), q - 1)
    return max(rate(b, theta, q) for b in per[n])


# the tower colours of the E8 and E7 pages (web/app.js): blue and red the two leading exponentials, a palette for the
# least suppressed sub-leading ones, grey for the others
BLUE, RED, GREY = "#1c2fd8", "#e3241b", "rgba(70,70,70,0.8)"
PALETTE = ["#ff8a00", "#2fc52f", "#a04fd0", "#00a6a6", "#f07878"]

def _key(b):
    return (round(b.real, 9), round(b.imag, 9))

def roles(q, s):
    """blue = a_s (leading next to theta = 0), red = e^{-2 pi i alpha} a_s (the same exponential continued once around
    lambda = 0, leading next to theta = 2 pi), and the least suppressed sub-leading exponentials in order of first
    appearance; returns (sup, per, blue, red, least)"""
    sup, per = rates(q, s)
    alpha = q / (2 * (q - 2)); sec = 2 * math.pi / q
    a = masses(q)[s]
    blue, red = _key(a), _key(a * cmath.exp(-2j * math.pi * alpha))
    least = []
    for n in range(q):
        pres = {_key(b): b for b in per[n] if _key(b) not in (blue, red)}
        if not pres: continue
        for j in range(1, 64):
            k = max(pres, key=lambda k: rate(pres[k], (n + j / 64) * sec, q))
            if k not in least: least.append(k)
    return sup, per, blue, red, least

def plot_data(qs=(5, 7, 9, 11, 13)):
    """the 3d plot of web/app.js: one variant per (q, s), each exponential b as [Re, Im of b/a_s, first sector, last
    sector, note, colour, dash]; colour -2 blue, -1 red, k-th least suppressed, None grey"""
    variants = []
    for q in qs:
        alpha = f"{q}/{2 * (q - 2)}"
        for s in range(1, (q - 3) // 2 + 1 + (q % 2 == 0)):
            sup, per, blue, red, least = roles(q, s)
            a = masses(q)[s]; col = {k: i for i, k in enumerate(least)}
            rows = []
            for b, ns in sorted(sup.items(), key=lambda t: (t[1][0], t[1][-1])):
                k = _key(b)
                colour = [BLUE, 7, "b = a<sub>s</sub>: leading", 1] if k == blue else \
                         [RED, 7, "b = e<sup>−2πiα</sup>a<sub>s</sub>", 2] if k == red else col.get(k)
                mult = {n: sum(1 for c in per[n] if _key(c) == k) for n in ns}
                seg = []
                for n in ns:                               # split at gaps and where the multiplicity jumps
                    if seg and seg[-1][1] == n - 1 and seg[-1][2] == mult[n]: seg[-1][1] = n
                    else: seg.append([n, n, mult[n]])
                for n0, n1, m in seg:
                    rows.append([round(b.real / a, 6), round(b.imag / a, 6), n0, n1,
                                 "IR defect " + ("" if m == 1 else f"{m}") + "D<sub>1</sub>", colour, "solid"])
            variants.append({"key": f"{q}_{s}", "label": f"M(2,{q})  D(1,{s + 1})",
                             "title": f"M(2,{q}), D(1,{s + 1}): towers θ ↦ (θ, Im ℰ<sub>b</sub>, Re ℰ<sub>b</sub>),  "
                                      f"ℰ<sub>b</sub> = −(b/a<sub>s</sub>) e<sup>iαθ</sup>,  α = {alpha}",
                             "value_label": "b/a<sub>s</sub>", "alpha": q / (2 * (q - 2)), "nsect": q,
                             "counts": [len({_key(b) for b in per[n]}) for n in range(q)], "towers": rows})
    return {"alpha": None, "nsect": None, "theta_max": 2, "variants": variants}

def rates_svg(q, s, W=620, H=470):
    """two panels: every exponential's rate Re(b e^{i alpha theta}) over the sectors where it occurs, coloured as the
    towers (blue, red, least suppressed, grey), and below the number of distinct exponentials per sector"""
    sup, per, blue, red, least = roles(q, s)
    col = {k: PALETTE[i % len(PALETTE)] for i, k in enumerate(least)}
    sec = 2 * math.pi / q
    x0, x1 = 58, W - 14
    top, bot = (34, 290), (330, H - 40)
    vals = [rate(b, t, q) for b, ns in sup.items() for n in ns for t in (n * sec, (n + 1) * sec, (n + .5) * sec)]
    lo, hi = min(vals), max(vals)
    pad = 0.06 * (hi - lo); lo -= pad; hi += pad
    X = lambda t: x0 + (x1 - x0) * t / (2 * math.pi)
    Y = lambda r: top[1] - (top[1] - top[0]) * (r - lo) / (hi - lo)
    o = [f'<svg viewBox="0 0 {W} {H}" width="100%" style="max-width:{W}px" xmlns="http://www.w3.org/2000/svg" '
         f'font-family="var(--sans), sans-serif" font-size="12">']
    for n in range(q + 1):
        o.append(f'<line x1="{X(n * sec):.1f}" x2="{X(n * sec):.1f}" y1="{top[0]}" y2="{bot[1]}" stroke="#d6dde2" stroke-width="0.7"/>')
    step = 10 ** math.floor(math.log10((hi - lo) / 4)); step *= 2 if (hi - lo) / step > 10 else 1
    v = math.ceil(lo / step) * step
    while v <= hi:
        o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="#eef1f3"/>'
                 f'<text x="{x0 - 6}" y="{Y(v) + 4:.1f}" text-anchor="end" fill="#55636e">{v:g}</text>')
        v += step
    layers = {0: [], 1: [], 2: []}
    for b, ns in sup.items():
        k = _key(b)
        if k in (blue, red): c, w, z = (BLUE if k == blue else RED), 3.4, 2
        elif k in col: c, w, z = col[k], 2.2, 1
        else: c, w, z = GREY, 1.0, 0
        runs, cur = [], [ns[0]]
        for n in ns[1:]:
            if n == cur[-1] + 1: cur.append(n)
            else: runs.append(cur); cur = [n]
        runs.append(cur)
        for r in runs:
            a, e = r[0] * sec, (r[-1] + 1) * sec
            pts = " ".join(f"{X(t):.1f},{Y(rate(b, t, q)):.1f}" for t in (a + (e - a) * i / 40 for i in range(41)))
            layers[z].append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round"/>')
    for z in (0, 1, 2): o += layers[z]
    o.append(f'<line x1="{x0}" x2="{x0}" y1="{top[0]}" y2="{top[1]}" stroke="#7b8993"/>'
             f'<text x="14" y="{(top[0] + top[1]) / 2}" transform="rotate(-90 14 {(top[0] + top[1]) / 2})" text-anchor="middle" '
             f'fill="#172b3b">rate Re(b e^(iαθ))</text>')
    cnt = [len({_key(b) for b in per[n]}) for n in range(q)]
    cmax = max(cnt) + 1
    YB = lambda c: bot[1] - (bot[1] - bot[0]) * c / cmax
    for n, c in enumerate(cnt):
        o.append(f'<rect x="{X(n * sec):.1f}" y="{YB(c):.1f}" width="{X(sec) - x0:.1f}" height="{YB(1) - YB(c):.1f}" fill="#c9cdd1" stroke="white" stroke-width="0.6"/>'
                 f'<rect x="{X(n * sec):.1f}" y="{YB(1):.1f}" width="{X(sec) - x0:.1f}" height="{bot[1] - YB(1):.1f}" '
                 f'fill="{BLUE if (n + .5) * sec < math.pi else RED}" stroke="white" stroke-width="0.6"/>'
                 f'<text x="{X((n + .5) * sec):.1f}" y="{YB(c) - 4:.1f}" text-anchor="middle" fill="#172b3b">{c}</text>')
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{bot[1]}" y2="{bot[1]}" stroke="#7b8993"/>'
             f'<text x="14" y="{(bot[0] + bot[1]) / 2}" transform="rotate(-90 14 {(bot[0] + bot[1]) / 2})" text-anchor="middle" '
             f'fill="#172b3b">number</text>')
    for k, lab in enumerate(["0", "π/2", "π", "3π/2", "2π"]):
        o.append(f'<text x="{X(k * math.pi / 2):.1f}" y="{bot[1] + 16}" text-anchor="middle" fill="#55636e">{lab}</text>')
    o.append(f'<text x="{(x0 + x1) / 2}" y="{H - 6}" text-anchor="middle" fill="#172b3b">θ = arg λ</text>')
    lx = x1 - 330
    o.append(f'<text x="{x0}" y="18" fill="#172b3b" font-size="14">M(2,{q}): D(1,{s + 1})</text>')
    for i, (c, w, lab) in enumerate([(BLUE, 3.4, "b = aₛ"), (RED, 3.4, "b = e^(−2πiα)aₛ"), (PALETTE[0], 2.2, "least suppressed"), (GREY, 1, "other")]):
        xx = lx + [0, 62, 178, 288][i]
        o.append(f'<line x1="{xx}" x2="{xx + 18}" y1="14" y2="14" stroke="{c}" stroke-width="{w}"/>'
                 f'<text x="{xx + 22}" y="18" fill="#172b3b" font-size="11">{lab}</text>')
    o.append("</svg>")
    return "".join(o)

def cc_frieze_html(q):
    """the integer frieze of multiplicities in Conway-Coxeter form: rows 0, 1, M_2, ..., M_{q-2}, 1, 0 (row s+1 is
    D_(1,s+1)), staggered, entries at s + n even for n = 0..2q; each interior entry carries the determinant of its
    diamond as a tooltip"""
    N = q - 3
    t, _ = frieze(q, nmax=2 * q + 2)
    val = lambda s, n: 0 if s in (-1, N + 2) else 1 if s in (0, N + 1) else t[s][n]
    ns = list(range(0, 2 * q + 1))
    head = "<tr><th></th>" + "".join(f"<th>{n % q}</th>" for n in ns) + "</tr>"
    rows = []
    for s in range(-1, N + 3):
        lab = "" if s in (-1, N + 2) else "$\\mathcal D_{(1,1)}$" if s == 0 else "$J$" if s == N + 1 else f"$\\mathcal D_{{(1,{s + 1})}}$"
        cells = []
        for n in ns:
            if (s + n) % 2:
                cells.append("<td></td>"); continue
            v = val(s, n)
            cls = "zero" if s in (-1, N + 2) else "one" if s in (0, N + 1) else "a" if s == 1 else ""
            tip = ""
            if 0 <= s <= N + 1 and 0 < n < 2 * q:
                a, d, b, c = val(s, n - 1), val(s, n + 1), val(s - 1, n), val(s + 1, n)
                tip = f' title="{a}·{d} − {b}·{c} = {a * d - b * c}"'
            cells.append(f'<td class="{cls}"{tip}>{v}</td>')
        rows.append(f"<tr><th>{lab}</th>" + "".join(cells) + "</tr>")
    return f'<div class="frieze-wrap"><table class="frieze cc">{head}{"".join(rows)}</table></div>'

def diamonds_ok(q, span=None):
    """every diamond  b / a d / c  of the frieze (rows of 0 and 1 included) has ad - bc = 1"""
    N = q - 3; span = span or 2 * q
    t, _ = frieze(q, nmax=span + 2)
    val = lambda s, n: 0 if s in (-1, N + 2) else 1 if s in (0, N + 1) else t[s][n]
    return all(val(s, n - 1) * val(s, n + 1) - val(s - 1, n) * val(s + 1, n) == 1
               for s in range(0, N + 2) for n in range(1, span))


def dominance(q):
    """Certify both endpoints of each interval. Split at pi when it is interior.

    A rate difference is a first harmonic in alpha*theta. Sine interpolation
    on an interval shorter than pi extends the endpoint inequalities.
    Exact conjugation detects ties before using Arb to certify strict signs.
    """
    from flint import fmpz_poly, arb
    from functools import lru_cache
    from collections import Counter
    x = fmpz_poly([0, 1])
    N = 4 * (q - 2)
    mod = fmpz_poly.cyclotomic(N)

    def u(i):
        return x ** (i % N) % mod

    @lru_cache(None)
    def sign(c):
        f = fmpz_poly(list(c))
        anti = (f - f(u(-1))) % mod
        if not anti:
            return 0
        v = sum((int(t) * (arb.pi() * (2 * i) / N).sin() for i, t in enumerate(c)))
        if v > 0:
            return 1
        if v < 0:
            return -1
        raise ArithmeticError('Interval too wide')

    def sgn(f):
        return sign(tuple((int(t) for t in (f % mod).coeffs())))
    all_rates = {}
    for cls in [0, 1]:
        _, _, nseed, _, data = sector_data(q, cls)
        for (s, n), (_, _, _, terms) in data.items():
            rates = Counter()
            for e, c in terms.items():
                key = fmpz_poly(list(exact_key(q, e, nseed)))
                z = key(x * x) * u(-2 * n) % mod
                rates[tuple((int(t) for t in z.coeffs()))] += c
            all_rates[s, n] = rates
    tested = 0
    for s in range(1, q - 2):
        blue = (u(2 * s) - u(-2 * s)) % mod
        red = blue * u(-2 * q) % mod
        for n in range(q):
            rates = all_rates[s, n]
            a, b = (2 * n, 2 * n + 2)
            intervals = [(a, b)] if q != a + 1 else [(a, q), (q, b)]
            if q == a + 1:
                assert rates[tuple((int(t) for t in blue.coeffs()))] == rates[tuple((int(t) for t in red.coeffs()))] == 1
            for l, r in intervals:
                best = blue if r <= q else red
                assert rates[tuple((int(t) for t in best.coeffs()))] == 1
                for key in rates:
                    z = fmpz_poly(list(key))
                    if z == best:
                        continue
                    for j in [l, r]:
                        v = sgn((best - z) * u(j))
                        if j == q and (z == blue or z == red):
                            assert v == 0
                        else:
                            assert v > 0, (q, s, n, j, v)
                    tested += 1
    return tested
