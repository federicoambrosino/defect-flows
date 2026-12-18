r"""
a22runs.py -- the A2(2) T-system for phi_(1,2)-perturbed defects of the (1,s) row of M(p,q), model by model and for
generic A = e^{i pi p/(2q)}.  Each function reports into a Report: a check per certified statement, tables of dimensions.

  chain(p, q)    p odd or p = 0 mod 4: the chain T^(m), (C)_m for m < q-2, and the truncation at m = q-2
  breaks(p, q)   p = 2 mod 4: first reducible quotient, continuation and the next direct extension obstruction
  scan(p, q)     exact reducibility polynomial of X(mu) X(lambda) over the cyclotomic field
  generic(M)     uniformly in A: (S), the fusion procedure and (C)_m for m < M, exactly over Q(A)

X = T^(1) = D_{(1,1)+(1,2)} is the fundamental defect; the coupling lambda sits on the arrows (1,1) <-> (1,2).
All statements are exact: found modulo primes, then verified over Q(zeta_{4q}) (or Q(A)), see a22/gmorph.py.
"""
import time

if not __debug__:
    raise RuntimeError("Row certificates require assertions. Run without -O or -OO.")
from .a22.row import Row
from .a22.gquiver import Rep, fuse, topological
from .a22 import gmorph as G
from .a22.cyclo import FMat
from flint import fmpq_mat, fmpq, fmpz_mpoly_ctx
from functools import lru_cache

def X3(R, lam=None):
    F = R.F; dims = [0] * R.nv; dims[0] = dims[1] = 1
    return Rep(R, dims, {(0, 1): FMat.from_entries(F, [[1]]), (1, 0): FMat.from_entries(F, [[lam or F.one()]])}, "X")

def _d(dims):
    """dimension vector without trailing zeros, as (d_{(1,1)}, d_{(1,2)}, ...)"""
    d = list(dims)
    while d and d[-1] == 0: d.pop()
    return "(" + ",".join(map(str, d)) + ")"

def _try(out, label, fn):
    """run a certification; a failed certificate (AssertionError) is a failed check, not a crash"""
    try:
        result = fn()
        if not result:
            raise AssertionError("missing certificate")
        out.check(label, True)
        return result
    except AssertionError as e:
        out.check(label, False, str(e)[:120]); return None

def recurrence(p, q):
    """Construct the polynomial without division, then compare every coefficient."""
    n = 4 * q
    ctx = fmpz_mpoly_ctx.get([f'x{i}' for i in range(n)] + ['J'], 'lex')
    gen = ctx.gens()
    x = lambda k: gen[k % n]

    @lru_cache(None)
    def H(m, k):
        if m == -1:
            return ctx.constant(0)
        if m == 0:
            return ctx.constant(1)
        if m == 1:
            return x(k)
        return H(m - 1, k + p) * x(k - (m - 1) * p) - H(m - 2, k + 2 * p) * x(k + (2 - m) * p + 2 * q) + H(m - 3, k + 3 * p)
    for m in range(1, q - 1):
        assert H(m, p) * H(m, -p) == H(m + 1, 0) * H(m - 1, 0) + H(m, 2 * q)
    if p % 4 == 2:
        return None
    rel = H(q - 1, 0) - (H(q - 2, 0) if p % 2 else gen[-1] * H(q - 2, 2 * q))
    old, exact = closed_relation(p, q)
    assert exact and rel.to_dict() == old
    return len(old)

def build(p, q, rows=None):
    """Build through q-1. Both sequences are needed to eliminate the intermediate S."""
    row = Row(p, q)
    X = X3(row)
    J = topological(row, q - 2)
    T = {0: topological(row, 0), 1: X}
    for m in range(1, q - 1):
        Z = fuse(T[m].shift(p), X.shift(-m * p))
        if m == 1:
            S = X.shift(2 * q)
        else:
            Y = fuse(T[m - 1].shift(2 * p), X.shift((1 - m) * p + 2 * q))
            L = T[m - 2].shift(3 * p)
            seq = G.certified_ses(L, Y, 'short')
            S = seq.Q
        seq = G.certified_ses(S, Z, 'long')
        Q = seq.Q
        if m < q - 2:
            assert Q.dims == tuple((int(i <= m + 1) for i in range(row.nv)))
        if rows is not None:
            rows[m] = [str(m), _d(Z.dims), _d(S.dims), _d(Q.dims), str(seq.identities)]
        T[m + 1] = Q
    return (T, J)

def commute(X):
    """Ten exact maps force the nine-column affine Hom system to drop rank generically."""
    for t in range(2, 12):
        Y = X3(X.cat, X.cat.F.const(t))
        V, W = (fuse(X, Y), fuse(Y, X))
        assert V.dims == W.dims and sum((d * d for d in V.dims)) == 9
        assert G.hom_dim(V, W) == 1
        G.certified_iso(V, W, 'commutativity')

def closure(p, q, rows=None):
    assert p % 4 != 2
    T, J = build(p, q, rows)
    commute(T[1])
    m = q - 2
    top = T[m] if p % 2 else fuse(J, T[m].shift(2 * q))
    G.certified_iso(top, T[m + 1], 'top')
    assert recurrence(p, q) > 0
    return (T, J)

def chain(p, q, out):
    t0 = time.time()
    k = q - 2
    trunc = "T^{(q-1)}=T^{(q-2)}(\\lambda)" if p % 2 else "T^{(q-1)}=J\\,T^{(q-2)}(-\\lambda)"
    rows = {}
    T, J = closure(p, q, rows)
    out.check(rf"the chain is built up to $T^{{({q-1})}}$, the isomorphism at the top holds, and the recursion reproduces the closed relation",
              len(rows) == k)
    out.table(["$m$", r"$T^{(m)}(A\lambda)X(A^{-m}\lambda)$", "sub", r"quotient $T^{(m+1)}$", "identities"],
              [rows[m] for m in sorted(rows)], r"Dimension vectors over $(1,1),(1,2),\dots$")
    crow = []
    def C(m):
        Z = fuse(T[m].shift(p), T[m].shift(-p))
        ses = G.certified_ses(T[m].shift(2 * q), Z, f"C{m}")
        P = fuse(T[m + 1], T[m - 1]) if m > 1 else T[2]
        iso, meth = G.certified_iso(P, ses.Q, f"C{m}")
        crow.append([str(m), _d(Z.dims), _d(ses.Q.dims), str(ses.identities), meth])
        return True
    ok = all(_try(out, rf"$(C)_{{{m}}}$: $0\to T^{{({m})}}(-\lambda)\to T^{{({m})}}(A\lambda)T^{{({m})}}(A^{{-1}}\lambda)\to "
                       rf"T^{{({m + 1})}}(\lambda)T^{{({m - 1})}}(\lambda)\to0$", lambda m=m: C(m)) for m in range(1, k))
    out.table(["$m$", r"$T^{(m)}(A\lambda)T^{(m)}(A^{-1}\lambda)$", r"quotient $\cong T^{(m+1)}T^{(m-1)}$", "identities",
               "isomorphism"], crow, r"$(C)_m$, the A$_2^{(2)}$ relations below the top")
    if not ok: return
    def top():
        m = k
        Z = fuse(T[m].shift(p), T[m].shift(-p))
        ses = G.certified_ses(T[m].shift(2 * q), Z, f"C{m}")
        Pc = fuse(T[k], T[k - 1]) if p % 2 else fuse(fuse(J, T[k].shift(2 * q)), T[k - 1])
        assert tuple(Pc.dims) == tuple(ses.Q.dims), "dimensions differ"
        iso, meth = G.certified_iso(Pc, ses.Q, "trunc")
        other = fuse(fuse(J, T[k].shift(2 * q)), T[k - 1]) if p % 2 else fuse(T[k], T[k - 1])
        h = G.hom_dim(other, ses.Q) if tuple(other.dims) == tuple(ses.Q.dims) else 0
        out.text((f"The quotient at the top has dimension vector {_d(ses.Q.dims)}. With the other choice, "
                 + (r"$J\,T^{(q-2)}(-\lambda)$" if p % 2 else r"$T^{(q-2)}(\lambda)$") + (", there is no map to it." if h == 0 else f", the space of maps to it has dimension at most {h}.")))
        return True
    _try(out, rf"truncation, $(C)_{{{k}}}$ with ${trunc}$ (" + ("$p$ odd" if p % 2 else r"$p\equiv0$ mod 4") + ")", top)
    out.text(f"Native run: {time.time() - t0:.1f} s.")

def rank(M):
    """Restrict scalars to Q. A modular rank deficiency alone would be insufficient."""
    d = M.F.D
    B = fmpq_mat(d * M.m, d * M.n)
    for i in range(M.m):
        for j in range(M.n):
            x = M.entry(i, j)
            if x.is_zero():
                continue
            for a, row in enumerate(x.mulmat()):
                for b, v in enumerate(row):
                    if v:
                        B[i * d + a, j * d + b] = fmpq(v.numerator, v.denominator)
    r, rem = divmod(B.rank(), d)
    assert rem == 0
    return r

def obstruction(p, q, T, out):
    m = (q - 3) // 2 + 1
    W = T[m].shift(2 * q)
    Z = fuse(T[m].shift(p), T[m].shift(-p))
    upper = G.hom_dim(W, Z)
    seq = G.certified_ses(W, Z)
    assert upper == 1 and seq.verify()
    Q = seq.Q
    P = fuse(T[m + 1], T[m - 1])
    R = fuse(T[m - 1], T[m + 1])
    assert Q.dims == P.dims == R.dims
    bad = []
    for i in range(q - 2):
        k = (i, i + 1)
        if not Q.dims[i + 1]:
            continue
        a, b, c = [rank(V.h[k]) for V in (Q, P, R)]
        if a != b and a != c:
            bad.append((k, a, b, c))
            break
    (i, _), a, b, c = bad[0] if bad else ((0, 1), 0, 0, 0)
    out.check(rf"$(C)_{{{m}}}$ is not a direct exact sequence: $T^{{({m})}}(-\lambda)$ embeds uniquely, and the arrow "
              rf"$(1,{i + 2})\to(1,{i + 1})$ has rank {a} on the quotient, but {b} on $T^{{({m + 1})}}T^{{({m - 1})}}$ and {c} on "
              rf"$T^{{({m - 1})}}T^{{({m + 1})}}$", bool(bad))
    out.check(rf"$T^{{({m})}}(-\lambda)$ is not a quotient either", G.hom_dim(Z, W) == 0)
    V = fuse(T[m].shift(-p), T[m].shift(p))
    assert V.dims == Z.dims
    edge = (m - 1, m - 2)
    v, w, a, b = [rank(o.h[edge]) for o in (V, W, P, R)]
    out.check(rf"the order $T^{{({m})}}(A^{{-1}}\lambda)T^{{({m})}}(A\lambda)$ fails too: the arrow $(1,{edge[1] + 1})\to(1,{edge[0] + 1})$ "
              rf"has rank {v}, and an exact sequence would need at least ${w}+{min(a, b)}$", v < w + min(a, b))

def loop(o, i):
    return o.h[i, i + 1].entry(0, 0) * o.h[i + 1, i].entry(0, 0)

def breaks(p, q, out):
    T, J = build(p, q)
    commute(T[1])
    recurrence(p, q)
    k = q - 2
    m0 = (q - 3) // 2
    out.check(rf"the chain is built up to $T^{{({k + 1})}}$ with {2 * k - 1} exact sequences, and the recursion gives $(C)_1,\dots,(C)_{{{k}}}$",
              len(T) == q)
    for m, t in T.items():
        s = [(a, b) for (a, b), M in t.h.items() if M.m * M.n and M.is_zero()]
        assert s == ([(q - 3 - m, q - 2 - m)] if m0 < m < k else []), (m, s)
    out.check((rf"$T^{{({m0 + 1})}}$ is" if m0 + 1 == k - 1 else rf"$T^{{({m0 + 1})}}" + (r",\dots" if k - 1 > m0 + 2 else "") + rf",T^{{({k - 1})}}$ are") + " reducible: one arrow vanishes",
              T[m0 + 1].h[q - 4 - m0, q - 3 - m0].is_zero())
    U = T[k + 1]
    assert tuple(U.dims) == (1,) * (q - 1)
    for name, B in [("", T[k]), ("J\\,", fuse(J, T[k]))]:
        assert U.dims == B.dims
        assert all((loop(o, i) != 0 for o in (U, B) for i in range(q - 2)))
        out.check(rf"$T^{{({k + 1})}}(\lambda)\ne {name}T^{{({k})}}(c\lambda)$ for every $c$: the ratios of the loops differ", loop(U, 0) * loop(B, 1) != loop(U, 1) * loop(B, 0))
    for m in range(1, m0 + 1):
        Z = fuse(T[m].shift(p), T[m].shift(-p))
        W = T[m].shift(2 * q)
        P = fuse(T[m + 1], T[m - 1])
        seq = G.certified_ses(W, Z)
        maps, _ = G.certified_iso(P, seq.Q, 'direct')
        out.check(rf"$(C)_{{{m}}}$ is an exact sequence", bool(maps))
    obstruction(p, q, T, out)

def _xx_discriminant(Z):
    """For the (2,2,1) product, vanishing is equivalent to reducibility over C.

    A singular square arrow gives a subobject or quotient at vertex 0.
    Otherwise the two loops on vertex 1 must preserve a common line, which
    lifts using its images at the outer vertices. A subobject supported at
    vertex 2 or a quotient there forces M = 0, also covered by this test.
    For two 2x2 matrices a common line exists iff their commutator is
    singular (put L in Jordan form).
    """
    if Z.dims[:3] != (2, 2, 1) or any(Z.dims[3:]):
        raise ValueError(f"unexpected X-X dimensions {Z.dims}")

    def det(A):
        return A.entry(0, 0) * A.entry(1, 1) - A.entry(0, 1) * A.entry(1, 0)

    h = Z.h
    L = h[1, 0] * h[0, 1]
    M = h[1, 2] * h[2, 1]
    return det(h[1, 0]) * det(h[0, 1]) * det(L * M - M * L)

def scan(p, q, out):
    R = Row(p, q); X = X3(R); n = R.n; F = R.F
    # Keep repeated factors when two predicted ratios coincide.
    shifts = [(2 * q + 3 * p) % n, (2 * q - 3 * p) % n, (2 * p) % n, (-2 * p) % n]
    red, samples = [], []
    for s in range(n):
        Z = fuse(X.shift(s), X)
        D = _xx_discriminant(Z)
        if D.is_zero():
            red.append(s)
        t = F.w(s)
        P = t
        for k in shifts:
            P = P * (t - F.w(k))
        samples.append((D, P))

    # Each arrow is affine in t. The two square determinants have degree
    # at most 2 each, the commutator determinant at most 8. Thus >12 distinct
    # points prove D(t) = c P(t). Require a nonzero scale to exclude D = 0.
    D1, P1 = samples[0]  # t = 1, a regular point in these models
    proportional = (n > 12 and not D1.is_zero() and not P1.is_zero()
                    and all(D * P1 == D1 * P for D, P in samples))
    out.check(r"$X(t\lambda)X(\lambda)$ is reducible exactly at $t\in\{-A^{\pm3},A^{\pm2}\}$ for $t,\lambda\ne0$",
              proportional and red == sorted(set(shifts)),
              f"exact zeros at shifts {red} mod {n}, predicted {sorted(set(shifts))}, "
              f"polynomial identity up to nonzero scale: {proportional}")

# ----------------------------------------------------------------------------------------------
# generic A
# ----------------------------------------------------------------------------------------------
def generic(M, out):
    import math, flint
    from .a22.gen import Ring, unit, X3 as GX3, fuse as gfuse, hom_space, nm, Zp, normalize_embedding, sub_and_quotient, \
        normalize_with, mmul, mzeros, miszero, RF, _pivots_rows
    from .a22.recon import reconstruct, primes
    from .a22.meataxe import is_irreducible as irr_
    t0 = time.time()

    def at_point(p, a, record):
        R = Ring("p", p, a); X = GX3(R); T = {0: unit(R), 1: X}
        res, piv = [], {}
        Z = gfuse(X.shift(-R.Apow(3)), X)
        H = hom_space(unit(R), Z); assert len(H) == 1
        res.append(("S", H[0]))
        for m in range(1, M):
            Z = gfuse(T[m].shift(R.A), X.shift(R.Apow(-m)))
            irr, sub = irr_(list(Z.dims), nm(Z), p)
            assert irr is False
            phi = {v: [[Zp(sub[v][c][i], p) for c in range(len(sub[v]))] for i in range(Z.dims[v])] for v in range(len(Z.dims))}
            phin, I, J = normalize_embedding(phi, R)
            piv[f"F{m}"] = I
            res.append((f"F{m}", phin))
            S, Q = sub_and_quotient(Z, phin, I, J, R)
            T[m + 1] = Q.trim()
        for m in range(1, M):
            Z = gfuse(T[m].shift(R.A), T[m].shift(R.Apow(-1)))
            H = hom_space(T[m].shift(-R.one), Z); assert len(H) == 1
            phi = H[0]
            I = {v: (_pivots_rows(phi[v], p) if phi[v] and phi[v][0] else []) for v in phi}
            piv[f"C{m}"] = I
            res.append((f"C{m}", phi))
            phin, J = normalize_with(phi, I, R)
            S, Q = sub_and_quotient(Z, phin, I, J, R)
            P = gfuse(T[m + 1], T[m - 1]) if m > 1 else T[2]
            Q, P = Q.trim(), P.trim()
            H = hom_space(P, Q); assert len(H) == 1
            res.append((f"P{m}", H[0]))
        if record is not None:
            record.update(piv=piv, shapes=[(k, {v: (len(x), len(x[0]) if x else 0) for v, x in mp.items()}) for k, mp in res])
        flat = []
        for k, mp in res:
            for v in sorted(mp):
                for r in mp[v]: flat += [x.v for x in r]
        return flat

    rec = {}
    at_point(primes(1)[0], 12345, rec)
    pivs = rec["piv"]
    def values(p, a):
        r = {}
        v = at_point(p, a, r)
        assert r["piv"] == pivs, "pivot pattern changed"
        return v
    rf, N = reconstruct(values)
    out.text(f"Search: {len(rf)} matrix entries reconstructed as rational functions of $A$ from {N} points per prime, "
             f"degree up to {max(max(x.deg()) for x in rf)} ({time.time() - t0:.1f} s).")
    mor, pos = {}, 0
    for k, shp in rec["shapes"]:
        mp = {}
        for v in sorted(shp):
            m_, n_ = shp[v]
            mp[v] = [[rf[pos + i * n_ + j] for j in range(n_)] for i in range(m_)]
            pos += m_ * n_
        mor[k] = mp
    assert pos == len(rf)

    R = Ring("sym"); X = GX3(R); T = {0: unit(R), 1: X}
    Apt = flint.fmpq(7, 3)
    def ev(Mx): return flint.fmpq_mat(len(Mx), len(Mx[0]) if Mx else 0, [x.ev(Apt) for r in Mx for x in r])
    def is_morphism(phi, S, Z):
        L = max(S.nv(), Z.nv()); S = S.pad(L); Z = Z.pad(L)
        for (t, s), Zm in Z.h.items():
            if not (Z.dims[t] and S.dims[s]): continue
            lhs = mmul(Zm, phi.get(s, mzeros(R, Z.dims[s], S.dims[s])), R)
            rhs = mmul(phi.get(t, mzeros(R, Z.dims[t], S.dims[t])), S.h[(t, s)], R) if S.dims[t] else mzeros(R, Z.dims[t], S.dims[s])
            if not miszero([[x - y for x, y in zip(r1, r2)] for r1, r2 in zip(lhs, rhs)]): return False
        return True
    def injective(phi): return all(ev(Mx).rank() == len(Mx[0]) for Mx in phi.values() if Mx and Mx[0])
    def invertible(psi): return all(len(Mx) == len(Mx[0]) and ev(Mx).det() != 0 for Mx in psi.values() if Mx and Mx[0])

    Z = gfuse(X.shift(-R.Apow(3)), X)
    out.check(r"$(S)$: $\mathbf 1\to X(-A^3\lambda)X(\lambda)$ is an injective morphism, over $\mathbb Q(A)$",
              is_morphism(mor["S"], unit(R), Z) and injective(mor["S"]))
    rows = []
    for m in range(1, M):
        Z = gfuse(T[m].shift(R.A), X.shift(R.Apow(-m)))
        phin = mor[f"F{m}"]; I = pivs[f"F{m}"]
        J = {v: [i for i in range(Z.dims[v]) if i not in I[v]] for v in range(Z.nv())}
        idrows = all(all(phin[v][I[v][i]][j] == (1 if i == j else 0) for i in range(len(I[v])) for j in range(len(I[v]))) for v in phin)
        S, Q = sub_and_quotient(Z, phin, I, J, R)
        out.check(rf"fusion procedure $m={m}$: $T^{{({m})}}(A\lambda)X(A^{{-{m}}}\lambda)$ has an invariant sub with dimension vector {_d(S.dims)}",
                  idrows and is_morphism(phin, S, Z))
        T[m + 1] = Q.trim()
        rows.append([str(m + 1), _d(T[m + 1].dims)])
    for m in range(1, M):
        Z = gfuse(T[m].shift(R.A), T[m].shift(R.Apow(-1)))
        Sm = T[m].shift(-R.one)
        phi = mor[f"C{m}"]
        ok1 = is_morphism(phi, Sm, Z) and injective(phi)
        phin, J = normalize_with(phi, pivs[f"C{m}"], R)
        S, Q = sub_and_quotient(Z, phin, pivs[f"C{m}"], J, R)
        P = gfuse(T[m + 1], T[m - 1]) if m > 1 else T[2]
        Q, P = Q.trim(), P.trim()
        psi = mor[f"P{m}"]
        ok2 = P.dims == Q.dims and is_morphism(psi, P, Q) and invertible(psi)
        out.check(rf"$(C)_{m}$: $T^{{({m})}}(-\lambda)\hookrightarrow T^{{({m})}}(A\lambda)T^{{({m})}}(A^{{-1}}\lambda)$ with quotient "
                  rf"$\cong T^{{({m + 1})}}(\lambda)T^{{({m - 1})}}(\lambda)$, dimension vector {_d(P.dims)}, over $\mathbb Q(A)$", ok1 and ok2)
    out.table(["$m$", r"$\dim T^{(m)}$ over $(1,1),(1,2),\dots$"], rows)

    def cyc_index(f):
        d = f.degree()
        for n in range(1, 400):
            c = flint.fmpz_poly.cyclotomic(n)
            if c.degree() == d and (c == f or c == -f): return n
        return None
    polys = []
    def add_rf(x):
        if isinstance(x, RF): polys.append(x.d)
    for kk in list(R.KL._6j.values()) + list(R.KL._qi.values()): add_rf(kk)
    for mp in mor.values():
        for Mx in mp.values():
            for r in Mx:
                for x in r: add_rf(x)
    for m, Tm in T.items():
        for Mx in Tm.h.values():
            for r in Mx:
                for x in r: add_rf(x)
    def rf_det(Mx):
        n = len(Mx); A_ = [list(r) for r in Mx]; d = R.one
        for c in range(n):
            pv = next((r for r in range(c, n) if not A_[r][c].is_zero()), None)
            if pv is None: return R.zero
            if pv != c: A_[c], A_[pv] = A_[pv], A_[c]; d = -d
            d = d * A_[c][c]
            inv = R.one / A_[c][c]
            for r in range(c + 1, n):
                if not A_[r][c].is_zero():
                    f = A_[r][c] * inv
                    A_[r] = [x - f * y for x, y in zip(A_[r], A_[c])]
        return d
    for m in range(1, M):
        for v, Mx in mor[f"P{m}"].items():
            if Mx and Mx[0]:
                dt = rf_det(Mx); polys.append(dt.n); polys.append(dt.d)
        for v, Mx in mor[f"C{m}"].items():
            I = pivs[f"C{m}"][v]
            if I:
                dt = rf_det([Mx[i] for i in I]); polys.append(dt.n)
    exc, other = set(), set()
    for P in polys:
        if P.degree() <= 0: continue
        den = 1
        for c in P.coeffs(): den = den * int(c.q) // math.gcd(den, int(c.q))
        Pz = flint.fmpz_poly([int(c * den) for c in P.coeffs()])
        for f, e in Pz.factor()[1]:
            if f.degree() == 1 and f == flint.fmpz_poly([0, 1]): continue
            n = cyc_index(f)
            if n: exc.add(n)
            else: other.add(str(f))
    out.check(r"every denominator and determinant is a power of $A$ times cyclotomic polynomials $\Phi_n$, "
              rf"$n\in\{{{','.join(map(str, sorted(exc)))}\}}$: the proof holds at every $A$ that is not a root of these",
              not other, f"{len(other)} non-cyclotomic factors" if other else "")
    out.text(f"Native run: {time.time() - t0:.1f} s.")

# ----------------------------------------------------------------------------------------------
# the closed relation of degree q-1 on X alone
# ----------------------------------------------------------------------------------------------
def closed_relation(p, q):
    """Write x_k = X(w^k lambda), w = e^{i pi/2q}, k mod 4q (A = w^p, -1 = w^{2q}).  The chain gives
    T^(m+1)(k) = (T^(m)(k+p) T^(m)(k-p) - T^(m)(k+2q)) / T^(m-1)(k); every division is exact, so T^(m) is a polynomial of
    degree m in the x_k.  The truncation T^(q-1) = T^(q-2)(lambda) (p odd) or J T^(q-2)(-lambda) (p = 0 mod 4) is then one
    polynomial relation of degree q-1.  Returns (relation, exact) with the relation as {exponent tuple: coefficient},
    variables x_0..x_{4q-1}, J."""
    import flint
    n = 4 * q
    R = flint.fmpz_mpoly_ctx.get([f"x{k}" for k in range(n)] + ["J"], "lex")
    g = R.gens(); x, J = g[:n], g[n]
    T = {0: [R.from_dict({}) + 1] * n, 1: list(x)}
    exact = True
    for m in range(1, q - 1):
        T[m + 1] = []
        for k in range(n):
            num = T[m][(k + p) % n] * T[m][(k - p) % n] - T[m][(k + 2 * q) % n]
            qt, r = divmod(num, T[m - 1][k])
            exact &= r == 0
            T[m + 1].append(qt)
    top = T[q - 2][0] if p % 2 else J * T[q - 2][2 * q % n]
    rel = T[q - 1][0] - top
    return {tuple(int(e) for e in ex): int(c) for ex, c in rel.to_dict().items()}, exact

def _mono_tex(ex, q):
    n = 4 * q
    ks = sorted((k if k <= 2 * q else k - n) for k in range(n) for _ in range(ex[k]))
    s = "".join(f"X_{{{k}}}" for k in ks)
    if ex[n]: s = "J" + s
    return s or "1"

def relation_latex(rel, q, per_line=6):
    """'sum of positive terms = sum of negative terms', broken into lines"""
    n = 4 * q
    key = lambda e: (-sum(e[:n]), sorted((k if k <= 2 * q else k - n) for k in range(n) for _ in range(e[k])), e[n])
    def side(terms):
        out = []
        for ex in sorted(terms, key=key):
            c = abs(rel[ex]); out.append((str(c) if c != 1 else "") + _mono_tex(ex, q))
        lines = [" + ".join(out[i:i + per_line]) for i in range(0, len(out), per_line)]
        return lines
    L = side([e for e, c in rel.items() if c > 0]); Rr = side([e for e, c in rel.items() if c < 0])
    body = [r"&" + L[0]] + [r"&\quad+" + l for l in L[1:]] + [r"&=" + Rr[0]] + [r"&\quad+" + l for l in Rr[1:]]
    return r"\begin{aligned}" + r"\\ ".join(body) + r"\end{aligned}"

def closed_block(p, q, out):
    rel, exact = closed_relation(p, q)
    deg = max(sum(e[:4 * q]) for e in rel)
    out.math(relation_latex(rel, q),
             rf"<b>The closed relation</b> of degree {q - 1} on $X$ alone ({len(rel)} terms), with $X_k=X(e^{{i\pi k/{2 * q}}}\lambda)$, "
             rf"so $X_0=X(\lambda)$ and $X_{{{2 * q}}}=X(-\lambda)$" + ("" if p % 2 else r", and $J=\mathcal D_{(1,q-1)}$") +
             r". Two exact sequences give a division-free recurrence. Formal polynomial division provides a coefficient check.",
             scroll=len(rel) > 40)
    out.check(rf"eliminating $T^{{(2)}},\dots,T^{{({q - 2})}}$: every division is exact, and the truncation becomes a closed "
              rf"relation of degree ${q - 1}$ in $X$ alone ({len(rel)} terms)", exact and deg == q - 1)
    out.text(r"<b>The chain</b> in this model, relation by relation:")

def paper_cubic():
    """Ising_rel_cubic: D(z^-6)D(1)D(z^6) + D(-1) + 1 = D(z^-6)D(z^-5) + D(z^5)D(z^6) + D(z^-3)D(z^3), z = e^{i pi/8}; M(3,4), 4q = 16"""
    n = 16
    def m(*ks, J=0):
        e = [0] * (n + 1)
        for k in ks: e[k % n] += 1
        e[n] = J; return tuple(e)
    P = {m(-6, 0, 6): 1, m(8): 1, m(): 1, m(-6, -5): -1, m(5, 6): -1, m(-3, 3): -1}
    return P

def paper_quartic():
    """eq:TIMq2 with d_j = x_{2j}: M(4,5), 4q = 20"""
    n = 20
    def m(*js, J=0):
        e = [0] * (n + 1)
        for j in js: e[(2 * j) % n] += 1
        e[n] = J; return tuple(e)
    lhs = [m(-4, -2, 2, 4), m(-4), m(4), m(-1, 1), m(-2, -1, J=1), m(1, 2, J=1)]
    rhs = [m(J=1), m(-1, 1, 5, J=1), m(-2, -1, 4), m(-4, 1, 2), m(-4, 4, 5)]
    P = {}
    for e in lhs: P[e] = P.get(e, 0) + 1
    for e in rhs: P[e] = P.get(e, 0) - 1
    return P
