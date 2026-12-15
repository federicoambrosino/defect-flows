"""
morphisms.py -- morphisms of quiver representations: search modulo primes, exact reconstruction,
and rigorous certification of exact identities.

Search:   Hom spaces are computed modulo primes p = 1 mod 32 at the 16 roots of x^16 + 1
          (linear systems over F_p, python-flint), normalised consistently, interpolated,
          Chinese-remaindered and rationally reconstructed into exact matrices over Q(w).
Certify:  every exact identity a statement rests on is proved by verify_identity: clear
          denominators, bound the integer coefficients by B, and check vanishing modulo
          independent primes at all 16 roots until the product of the primes exceeds 2B.
Bounds:   a modular Hom dimension is a rigorous *upper* bound on the exact one (rank can only
          drop under reduction); an exact certified morphism is a lower bound.
"""
import math, random, time
import numpy as np
import flint
from .arith import (QW, QMat, NW, MODULUS_BITS, primes_1mod32, roots_x16p1, interpolate_coeffs,
                    reconstruct_qmat, nm_kron, nm_eye, nm_zeros, nm_to_np, np_to_nm)
from .quiver import Rep, ARROWS

if MODULUS_BITS >= 62:
    SEARCH_PRIMES = primes_1mod32(62, 6)          # used to search / reconstruct
    VERIFY_PRIMES = primes_1mod32(62, 40, 1000)   # independent primes used for certification
else:                                             # WebAssembly: moduli must fit in 32 bits
    SEARCH_PRIMES = primes_1mod32(31, 12)
    VERIFY_PRIMES = primes_1mod32(31, 80, 1000)
SMALL_PRIMES = primes_1mod32(21, 12)              # p < 2^21: float64 BLAS products are exact

_ROOTS = {}
def roots(p):
    if p not in _ROOTS: _ROOTS[p] = roots_x16p1(p)
    return _ROOTS[p]

STATS = {"identities": 0, "prime_checks": 0}

# ----------------------------------------------------------------------------
# rigorous verification of exact identities  sum_i sign_i * prod_j M_ij = 0
# ----------------------------------------------------------------------------
def identity_bound(terms):
    """(L, B): common denominator L and a bound B on the integer coefficients of L * sum_i sign_i prod_j M_ij."""
    dens, bounds = [], []
    for sgn, fac in terms:
        D, Bd = 1, 1
        for j, M in enumerate(fac):
            D *= M.den
            Bd *= max(M.max_num(), 1)
            if j > 0: Bd *= fac[j - 1].n * NW
        dens.append(D); bounds.append(Bd)
    L = 1
    for D in dens: L = L * D // math.gcd(L, D)
    B = sum((L // D) * Bd for D, Bd in zip(dens, bounds))
    return L, B, dens

def verify_identity(terms, label=""):
    """terms: list of (sign, [QMat, QMat, ...]) whose signed sum of products must vanish.
    Proof: clear denominators; every coefficient of the resulting element of Z[w]^{m x n} is
    bounded by B; we check vanishing modulo independent primes p = 1 mod 32 at all 16 roots of
    x^16+1 (equivalently in F_p[w]/(w^16+1)) until the product of primes exceeds 2B."""
    L, B, dens = identity_bound(terms)
    need = 2 * B + 1
    prod = 1
    used = 0
    for p in VERIFY_PRIMES:
        for r in roots(p):
            acc = None
            for (sgn, fac), D in zip(terms, dens):
                X = fac[0].mod(p, r)
                for M in fac[1:]: X = X * M.mod(p, r)
                X = X * ((sgn * L) % p)
                acc = X if acc is None else acc + X
            if not all(int(x) == 0 for x in acc.entries()):
                raise AssertionError(f"identity FAILED mod {p}: {label}")
        prod *= p; used += 1
        if prod > need: break
    else:
        raise AssertionError(f"not enough verification primes for {label}")
    STATS["identities"] += 1; STATS["prime_checks"] += used
    return used

# ----------------------------------------------------------------------------
# Hom spaces modulo p (dense linear system; for small representations)
# ----------------------------------------------------------------------------
def hom_system(Sm, Zm, dS, dZ, p):
    """linear system for phi: S -> Z;  unknowns vec_row(phi_0), vec_row(phi_1), vec_row(phi_2)."""
    offs, o = [], 0
    for v in range(3):
        offs.append(o); o += dZ[v] * dS[v]
    nunk = o
    rows = []
    for (t, s) in ARROWS:
        nr = dZ[t] * dS[s]
        if nr == 0: continue
        blk = np.zeros((nr, nunk), dtype=object)
        if dZ[s] * dS[s]:
            # Z_ts phi_s : (Z_ts kron I_{dS_s})
            K = nm_kron(Zm[(t, s)], nm_eye(dS[s], p), p) if dZ[t] * dZ[s] else None
            if K is not None and K.nrows() * K.ncols():
                blk[:, offs[s]:offs[s] + dZ[s] * dS[s]] += np.array([int(x) for x in K.entries()], dtype=object).reshape(K.nrows(), K.ncols())
        if dZ[t] * dS[t]:
            # - phi_t S_ts : -(I_{dZ_t} kron S_ts^T)
            if dS[t] * dS[s]:
                K = nm_kron(nm_eye(dZ[t], p), Sm[(t, s)].transpose(), p)
                blk[:, offs[t]:offs[t] + dZ[t] * dS[t]] -= np.array([int(x) for x in K.entries()], dtype=object).reshape(K.nrows(), K.ncols())
        rows.append(blk)
    if not rows:
        Mx = flint.nmod_mat(1, nunk, p)
    else:
        A = np.vstack(rows)
        Mx = flint.nmod_mat(A.shape[0], A.shape[1], [int(x) % p for x in A.ravel()], p)
    return Mx, offs, nunk

def hom_basis(Sm, Zm, dS, dZ, p):
    Mx, offs, nunk = hom_system(Sm, Zm, dS, dZ, p)
    if nunk == 0: return [], offs
    Nb, nullity = Mx.nullspace()
    basis = []
    for c in range(nullity):
        vec = [int(Nb[i, c]) for i in range(nunk)]
        basis.append(vec)
    return basis, offs

def vec_to_maps(vec, offs, dS, dZ, p):
    out = {}
    for v in range(3):
        a, b = dZ[v], dS[v]
        out[v] = flint.nmod_mat(a, b, [vec[offs[v] + i] % p for i in range(a * b)], p)
    return out

def hom_dim(S, Z, p=None, j=0):
    """dim Hom(S, Z) modulo p at the root r_j: a rigorous upper bound on the exact dimension."""
    p = p or SEARCH_PRIMES[0]
    r = roots(p)[j]
    basis, _ = hom_basis(S.mod(p, r), Z.mod(p, r), S.dims, Z.dims, p)
    return len(basis)

# ----------------------------------------------------------------------------
# sub-object, quotient and exact certificate
# ----------------------------------------------------------------------------
def _choose_pivots(phi_v, p):
    """rows of phi_v (n x k, full column rank) forming an invertible k x k minor (first in rref of phi^T)."""
    k = phi_v.ncols()
    if k == 0: return []
    R, rank = phi_v.transpose().rref()
    assert rank == k, "embedding not injective"
    piv = []
    for i in range(k):
        for j in range(R.ncols()):
            if int(R[i, j]) != 0:
                piv.append(j); break
    return piv

class SES:
    """exact short exact sequence 0 -> S --phi--> Z --q--> Q -> 0 of quiver representations.
    Q is written in the basis of the 'complement coordinates': the images q(e_j) of the basis
    vectors e_j of Z that are not pivots of phi."""
    def __init__(self, S, Z, phi, q, Q, Linv, piv):
        self.S, self.Z, self.phi, self.q, self.Q, self.Linv, self.piv = S, Z, phi, q, Q, Linv, piv
        self.nprimes = None
        self.identities = 0
    def complement(self, v):
        return [j for j in range(self.Z.dims[v]) if j not in self.piv[v]]
    def verify(self, label=""):
        S, Z, Q = self.S, self.Z, self.Q
        if any(s + q != z for s, z, q in zip(S.dims, Z.dims, Q.dims)):
            raise AssertionError(f"{label}: dimensions do not add in the exact sequence")
        n = 0
        for (t, s) in ARROWS:
            if Z.dims[t] * S.dims[s]:
                verify_identity([(1, [Z.h[(t, s)], self.phi[s]]), (-1, [self.phi[t], S.h[(t, s)]])], f"{label} phi arrow {t}{s}"); n += 1
            if Q.dims[t] * Z.dims[s]:
                verify_identity([(1, [Q.h[(t, s)], self.q[s]]), (-1, [self.q[t], Z.h[(t, s)]])], f"{label} q arrow {t}{s}"); n += 1
        for v in range(3):
            if Q.dims[v] * S.dims[v]:
                verify_identity([(1, [self.q[v], self.phi[v]])], f"{label} q phi = 0 at {v}"); n += 1
            if S.dims[v]:
                # phi_v restricted to pivot rows is invertible: Linv * phi_piv = 1
                sel = QMat.from_entries([[1 if j == self.piv[v][i] else 0 for j in range(Z.dims[v])] for i in range(S.dims[v])])
                verify_identity([(1, [self.Linv[v], sel, self.phi[v]]), (-1, [QMat.identity(S.dims[v])])], f"{label} phi injective at {v}"); n += 1
            if Q.dims[v]:
                comp = self.complement(v)
                P = QMat.from_entries([[1 if j == comp[i] else 0 for i in range(len(comp))] for j in range(Z.dims[v])]) if Z.dims[v] else None
                verify_identity([(1, [self.q[v], P]), (-1, [QMat.identity(Q.dims[v])])], f"{label} q surjective at {v}"); n += 1
        self.identities = n
        return True

def find_ses(S, Z, name="", primes=None, max_primes=None, normalize_value=1):
    """Find the (unique up to scale) embedding S -> Z, build the quotient, reconstruct all
    maps exactly and return a certified exact SES.  Requires dim Hom(S, Z) = 1 at every embedding."""
    primes = primes or SEARCH_PRIMES
    max_primes = max_primes or len(primes)
    dS, dZ = S.dims, Z.dims
    norm_pos = None
    piv = None
    data = []   # per prime: dict of lists over embeddings
    for ip, p in enumerate(primes[:max_primes]):
        per = {"phi": {v: [] for v in range(3)}, "q": {v: [] for v in range(3)},
               "Linv": {v: [] for v in range(3)}, "Q": {a: [] for a in ARROWS}}
        for r in roots(p):
            Sm, Zm = S.mod(p, r), Z.mod(p, r)
            basis, offs = hom_basis(Sm, Zm, dS, dZ, p)
            if len(basis) != 1:
                raise AssertionError(f"{name}: dim Hom = {len(basis)} (expected 1)")
            vec = basis[0]
            if norm_pos is None:
                norm_pos = next(i for i, x in enumerate(vec) if x % p)
            c = vec[norm_pos] % p
            assert c != 0, "normalisation coordinate vanishes at this embedding"
            ci = pow(c, -1, p) * normalize_value % p
            vec = [x * ci % p for x in vec]
            phi = vec_to_maps(vec, offs, dS, dZ, p)
            if piv is None:
                piv = {v: _choose_pivots(phi[v], p) for v in range(3)}
            q, Linv = {}, {}
            for v in range(3):
                n, k = dZ[v], dS[v]
                comp = [j for j in range(n) if j not in piv[v]]
                if k:
                    Ppiv = flint.nmod_mat(k, k, [int(phi[v][piv[v][i], j]) for i in range(k) for j in range(k)], p)
                    Li = Ppiv.inv()
                    Pcomp = flint.nmod_mat(len(comp), k, [int(phi[v][comp[i], j]) for i in range(len(comp)) for j in range(k)], p) if comp else None
                else:
                    Li = flint.nmod_mat(0, 0, p)
                Linv[v] = Li
                # q_v = E_comp - phi_comp Li E_piv
                qv = flint.nmod_mat(len(comp), n, p)
                for i, j in enumerate(comp): qv[i, j] = 1
                if k and comp:
                    X = Pcomp * Li
                    for i in range(len(comp)):
                        for a in range(k):
                            qv[i, piv[v][a]] = (int(qv[i, piv[v][a]]) - int(X[i, a])) % p
                q[v] = qv
            Qa = {}
            for (t, s) in ARROWS:
                ns_comp = [j for j in range(dZ[s]) if j not in piv[s]]
                Ps = flint.nmod_mat(dZ[s], len(ns_comp), p)
                for i, j in enumerate(ns_comp): Ps[j, i] = 1
                Qa[(t, s)] = q[t] * Zm[(t, s)] * Ps
            for v in range(3):
                per["phi"][v].append(phi[v]); per["q"][v].append(q[v]); per["Linv"][v].append(Linv[v])
            for a in ARROWS: per["Q"][a].append(Qa[a])
        data.append((p, per))
        # try reconstruction with the primes so far
        ok = True
        exact = {"phi": {}, "q": {}, "Linv": {}, "Q": {}}
        for key in ["phi", "q", "Linv"]:
            for v in range(3):
                coeffs = [(pp, interpolate_coeffs(pr[key][v], pp, roots(pp))) for (pp, pr) in data]
                if coeffs[0][1][0].nrows() * coeffs[0][1][0].ncols() == 0:
                    exact[key][v] = QMat.zeros(coeffs[0][1][0].nrows(), coeffs[0][1][0].ncols()); continue
                M = reconstruct_qmat(coeffs)
                if M is None: ok = False; break
                exact[key][v] = M
            if not ok: break
        if ok:
            for a in ARROWS:
                coeffs = [(pp, interpolate_coeffs(pr["Q"][a], pp, roots(pp))) for (pp, pr) in data]
                if coeffs[0][1][0].nrows() * coeffs[0][1][0].ncols() == 0:
                    exact["Q"][a] = QMat.zeros(coeffs[0][1][0].nrows(), coeffs[0][1][0].ncols()); continue
                M = reconstruct_qmat(coeffs)
                if M is None: ok = False; break
                exact["Q"][a] = M
        if ok:
            labels = {v: [f"[{Z.labels[v][j]}]" for j in range(dZ[v]) if j not in piv[v]] for v in range(3)}
            Qrep = Rep(tuple(dZ[v] - dS[v] for v in range(3)), exact["Q"], name, labels)
            ses = SES(S, Z, exact["phi"], exact["q"], Qrep, exact["Linv"], piv)
            try:
                ses.verify(name)
                ses.nprimes = ip + 1
                return ses
            except AssertionError:
                pass
    raise AssertionError(f"{name}: reconstruction did not stabilise")

class Onto:
    """exact short exact sequence 0 -> K --iota--> Z --pi--> Q -> 0 with the *quotient* Q given,
    obtained from the dual sequence 0 -> Q* -> Z* -> K* -> 0 (find_ses on the duals)."""
    def __init__(self, dual_ses):
        self.dual = dual_ses
        Kd = dual_ses.Q.dual()                          # kernel K = (Z*/Q*)*
        self.K = Rep(Kd.dims, Kd.h, "K", {v: [f"k_{{{i + 1}}}" for i in range(Kd.dims[v])] for v in range(3)})
        self.Z, self.Q = dual_ses.Z.dual(), dual_ses.S.dual()
        self.pi = {v: dual_ses.phi[v].T() for v in range(3)}     # Z -> Q
        self.iota = {v: dual_ses.q[v].T() for v in range(3)}     # K -> Z
        self.nprimes, self.identities = dual_ses.nprimes, dual_ses.identities

def find_onto(Z, Q, name=""):
    """certified exact sequence 0 -> K -> Z -> Q -> 0 for a surjection Z -> Q (dim Hom(Z,Q) = 1).
    Duality transposes every certified identity, so exactness of the dual sequence is exactness here."""
    return Onto(find_ses(Q.dual(), Z.dual(), name + " (dual)"))

def find_iso(A, B, name="", primes=None, max_primes=None):
    """exact isomorphism A -> B (dim Hom = 1 required); returns dict of exact maps, certified."""
    primes = primes or SEARCH_PRIMES
    max_primes = max_primes or len(primes)
    assert A.dims == B.dims
    norm_pos = None
    data = []
    for ip, p in enumerate(primes[:max_primes]):
        per = {v: [] for v in range(3)}
        for r in roots(p):
            basis, offs = hom_basis(A.mod(p, r), B.mod(p, r), A.dims, B.dims, p)
            if len(basis) != 1: raise AssertionError(f"{name}: dim Hom = {len(basis)}")
            vec = basis[0]
            if norm_pos is None: norm_pos = next(i for i, x in enumerate(vec) if x % p)
            ci = pow(vec[norm_pos] % p, -1, p)
            vec = [x * ci % p for x in vec]
            m = vec_to_maps(vec, offs, A.dims, B.dims, p)
            for v in range(3): per[v].append(m[v])
        data.append((p, per))
        exact, ok = {}, True
        for v in range(3):
            if A.dims[v] == 0: exact[v] = QMat.zeros(0, 0); continue
            M = reconstruct_qmat([(pp, interpolate_coeffs(pr[v], pp, roots(pp))) for (pp, pr) in data])
            if M is None: ok = False; break
            exact[v] = M
        if ok:
            try:
                verify_iso(A, B, exact, name)
                return exact
            except AssertionError:
                pass
    raise AssertionError(f"{name}: iso reconstruction did not stabilise")

def verify_iso(A, B, phi, label=""):
    if A.dims != B.dims:
        raise AssertionError(f"{label}: isomorphism dimensions differ: {A.dims} vs {B.dims}")
    if phi is None:
        raise AssertionError(f"{label}: missing isomorphism")
    for v, dim in enumerate(A.dims):
        if v not in phi or (phi[v].m, phi[v].n) != (dim, dim):
            raise AssertionError(f"{label}: missing or incorrectly sized map at vertex {v}")
    for (t, s) in ARROWS:
        if B.dims[t] * A.dims[s]:
            verify_identity([(1, [B.h[(t, s)], phi[s]]), (-1, [phi[t], A.h[(t, s)]])], f"{label} iso arrow {t}{s}")
    # invertibility: determinant nonzero at some embedding (a nonzero reduction proves det != 0)
    p = VERIFY_PRIMES[0]; r = roots(p)[0]
    for v in range(3):
        if A.dims[v]:
            M = phi[v].mod(p, r)
            if M.rank() != A.dims[v]:
                raise AssertionError(f"{label}: map at vertex {v} not invertible mod p")
    return True

def find_isomorphism(A, B, name=""):
    """exact certified isomorphism A -> B: dense Hom system for small representations,
    cyclic-vector method above 30 dimensions.  Returns (maps, method)."""
    if sum(A.dims) <= 30:
        return find_iso(A, B, name), "dense"
    iso, _ = find_iso_cyclic(A, B, name)
    return iso, "cyclic"

# ----------------------------------------------------------------------------
# isomorphisms between large representations: cyclic-vector method (numpy, small primes)
# ----------------------------------------------------------------------------
def _mm(A, B, p):
    """exact (A @ B) mod p for float64 arrays with entries in [0,p), inner dim <= 2048 per chunk."""
    k = A.shape[-1]
    if k <= 2048:
        return np.fmod(A @ B, p)
    out = None
    for a in range(0, k, 2048):
        part = np.fmod(A[..., a:a + 2048] @ B[a:a + 2048], p)
        out = part if out is None else np.fmod(out + part, p)
    return out

class _Echelon:
    """incremental reduced row-echelon basis of a subspace of F_p^n (rows), for membership tests."""
    def __init__(self, n, p):
        self.n, self.p = n, p
        self.E = np.zeros((0, n), dtype=np.int64)
        self.piv = []
    def reduce(self, x):
        p = self.p
        x = np.mod(x.astype(np.int64), p)
        if self.piv:
            c = x[self.piv]
            x = np.mod(x - (c[:, None] * self.E).sum(axis=0) % p, p) if len(self.piv) < 64 else \
                np.mod(x - np.fmod(c.astype(float) @ self.E.astype(float), p).astype(np.int64), p)
        return x
    def add(self, x):
        """x already reduced and nonzero"""
        p = self.p
        j = int(np.flatnonzero(x)[0])
        x = x * pow(int(x[j]), -1, p) % p
        if len(self.piv):
            col = self.E[:, j].copy()
            self.E = np.mod(self.E - np.mod(col[:, None] * x[None, :], p), p)
        self.E = np.vstack([self.E, x[None, :]])
        self.piv.append(j)

def _cyclic_iso_mod(Cm, Bm, dims, p, rng):
    """one embedding: find the space of morphisms C -> B (as numpy float arrays mod p) using a
    spanning set of words applied to generators.  Returns list of maps {v: array}, basis of Hom."""
    n = dims
    Cf = {k: nm_to_np(v).astype(float) for k, v in Cm.items()}
    Bf = {k: nm_to_np(v).astype(float) for k, v in Bm.items()}
    ech = {v: _Echelon(n[v], p) for v in range(3)}
    words = {v: [] for v in range(3)}     # list of (parent_vertex, parent_index, arrow) or ('gen', g)
    vecs = {v: [] for v in range(3)}
    gens = []
    queue = []
    order = []
    def add_word(v, x, origin):
        xr = ech[v].reduce(x)
        if not xr.any(): return False
        ech[v].add(xr)
        words[v].append(origin); vecs[v].append(np.mod(x.astype(np.int64), p))
        queue.append((v, len(words[v]) - 1))
        order.append((v, len(words[v]) - 1))
        return True
    while sum(len(words[v]) for v in range(3)) < sum(n):
        # new generator at the vertex with the largest deficit
        v0 = max(range(3), key=lambda v: n[v] - len(words[v]))
        while True:
            c = rng.integers(0, p, n[v0])
            if ech[v0].reduce(c).any(): break
        gens.append((v0, c))
        add_word(v0, c, ("gen", len(gens) - 1))
        while queue:
            s, i = queue.pop(0)
            x = vecs[s][i].astype(float)
            for (t, s2) in ARROWS:
                if s2 != s or n[t] == 0: continue
                y = np.fmod(Cf[(t, s)] @ x, p)
                add_word(t, y, (s, i, (t, s)))
    # unknowns: images of generators
    goff, m = [], 0
    for (v0, c) in gens:
        goff.append(m); m += n[v0]
    # Y[v]: array (n_words_v, n[v], m) images in B of each word as linear function of unknowns
    Y = {v: np.zeros((len(words[v]), n[v], m)) for v in range(3)}
    for (v, i) in order:
            origin = words[v][i]
            if origin[0] == "gen":
                g = origin[1]
                Y[v][i][:, goff[g]:goff[g] + n[v]] = np.eye(n[v])
            else:
                s, j, a = origin
                Y[v][i] = _mm(Bf[a], Y[s][j], p)
    W = {v: np.array(vecs[v], dtype=float).T if n[v] else np.zeros((0, 0)) for v in range(3)}  # columns = words
    Winv = {}
    for v in range(3):
        if n[v]:
            Winv[v] = nm_to_np(np_to_nm(W[v].astype(np.int64), p).inv()).astype(float)
    # constraints: for each arrow (t,s): B_ts Y_s[i] - sum_j Cmat[j,i] Y_t[j] = 0, Cmat = W_t^{-1} C_ts W_s
    K = m + 24
    sketch = np.zeros((K, m))
    for (t, s) in ARROWS:
        if n[t] == 0 or n[s] == 0: continue
        Cmat = _mm(_mm(Winv[t], Cf[(t, s)], p), W[s], p)          # (n_t, n_s)
        Ys_img = np.stack([_mm(Bf[(t, s)], Y[s][i], p) for i in range(n[s])])   # (n_s, n_t_dim, m)
        Yt_flat = Y[t].reshape(n[t], -1)                           # (n_t, dim_t*m)
        comb = _mm(Cmat.T, Yt_flat, p).reshape(n[s], n[t], m)      # (n_s, dim_t, m)
        Rres = np.fmod(Ys_img - comb + p, p).reshape(-1, m)        # rows x m
        S = rng.integers(0, p, (K, Rres.shape[0])).astype(float)
        sketch = np.fmod(sketch + _mm(S, Rres, p), p)
    NS, nullity = np_to_nm(sketch.astype(np.int64), p).nullspace()
    out = []
    for cidx in range(nullity):
        b = np.array([int(NS[i, cidx]) for i in range(m)], dtype=float)
        phi = {}
        for v in range(3):
            if n[v] == 0: phi[v] = np.zeros((0, 0)); continue
            Yb = np.stack([np.fmod(Y[v][i] @ b, p) for i in range(n[v])], axis=1)   # (dim_v, n_v)
            phi[v] = _mm(Yb, Winv[v], p)
        out.append(phi)
    return out

def find_iso_cyclic(A, B, name="", primes=None, max_primes=8, seed=1):
    """exact isomorphism A -> B for large representations, dim Hom(A,B) = 1 required."""
    primes = primes or SMALL_PRIMES
    assert A.dims == B.dims
    rng = np.random.default_rng(seed)
    data = []
    norm_pos = None
    for ip, p in enumerate(primes[:max_primes]):
        per = {v: [] for v in range(3)}
        for r in roots(p):
            Am, Bm = A.mod(p, r), B.mod(p, r)
            homs = _cyclic_iso_mod(Am, Bm, A.dims, p, rng)
            if len(homs) != 1: raise AssertionError(f"{name}: dim Hom = {len(homs)} at p={p}")
            phi = homs[0]
            # check full morphism equations mod p
            for (t, s) in ARROWS:
                if A.dims[t] * A.dims[s]:
                    lhs = _mm(nm_to_np(Bm[(t, s)]).astype(float), phi[s], p)
                    rhs = _mm(phi[t], nm_to_np(Am[(t, s)]).astype(float), p)
                    assert np.array_equal(lhs, rhs), f"{name}: morphism check failed mod {p}"
            if norm_pos is None:
                for v in range(3):
                    if A.dims[v]:
                        nz = np.argwhere(phi[v] != 0)
                        if len(nz): norm_pos = (v, int(nz[0][0]), int(nz[0][1])); break
            v, i, j = norm_pos
            c = int(phi[v][i, j]); assert c != 0
            ci = pow(c, -1, p)
            for w_ in range(3):
                per[w_].append(np_to_nm(np.mod(phi[w_].astype(np.int64) * ci, p), p) if A.dims[w_] else flint.nmod_mat(0, 0, p))
        data.append((p, per))
        exact, ok = {}, True
        for v in range(3):
            if A.dims[v] == 0: exact[v] = QMat.zeros(0, 0); continue
            M = reconstruct_qmat([(pp, interpolate_coeffs(pr[v], pp, roots(pp))) for (pp, pr) in data])
            if M is None: ok = False; break
            exact[v] = M
        if ok:
            try:
                verify_iso(A, B, exact, name)
                return exact, ip + 1
            except AssertionError:
                pass
    raise AssertionError(f"{name}: cyclic iso reconstruction did not stabilise")

# ----------------------------------------------------------------------------
# irreducibility (Burnside) and characteristic polynomials
# ----------------------------------------------------------------------------
def _np_mod(M, p):
    return nm_to_np(M).astype(np.int64) if M.nrows() * M.ncols() else np.zeros((M.nrows(), M.ncols()), np.int64)

def loop_algebra_dim(Zm, n_sigma, p, cap=None):
    """dimension of the algebra generated by t_1 = h_{s1}h_{1s}, t_e = h_{se}h_{es} in End(V_sigma)
    over F_p (span of all words, including the empty word)."""
    n = n_sigma
    if n == 0: return 0
    t1 = _np_mod(Zm[(1, 0)] * Zm[(0, 1)], p) if Zm[(0, 1)].nrows() else np.zeros((n, n), np.int64)
    te = _np_mod(Zm[(1, 2)] * Zm[(2, 1)], p) if Zm[(2, 1)].nrows() else np.zeros((n, n), np.int64)
    ech = _Echelon(n * n, p)
    queue = [np.eye(n, dtype=np.int64)]
    ech.add(ech.reduce(queue[0].ravel()))
    target = n * n if cap is None else min(cap, n * n)
    while queue and len(ech.piv) < target:
        Wd = queue.pop(0)
        for g in (t1, te):
            Y = np.mod(g @ Wd, p)
            y = ech.reduce(Y.ravel())
            if y.any():
                ech.add(y); queue.append(Y)
                if len(ech.piv) >= target: break
    return len(ech.piv)

IRRED_MAX_SIGMA = 16

def irreducible(Z, p=None, j=0):
    """Rigorous irreducibility certificate.  Z has no proper non-zero subrepresentation if
      (i)  the loops t_1, t_e generate all of End(V_sigma)            [then a sub with S_sigma != 0
           has S_sigma = V_sigma, hence contains h_{1s}V_sigma and h_{es}V_sigma], and
      (ii) h_{1s}, h_{es} are surjective and h_{s1}, h_{se} injective  [then S_sigma = V_sigma gives
           S = Z, and S_sigma = 0 forces S_1 = S_eps = 0].
    Ranks and the algebra dimension are computed modulo p; they can only drop under reduction, so
    reaching the maximal values modulo p proves them over Q(w).  Returns (True, info) if certified,
    (False, info) otherwise (then Z is reducible unless p is a bad prime)."""
    p = p or SMALL_PRIMES[0]
    r = roots(p)[j]
    Zm = Z.mod(p, r)
    n1, ns, ne = Z.dims
    info = {"alg_dim": None, "n_sigma": ns}
    if ns > IRRED_MAX_SIGMA:
        info["skipped"] = True
        return (None, info)
    ok = True
    if ns == 0:
        return (sum(Z.dims) == 1, info)
    rk = lambda M: M.rank() if M.nrows() * M.ncols() else 0
    surj = (rk(Zm[(0, 1)]) == n1) and (rk(Zm[(2, 1)]) == ne)
    inj = (rk(Zm[(1, 0)]) == n1) and (rk(Zm[(1, 2)]) == ne)
    info["arrows_ok"] = surj and inj
    d = loop_algebra_dim(Zm, ns, p)
    info["alg_dim"] = d
    return (surj and inj and d == ns * ns, info)

def charpoly_sigma(Zm, n_sigma, p):
    """characteristic polynomials of t_1 and t_e on V_sigma, modulo p (flint nmod_poly)."""
    x = flint.nmod_poly([0, 1], p)
    if n_sigma == 0:
        one = flint.nmod_poly([1], p)
        return one, one
    t1 = Zm[(1, 0)] * Zm[(0, 1)] if Zm[(0, 1)].nrows() else flint.nmod_mat(n_sigma, n_sigma, p)
    te = Zm[(1, 2)] * Zm[(2, 1)] if Zm[(2, 1)].nrows() else flint.nmod_mat(n_sigma, n_sigma, p)
    return t1.charpoly(), te.charpoly()

def shift_poly(P, c, p):
    """characteristic polynomial after t -> c t:  det(x - c t) = c^n P(x / c)."""
    coeffs = [int(a) for a in P.coeffs()]
    n = len(coeffs) - 1
    out = [coeffs[k] * pow(c, n - k, p) % p for k in range(n + 1)]
    return flint.nmod_poly(out, p)
