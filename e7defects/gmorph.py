"""
gmorph.py -- morphisms of representations of a general quiver (gquiver.Rep) over a cyclotomic field
(cyclo.Field): Hom spaces mod p, certified short exact sequences and isomorphisms, cyclic-vector method,
rigorous multimodular verification.  Same algorithms as morphisms.py, for any vertex set, arrow set
and cyclotomic field; the coefficient bound uses the field constant C (16 for Phi_32).
"""
import math, random, time
import numpy as np
import flint
from .cyclo import FMat, D as NW, reconstruct
from .gquiver import Rep

STATS = {"identities": 0, "prime_checks": 0}

def nm_kron(A, B, p):
    a = np.array([int(x) for x in A.entries()], dtype=object).reshape(A.nrows(), A.ncols()) if A.nrows()*A.ncols() else np.zeros((A.nrows(), A.ncols()), dtype=object)
    b = np.array([int(x) for x in B.entries()], dtype=object).reshape(B.nrows(), B.ncols()) if B.nrows()*B.ncols() else np.zeros((B.nrows(), B.ncols()), dtype=object)
    K = np.kron(a, b) if a.size and b.size else np.zeros((A.nrows() * B.nrows(), A.ncols() * B.ncols()), dtype=object)
    return flint.nmod_mat(K.shape[0], K.shape[1], [int(x) % p for x in K.ravel()], p)
def nm_eye(n, p): return flint.nmod_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)], p)
def nm_to_np(A):
    m, n = A.nrows(), A.ncols()
    if m * n == 0: return np.zeros((m, n), dtype=np.int64)
    return np.array([int(x) for x in A.entries()], dtype=np.int64).reshape(m, n)
def np_to_nm(a, p):
    a = np.asarray(a)
    return flint.nmod_mat(a.shape[0], a.shape[1], [int(x) % p for x in a.ravel()], p)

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
            if j > 0: Bd *= fac[j - 1].n * fac[0].F.C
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
    F = terms[0][1][0].F
    for p in F.primes('verify'):
        for r in F.roots(p):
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
def hom_system(Sm, Zm, dS, dZ, p, arrows):
    """linear system for phi: S -> Z;  unknowns vec_row(phi_0), vec_row(phi_1), vec_row(phi_2)."""
    offs, o = [], 0
    for v in range(len(dS)):
        offs.append(o); o += dZ[v] * dS[v]
    nunk = o
    rows = []
    for (t, s) in arrows:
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

def hom_basis(Sm, Zm, dS, dZ, p, arrows):
    Mx, offs, nunk = hom_system(Sm, Zm, dS, dZ, p, arrows)
    if nunk == 0: return [], offs
    Nb, nullity = Mx.nullspace()
    basis = []
    for c in range(nullity):
        vec = [int(Nb[i, c]) for i in range(nunk)]
        basis.append(vec)
    return basis, offs

def vec_to_maps(vec, offs, dS, dZ, p):
    out = {}
    for v in range(len(dS)):
        a, b = dZ[v], dS[v]
        out[v] = flint.nmod_mat(a, b, [vec[offs[v] + i] % p for i in range(a * b)], p)
    return out

def hom_dim(S, Z, p=None, j=0):
    """dim Hom(S, Z) modulo p at the root r_j: a rigorous upper bound on the exact dimension."""
    F = S.cat.F
    p = p or F.primes('search')[0]
    r = F.roots(p)[j]
    basis, _ = hom_basis(S.mod(p, r), Z.mod(p, r), S.dims, Z.dims, p, S.cat.arrows)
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
        F, ARROWS, NV = S.cat.F, S.cat.arrows, S.cat.nv
        n = 0
        for (t, s) in ARROWS:
            if Z.dims[t] * S.dims[s]:
                verify_identity([(1, [Z.h[(t, s)], self.phi[s]]), (-1, [self.phi[t], S.h[(t, s)]])], f"{label} phi arrow {t}{s}"); n += 1
            if Q.dims[t] * Z.dims[s]:
                verify_identity([(1, [Q.h[(t, s)], self.q[s]]), (-1, [self.q[t], Z.h[(t, s)]])], f"{label} q arrow {t}{s}"); n += 1
        for v in range(NV):
            if Q.dims[v] * S.dims[v]:
                verify_identity([(1, [self.q[v], self.phi[v]])], f"{label} q phi = 0 at {v}"); n += 1
            if S.dims[v]:
                # phi_v restricted to pivot rows is invertible: Linv * phi_piv = 1
                sel = FMat.from_entries(F, [[1 if j == self.piv[v][i] else 0 for j in range(Z.dims[v])] for i in range(S.dims[v])])
                verify_identity([(1, [self.Linv[v], sel, self.phi[v]]), (-1, [FMat.identity(F, S.dims[v])])], f"{label} phi injective at {v}"); n += 1
            if Q.dims[v]:
                comp = self.complement(v)
                P = FMat.from_entries(F, [[1 if j == comp[i] else 0 for i in range(len(comp))] for j in range(Z.dims[v])]) if Z.dims[v] else None
                verify_identity([(1, [self.q[v], P]), (-1, [FMat.identity(F, Q.dims[v])])], f"{label} q surjective at {v}"); n += 1
        self.identities = n
        return True

def find_ses(S, Z, name="", primes=None, max_primes=None, normalize_value=1):
    """Find the (unique up to scale) embedding S -> Z, build the quotient, reconstruct all
    maps exactly and return a certified exact SES.  Requires dim Hom(S, Z) = 1 at every embedding."""
    cat = S.cat; F = cat.F; ARROWS = cat.arrows; NV = cat.nv
    primes = primes or F.primes('search')
    max_primes = max_primes or len(primes)
    dS, dZ = S.dims, Z.dims
    norm_pos = None
    piv = None
    data = []   # per prime: dict of lists over embeddings
    for ip, p in enumerate(primes[:max_primes]):
        per = {"phi": {v: [] for v in range(NV)}, "q": {v: [] for v in range(NV)},
               "Linv": {v: [] for v in range(NV)}, "Q": {a: [] for a in ARROWS}}
        for r in F.roots(p):
            Sm, Zm = S.mod(p, r), Z.mod(p, r)
            basis, offs = hom_basis(Sm, Zm, dS, dZ, p, ARROWS)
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
                piv = {v: _choose_pivots(phi[v], p) for v in range(NV)}
            q, Linv = {}, {}
            for v in range(NV):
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
            for v in range(NV):
                per["phi"][v].append(phi[v]); per["q"][v].append(q[v]); per["Linv"][v].append(Linv[v])
            for a in ARROWS: per["Q"][a].append(Qa[a])
        data.append((p, per))
        # try reconstruction with the primes so far
        ok = True
        exact = {"phi": {}, "q": {}, "Linv": {}, "Q": {}}
        for key in ["phi", "q", "Linv"]:
            for v in range(NV):
                coeffs = [(pp, F.interpolate(pr[key][v], pp)) for (pp, pr) in data]
                if coeffs[0][1][0].nrows() * coeffs[0][1][0].ncols() == 0:
                    exact[key][v] = FMat.zeros(F, coeffs[0][1][0].nrows(), coeffs[0][1][0].ncols()); continue
                M = reconstruct(F, coeffs)
                if M is None: ok = False; break
                exact[key][v] = M
            if not ok: break
        if ok:
            for a in ARROWS:
                coeffs = [(pp, F.interpolate(pr["Q"][a], pp)) for (pp, pr) in data]
                if coeffs[0][1][0].nrows() * coeffs[0][1][0].ncols() == 0:
                    exact["Q"][a] = FMat.zeros(F, coeffs[0][1][0].nrows(), coeffs[0][1][0].ncols()); continue
                M = reconstruct(F, coeffs)
                if M is None: ok = False; break
                exact["Q"][a] = M
        if ok:
            labels = {v: [f"[{Z.labels[v][j]}]" for j in range(dZ[v]) if j not in piv[v]] for v in range(NV)}
            Qrep = Rep(cat, tuple(dZ[v] - dS[v] for v in range(NV)), exact["Q"], name, labels)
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
        NV = Kd.cat.nv
        self.K = Rep(Kd.cat, Kd.dims, Kd.h, "K", {v: [f"k_{{{i + 1}}}" for i in range(Kd.dims[v])] for v in range(NV)})
        self.Z, self.Q = dual_ses.Z.dual(), dual_ses.S.dual()
        self.pi = {v: dual_ses.phi[v].T() for v in range(NV)}     # Z -> Q
        self.iota = {v: dual_ses.q[v].T() for v in range(NV)}     # K -> Z
        self.nprimes, self.identities = dual_ses.nprimes, dual_ses.identities

def find_onto(Z, Q, name=""):
    """certified exact sequence 0 -> K -> Z -> Q -> 0 for a surjection Z -> Q (dim Hom(Z,Q) = 1).
    Duality transposes every certified identity, so exactness of the dual sequence is exactness here."""
    return Onto(find_ses(Q.dual(), Z.dual(), name + " (dual)"))

def find_iso(A, B, name="", primes=None, max_primes=None):
    """exact isomorphism A -> B (dim Hom = 1 required); returns dict of exact maps, certified."""
    cat = A.cat; F = cat.F; NV = cat.nv
    primes = primes or F.primes('search')
    max_primes = max_primes or len(primes)
    assert A.dims == B.dims
    norm_pos = None
    data = []
    for ip, p in enumerate(primes[:max_primes]):
        per = {v: [] for v in range(NV)}
        for r in F.roots(p):
            basis, offs = hom_basis(A.mod(p, r), B.mod(p, r), A.dims, B.dims, p, cat.arrows)
            if len(basis) != 1: raise AssertionError(f"{name}: dim Hom = {len(basis)}")
            vec = basis[0]
            if norm_pos is None: norm_pos = next(i for i, x in enumerate(vec) if x % p)
            ci = pow(vec[norm_pos] % p, -1, p)
            vec = [x * ci % p for x in vec]
            m = vec_to_maps(vec, offs, A.dims, B.dims, p)
            for v in range(NV): per[v].append(m[v])
        data.append((p, per))
        exact, ok = {}, True
        for v in range(NV):
            if A.dims[v] == 0: exact[v] = FMat.zeros(F, 0, 0); continue
            M = reconstruct(F, [(pp, F.interpolate(pr[v], pp)) for (pp, pr) in data])
            if M is None: ok = False; break
            exact[v] = M
        if ok:
            try:
                verify_iso(A, B, exact, name)
                return exact
            except AssertionError:
                pass
    raise AssertionError(f"{name}: iso reconstruction did not stabilise")

def verify_map(A, B, phi, label, rank):
    """Check a supplied full rank map on the original representations."""
    if A.cat is not B.cat or not isinstance(phi, dict) or set(phi) != set(range(A.cat.nv)):
        raise AssertionError(f"{label}: incompatible category or missing vertex map")
    F = A.cat.F
    p = F.primes('verify')[0]
    r = F.roots(p)[0]
    for v, M in phi.items():
        if M.F is not F or (M.m, M.n) != (B.dims[v], A.dims[v]):
            raise AssertionError(f"{label}: wrong field or shape at vertex {v}")
        # A full rank reduction certifies full rank over the number field.
        if rank[v] and M.mod(p, r).rank() != rank[v]:
            raise AssertionError(f"{label}: rank not certified at vertex {v}")
    for t, s in A.cat.arrows:
        if B.dims[t] * A.dims[s]:
            verify_identity([(1, [B.h[t, s], phi[s]]), (-1, [phi[t], A.h[t, s]])],
                            f"{label} arrow {t},{s}")
    return True


def verify_iso(A, B, phi, label=""):
    if A.dims != B.dims:
        raise AssertionError(f"{label}: dimension vectors differ")
    return verify_map(A, B, phi, label, A.dims)


def certified_iso(A, B, name=""):
    maps, method = find_isomorphism(A, B, name)
    if verify_iso(A, B, maps, name) is not True:
        raise AssertionError(f"{name}: unverified isomorphism")
    return maps, method


def verify_sequence(S, Z, Q, injection, projection, name=""):
    if tuple(a + b for a, b in zip(S.dims, Q.dims)) != Z.dims:
        raise AssertionError(f"{name}: incompatible dimensions for exactness")
    verify_map(S, Z, injection, name + " injection", S.dims)
    verify_map(Z, Q, projection, name + " projection", Q.dims)
    for v in range(Z.cat.nv):
        if S.dims[v] * Q.dims[v]:
            verify_identity([(1, [projection[v], injection[v]])], f"{name}: composite at {v}")


def certified_ses(S, Z, name=""):
    seq = find_ses(S, Z, name)
    if seq is None or seq.S is not S or seq.Z is not Z or seq.verify(name) is not True:
        raise AssertionError(f"{name}: unverified sequence or wrong endpoints")
    verify_sequence(S, Z, seq.Q, seq.phi, seq.q, name)
    return seq


def certified_onto(Z, Q, name=""):
    seq = find_onto(Z, Q, name)
    if seq is None:
        raise AssertionError(f"{name}: missing quotient")
    # The dual solver reconstructs its own copies. Test the actual maps on Z and Q.
    verify_sequence(seq.K, Z, Q, seq.iota, seq.pi, name)
    return seq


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

def _cyclic_iso_mod(Cm, Bm, dims, p, rng, ARROWS):
    """one embedding: find the space of morphisms C -> B (as numpy float arrays mod p) using a
    spanning set of words applied to generators.  Returns list of maps {v: array}, basis of Hom."""
    n = dims
    NV = len(dims)
    Cf = {k: nm_to_np(v).astype(float) for k, v in Cm.items()}
    Bf = {k: nm_to_np(v).astype(float) for k, v in Bm.items()}
    ech = {v: _Echelon(n[v], p) for v in range(NV)}
    words = {v: [] for v in range(NV)}     # list of (parent_vertex, parent_index, arrow) or ('gen', g)
    vecs = {v: [] for v in range(NV)}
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
    while sum(len(words[v]) for v in range(NV)) < sum(n):
        # new generator at the vertex with the largest deficit
        v0 = max(range(NV), key=lambda v: n[v] - len(words[v]))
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
    Y = {v: np.zeros((len(words[v]), n[v], m)) for v in range(NV)}
    for (v, i) in order:
            origin = words[v][i]
            if origin[0] == "gen":
                g = origin[1]
                Y[v][i][:, goff[g]:goff[g] + n[v]] = np.eye(n[v])
            else:
                s, j, a = origin
                Y[v][i] = _mm(Bf[a], Y[s][j], p)
    W = {v: np.array(vecs[v], dtype=float).T if n[v] else np.zeros((0, 0)) for v in range(NV)}  # columns = words
    Winv = {}
    for v in range(NV):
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
        for v in range(NV):
            if n[v] == 0: phi[v] = np.zeros((0, 0)); continue
            Yb = np.stack([np.fmod(Y[v][i] @ b, p) for i in range(n[v])], axis=1)   # (dim_v, n_v)
            phi[v] = _mm(Yb, Winv[v], p)
        out.append(phi)
    return out

def find_iso_cyclic(A, B, name="", primes=None, max_primes=8, seed=1):
    """exact isomorphism A -> B for large representations, dim Hom(A,B) = 1 required."""
    cat = A.cat; F = cat.F; NV = cat.nv; ARROWS = cat.arrows
    primes = primes or F.primes('small')
    assert A.dims == B.dims
    rng = np.random.default_rng(seed)
    data = []
    norm_pos = None
    for ip, p in enumerate(primes[:max_primes]):
        per = {v: [] for v in range(NV)}
        for r in F.roots(p):
            Am, Bm = A.mod(p, r), B.mod(p, r)
            homs = _cyclic_iso_mod(Am, Bm, A.dims, p, rng, ARROWS)
            if len(homs) != 1: raise AssertionError(f"{name}: dim Hom = {len(homs)} at p={p}")
            phi = homs[0]
            # check full morphism equations mod p
            for (t, s) in ARROWS:
                if A.dims[t] * A.dims[s]:
                    lhs = _mm(nm_to_np(Bm[(t, s)]).astype(float), phi[s], p)
                    rhs = _mm(phi[t], nm_to_np(Am[(t, s)]).astype(float), p)
                    assert np.array_equal(lhs, rhs), f"{name}: morphism check failed mod {p}"
            if norm_pos is None:
                for v in range(NV):
                    if A.dims[v]:
                        nz = np.argwhere(phi[v] != 0)
                        if len(nz): norm_pos = (v, int(nz[0][0]), int(nz[0][1])); break
            v, i, j = norm_pos
            c = int(phi[v][i, j]); assert c != 0
            ci = pow(c, -1, p)
            for w_ in range(NV):
                per[w_].append(np_to_nm(np.mod(phi[w_].astype(np.int64) * ci, p), p) if A.dims[w_] else flint.nmod_mat(0, 0, p))
        data.append((p, per))
        exact, ok = {}, True
        for v in range(NV):
            if A.dims[v] == 0: exact[v] = FMat.zeros(F, 0, 0); continue
            M = reconstruct(F, [(pp, F.interpolate(pr[v], pp)) for (pp, pr) in data])
            if M is None: ok = False; break
            exact[v] = M
        if ok:
            try:
                verify_iso(A, B, exact, name)
                return exact, ip + 1
            except AssertionError:
                pass
    raise AssertionError(f"{name}: cyclic iso reconstruction did not stabilise")

