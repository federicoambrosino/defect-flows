"""
exact.py -- per-model exact computations for M(p,q) over Q(zeta_{4q}): unknown sub-representations found
by MeatAxe modulo primes at every embedding, reconstructed exactly, and certified.
"""
import flint
from .cyclo import FMat, reconstruct
from .gquiver import Rep, fuse, fuse_all, topological
from . import gmorph as G
from .meataxe import is_irreducible, composition_factors

def _rref_cols(vecs, n, p):
    """canonical basis (as columns) of span(vecs) in F_p^n: rref rows, transposed"""
    if not vecs: return []
    Mx = flint.nmod_mat(len(vecs), n, [c for v in vecs for c in v], p)
    R, rk = Mx.rref()
    return [[int(R[r, c]) for c in range(n)] for r in range(rk)]

def find_sub(Z, want=None, name=""):
    """exact proper subrepresentation W of Z (unique if Z has two composition factors and is non-split).
    want(dims_sub) -> bool selects which sub (by its dimension vector) when several are found.
    Returns (S, Q, phi) with phi_v normalised to the identity on pivot rows; certified."""
    cat = Z.cat; F = cat.F; NV = cat.nv
    data, pivots, sdims = [], None, None
    for ip, p in enumerate(F.primes('search')):
        per = {v: [] for v in range(NV)}
        for r in F.roots(p):
            Zm = Z.mod(p, r)
            irr, sub = is_irreducible(list(Z.dims), Zm, p, tries=40)
            assert irr is False, f"{name}: no proper sub found at an embedding"
            dims = tuple(len(sub[v]) for v in range(NV))
            if want is not None and not want(dims):
                # try the other factor: take the dual's sub, whose annihilator is the complementary sub
                dual = {(s, t): M.transpose() for (t, s), M in Zm.items()}
                irr2, subd = is_irreducible(list(Z.dims), dual, p, tries=40, seed=7)
                ann = {}
                for v in range(NV):
                    B = subd[v]
                    if Z.dims[v] == 0: ann[v] = []; continue
                    if not B: ann[v] = [[1 if i == j else 0 for i in range(Z.dims[v])] for j in range(Z.dims[v])]; continue
                    Mb = flint.nmod_mat(len(B), Z.dims[v], [c for b in B for c in b], p)
                    K, rk = Mb.nullspace()
                    ann[v] = [[int(K[i, j]) for i in range(Z.dims[v])] for j in range(rk)]
                sub = ann; dims = tuple(len(sub[v]) for v in range(NV))
                assert want(dims), f"{name}: could not find the wanted sub, got {dims}"
            if sdims is None: sdims = dims
            assert dims == sdims, f"{name}: sub dimension changed across embeddings"
            phi = {}
            for v in range(NV):
                cols = _rref_cols(sub[v], Z.dims[v], p)
                k = len(cols)
                M = flint.nmod_mat(Z.dims[v], k, [cols[j][i] for i in range(Z.dims[v]) for j in range(k)], p) if k else flint.nmod_mat(Z.dims[v], 0, p)
                phi[v] = M
            if pivots is None:
                pivots = {v: (G._choose_pivots(phi[v], p) if sdims[v] else []) for v in range(NV)}
            for v in range(NV):
                k = sdims[v]
                if k:
                    B = flint.nmod_mat(k, k, [int(phi[v][pivots[v][i], j]) for i in range(k) for j in range(k)], p)
                    phi[v] = phi[v] * B.inv()
                per[v].append(phi[v])
        data.append((p, per))
        exact, ok = {}, True
        for v in range(NV):
            if Z.dims[v] * sdims[v] == 0:
                exact[v] = FMat.zeros(F, Z.dims[v], sdims[v]); continue
            M = reconstruct(F, [(pp, F.interpolate(pr[v], pp)) for pp, pr in data])
            if M is None: ok = False; break
            exact[v] = M
        if not ok: continue
        try:
            S, Q, nid = _sub_quot_exact(Z, exact, pivots, sdims, name)
            return S, Q, exact, nid
        except AssertionError:
            continue
    raise AssertionError(f"{name}: sub reconstruction did not stabilise")

def _sub_quot_exact(Z, phi, piv, sdims, name):
    cat = Z.cat; F = cat.F; NV = cat.nv
    Sh, Qh = {}, {}
    nid = 0
    sel = lambda rows, n: FMat.from_entries(F, [[1 if j == r else 0 for j in range(n)] for r in rows]) if rows else FMat.zeros(F, 0, n)
    for v in range(NV):
        if sdims[v]:
            G.verify_identity([(1, [sel(piv[v], Z.dims[v]), phi[v]]), (-1, [FMat.identity(F, sdims[v])])], f"{name} identity on pivots {v}"); nid += 1
    for (t, s) in cat.arrows:
        Jt = [i for i in range(Z.dims[t]) if i not in piv[t]]
        Js = [i for i in range(Z.dims[s]) if i not in piv[s]]
        Z_ts = Z.h[(t, s)]
        if sdims[s]:
            ZP = Z_ts * phi[s]
            Sh[(t, s)] = sel(piv[t], Z.dims[t]) * ZP if sdims[t] else FMat.zeros(F, 0, sdims[s])
            # invariance: (Z phi_s)[J_t] = phi_t[J_t] S_ts
            if Jt:
                lhs = sel(Jt, Z.dims[t]) * ZP
                rhs = (sel(Jt, Z.dims[t]) * phi[t]) * Sh[(t, s)] if sdims[t] else FMat.zeros(F, len(Jt), sdims[s])
                G.verify_identity([(1, [lhs]), (-1, [rhs])], f"{name} invariance {t}{s}"); nid += 1
        Ejs = sel(Js, Z.dims[s]).T() if Js else FMat.zeros(F, Z.dims[s], 0)
        Qts = sel(Jt, Z.dims[t]) * Z_ts * Ejs if Jt and Js else FMat.zeros(F, len(Jt), len(Js))
        if sdims[t] and Jt and Js:
            Qts = Qts - (sel(Jt, Z.dims[t]) * phi[t]) * (sel(piv[t], Z.dims[t]) * Z_ts * Ejs)
        Qh[(t, s)] = Qts
    S = Rep(cat, sdims, Sh, "sub")
    Q = Rep(cat, [Z.dims[v] - sdims[v] for v in range(NV)], Qh, "quot")
    return S, Q, nid
