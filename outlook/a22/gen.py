"""
gen.py -- (1,2)-perturbed defects of the (1,s) row at GENERIC quantum parameter A.

Two backends share the same construction code:
  * Pt(p, a): everything modulo a prime p with A specialised to a in F_p   (search, reconstruction)
  * Sym():    exact rational functions of A over Q (flint fmpq_poly)        (verification)
The category is U_q(sl2) in the Kauffman-Lins gauge with no truncation (labels a = s-1 >= 0):
F^{abc}_d[e,f] = {a b f; c d e}_KL, R^{ab}_c = (-1)^{(a+b-c)/2} A^{(c(c+2)-a(a+2)-b(b+2))/2}.
A representation is (dims, {(t, s): matrix}) on the arrows s -> t = s +- 1 of the (1,2) field; rotating
lambda -> c lambda multiplies the up-arrows (t = s + 1) by c.
"""
import sys, os, math, random
import flint
from .kl import KL

# ----------------------------------------------------------------------------------------------
# scalars
# ----------------------------------------------------------------------------------------------
class Zp:
    __slots__ = ("v", "p")
    def __init__(self, v, p): self.v, self.p = v % p, p
    def _c(self, o): return o.v if isinstance(o, Zp) else o % self.p
    def __add__(self, o): return Zp(self.v + self._c(o), self.p)
    __radd__ = __add__
    def __sub__(self, o): return Zp(self.v - self._c(o), self.p)
    def __rsub__(self, o): return Zp(self._c(o) - self.v, self.p)
    def __neg__(self): return Zp(-self.v, self.p)
    def __mul__(self, o): return Zp(self.v * self._c(o), self.p)
    __rmul__ = __mul__
    def __truediv__(self, o):
        c = self._c(o)
        if c == 0: raise ZeroDivisionError("Zp")
        return Zp(self.v * pow(c, -1, self.p), self.p)
    def __rtruediv__(self, o): return Zp(self._c(o), self.p) / self
    def __eq__(self, o): return self.v == self._c(o)
    def __repr__(self): return f"{self.v}"

X_ = flint.fmpq_poly([0, 1])
class RF:
    """rational function num/den in A over Q, den monic, gcd 1"""
    __slots__ = ("n", "d")
    def __init__(self, n, d=None, norm=True):
        n = n if isinstance(n, flint.fmpq_poly) else flint.fmpq_poly([n])
        d = flint.fmpq_poly([1]) if d is None else (d if isinstance(d, flint.fmpq_poly) else flint.fmpq_poly([d]))
        if norm:
            if n.is_zero(): d = flint.fmpq_poly([1])
            else:
                g = n.gcd(d)
                if g.degree() > 0: n, d = n // g, d // g
                lc = d.coeffs()[-1]
                if lc != 1: n, d = n / lc, d / lc
        self.n, self.d = n, d
    @staticmethod
    def A(): return RF(X_)
    def _c(self, o): return o if isinstance(o, RF) else RF(o)
    def __add__(self, o):
        o = self._c(o)
        if self.d == o.d: return RF(self.n + o.n, self.d)
        return RF(self.n * o.d + o.n * self.d, self.d * o.d)
    __radd__ = __add__
    def __neg__(self): return RF(-self.n, self.d, False)
    def __sub__(self, o): return self + (-self._c(o))
    def __rsub__(self, o): return self._c(o) - self
    def __mul__(self, o):
        o = self._c(o)
        if self.n.is_zero() or o.n.is_zero(): return RF(0)
        return RF(self.n * o.n, self.d * o.d)
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = self._c(o)
        if o.n.is_zero(): raise ZeroDivisionError("RF")
        return RF(self.n * o.d, self.d * o.n)
    def __rtruediv__(self, o): return self._c(o) / self
    def is_zero(self): return self.n.is_zero()
    def __eq__(self, o): return (self - self._c(o)).is_zero()
    def ev(self, a):
        """value at a rational/integer point (fmpq)"""
        return self.n(a) / self.d(a)
    def evp(self, a, p):
        n = _modp(self.n, p); d = _modp(self.d, p)
        dv = d(a)
        if int(dv) == 0: raise ZeroDivisionError("pole")
        return int(n(a)) * pow(int(dv), -1, p) % p
    def deg(self): return max(self.n.degree(), 0), self.d.degree()
    def __repr__(self): return f"({self.n})/({self.d})"

def _modp(P, p):
    c = P.coeffs()
    return flint.nmod_poly([int(x.p) * pow(int(x.q), -1, p) % p for x in c] if c else [0], p)

# ----------------------------------------------------------------------------------------------
# matrices (lists of rows of scalars, or nmod_mat for Zp); generic helpers
# ----------------------------------------------------------------------------------------------
class Ring:
    """the scalar ring of a backend: zero/one, A, matrix constructors"""
    def __init__(self, kind, p=None, a=None):
        self.kind, self.p, self.a = kind, p, a
        if kind == "p":
            self.one = Zp(1, p); self.A = Zp(a, p)
        else:
            self.one = RF(1); self.A = RF.A()
        self.zero = self.one * 0
        self.KL = KL(self.A, self.one)
    def Apow(self, k):
        r = self.one
        b = self.A if k >= 0 else self.one / self.A
        for _ in range(abs(k)): r = r * b
        return r

def mzeros(R, m, n): return [[R.zero] * n for _ in range(m)]
def meye(R, n): return [[R.one if i == j else R.zero for j in range(n)] for i in range(n)]
def mmul(A, B, R):
    if not A or not B or not B[0]: return [[R.zero] * (len(B[0]) if B else 0) for _ in range(len(A))]
    n = len(B[0]); k = len(B)
    out = []
    for row in A:
        r = [R.zero] * n
        for t in range(k):
            x = row[t]
            if _isz(x): continue
            Bt = B[t]
            for j in range(n):
                if not _isz(Bt[j]): r[j] = r[j] + x * Bt[j]
        out.append(r)
    return out
def _isz(x): return x.is_zero() if isinstance(x, RF) else (x.v == 0)
def madd(A, B): return [[x + y for x, y in zip(r, s)] for r, s in zip(A, B)]
def mscale(A, c): return [[x * c for x in r] for r in A]
def mkron(A, B, R):
    m, n = len(A), (len(A[0]) if A else 0)
    k, l = len(B), (len(B[0]) if B else 0)
    out = [[R.zero] * (n * l) for _ in range(m * k)]
    for i in range(m):
        for j in range(n):
            a = A[i][j]
            if _isz(a): continue
            for r in range(k):
                for s in range(l):
                    b = B[r][s]
                    if not _isz(b): out[i * k + r][j * l + s] = a * b
    return out
def miszero(A): return all(_isz(x) for r in A for x in r)

# ----------------------------------------------------------------------------------------------
# representations and fusion
# ----------------------------------------------------------------------------------------------
class GRep:
    def __init__(self, R, dims, h):
        self.R = R
        self.dims = tuple(dims)
        L = len(dims)
        self.h = {}
        for s in range(L):
            for t in (s - 1, s + 1):
                if 0 <= t < L:
                    M = h.get((t, s))
                    if M is None: M = mzeros(R, dims[t], dims[s])
                    self.h[(t, s)] = M
    def nv(self): return len(self.dims)
    def pad(self, L):
        if L <= len(self.dims): return self
        return GRep(self.R, list(self.dims) + [0] * (L - len(self.dims)), self.h)
    def shift(self, c):
        """lambda -> c lambda: up-arrows times c"""
        return GRep(self.R, self.dims, {(t, s): (mscale(M, c) if t > s else M) for (t, s), M in self.h.items()})
    def trim(self):
        L = len(self.dims)
        while L > 1 and self.dims[L - 1] == 0: L -= 1
        return GRep(self.R, self.dims[:L], {k: M for k, M in self.h.items() if k[0] < L and k[1] < L})

def X3(R, lam=None):
    """D_{(1,1)+(1,2)}(lambda): h_{1,(1,2)} = 1, h_{(1,2),1} = lambda"""
    lam = R.one if lam is None else lam
    return GRep(R, (1, 1), {(0, 1): [[R.one]], (1, 0): [[lam]]})

def unit(R): return GRep(R, (1,), {})

def channels(A, B):
    L = A.nv() + B.nv() - 1
    ch = {u: [] for u in range(L)}
    K = A.R.KL
    for u in range(L):
        for c in range(A.nv()):
            for d in range(B.nv()):
                if A.dims[c] and B.dims[d] and K.adm(c, d, u): ch[u].append((c, d, A.dims[c] * B.dims[d]))
    return ch

def fuse(A, B):
    R = A.R; K = R.KL
    ch = channels(A, B)
    L = len(ch)
    while L > 1 and not ch[L - 1]: L -= 1
    dims = [sum(sz for (_, _, sz) in ch[u]) for u in range(L)]
    h = {}
    F = lambda a, b, c, d, e, f: K.sixj(a, b, f, c, d, e)
    Rr = lambda d2, c, u, d, v: K.rexp(d2, c, u) / K.rexp(d, c, v)
    for v in range(L):
        for u in (v - 1, v + 1):
            if not (0 <= u < L): continue
            M = mzeros(R, dims[u], dims[v])
            ro = 0
            for (c2, d2, sz2) in ch[u]:
                co = 0
                for (c, d, sz) in ch[v]:
                    blk = None
                    if d2 == d and (c2, c) in A.h and A.dims[c2] and A.dims[c]:
                        coef = F(1, c, d, u, c2, v)
                        blk = mscale(mkron(A.h[(c2, c)], meye(R, B.dims[d]), R), coef)
                    if c2 == c and (d2, d) in B.h and B.dims[d2] and B.dims[d]:
                        coef = Rr(d2, c, u, d, v) * F(1, d, c, u, d2, v)
                        b2 = mscale(mkron(meye(R, A.dims[c]), B.h[(d2, d)], R), coef)
                        blk = b2 if blk is None else madd(blk, b2)
                    if blk is not None:
                        for i in range(sz2):
                            for j in range(sz):
                                M[ro + i][co + j] = blk[i][j]
                    co += sz
                ro += sz2
            h[(u, v)] = M
    return GRep(R, dims, h)

def fuse_all(reps):
    out = reps[0]
    for r in reps[1:]: out = fuse(out, r)
    return out

# ----------------------------------------------------------------------------------------------
# modular linear algebra at a point
# ----------------------------------------------------------------------------------------------
def to_nmod(M, p, m=None, n=None):
    m = len(M) if m is None else m
    n = (len(M[0]) if M else 0) if n is None else n
    return flint.nmod_mat(m, n, [x.v for r in M for x in r], p)

def hom_space(S, Z):
    """basis of Hom(S, Z) at a point (mod p), RREF-normalised; each element {v: list-matrix}"""
    R = S.R; p = R.p
    L = max(S.nv(), Z.nv()); S = S.pad(L); Z = Z.pad(L)
    offs, o = [], 0
    for v in range(L):
        offs.append(o); o += Z.dims[v] * S.dims[v]
    nunk = o
    rows = []
    for (t, s) in Z.h:
        dZt, dZs, dSt, dSs = Z.dims[t], Z.dims[s], S.dims[t], S.dims[s]
        if dZt * dSs == 0: continue
        for i in range(dZt):
            for j in range(dSs):
                row = [0] * nunk
                # (Z_ts phi_s)_{ij} = sum_k Z[i][k] phi_s[k][j]
                for k in range(dZs):
                    z = Z.h[(t, s)][i][k].v
                    if z: row[offs[s] + k * dSs + j] = (row[offs[s] + k * dSs + j] + z) % p
                # -(phi_t S_ts)_{ij} = - sum_k phi_t[i][k] S[k][j]
                for k in range(dSt):
                    x = S.h[(t, s)][k][j].v
                    if x: row[offs[t] + i * dSt + k] = (row[offs[t] + i * dSt + k] - x) % p
                rows.append(row)
    if nunk == 0: return []
    if not rows: rows = [[0] * nunk]
    Mx = flint.nmod_mat(len(rows), nunk, [x for r in rows for x in r], p)
    N, nul = Mx.nullspace()
    if nul == 0: return []
    B = flint.nmod_mat(nul, nunk, [int(N[i, c]) for c in range(nul) for i in range(nunk)], p)
    B, rk = B.rref()
    out = []
    for c in range(rk):
        vec = [int(B[c, i]) for i in range(nunk)]
        mp = {}
        for v in range(L):
            a, b = Z.dims[v], S.dims[v]
            mp[v] = [[Zp(vec[offs[v] + i * b + j], p) for j in range(b)] for i in range(a)]
        out.append(mp)
    return out

# ----------------------------------------------------------------------------------------------
# canonical sub-objects and quotients at a point
# ----------------------------------------------------------------------------------------------
def _pivots_rows(phi, p):
    """row indices I with phi[I] invertible: pivot columns of rref(phi^T)"""
    m = len(phi); k = len(phi[0]) if phi else 0
    if k == 0: return []
    T = flint.nmod_mat(k, m, [phi[i][j].v for j in range(k) for i in range(m)], p)
    Rr, rk = T.rref()
    assert rk == k, "embedding not injective at this vertex"
    piv = []
    for r in range(k):
        c = next(c for c in range(m) if int(Rr[r, c]) != 0)
        piv.append(c)
    return piv

def normalize_embedding(phi, R):
    """phi: {v: dZ_v x dS_v list-matrix}; returns (phin, I, J) with phin_v[I_v] = identity"""
    p = R.p
    out, I, J = {}, {}, {}
    for v, M in phi.items():
        m = len(M); k = len(M[0]) if M else 0
        if k == 0:
            out[v] = M; I[v] = []; J[v] = list(range(m)); continue
        piv = _pivots_rows(M, p)
        B = flint.nmod_mat(k, k, [M[i][j].v for i in piv for j in range(k)], p)
        Binv = B.inv()
        Mn = flint.nmod_mat(m, k, [M[i][j].v for i in range(m) for j in range(k)], p) * Binv
        out[v] = [[Zp(int(Mn[i, j]), p) for j in range(k)] for i in range(m)]
        I[v] = piv; J[v] = [i for i in range(m) if i not in piv]
    return out, I, J

def sub_and_quotient(Z, phin, I, J, R):
    """S_ts = (Z_ts phi_s)[I_t], Q_ts = Z[J_t, J_s] - phi_t[J_t] Z[I_t, J_s]"""
    L = Z.nv()
    sd = [len(I.get(v, [])) for v in range(L)]
    qd = [Z.dims[v] - sd[v] for v in range(L)]
    Sh, Qh = {}, {}
    for (t, s), M in Z.h.items():
        It, Jt, Is, Js = I.get(t, []), J.get(t, list(range(Z.dims[t]))), I.get(s, []), J.get(s, list(range(Z.dims[s])))
        if sd[s]:
            ZP = mmul(M, phin[s], R)
            Sh[(t, s)] = [ZP[i] for i in It]
        Zjj = [[M[i][j] for j in Js] for i in Jt]
        if sd[t]:
            PhiJ = [phin[t][i] for i in Jt]
            Zij = [[M[i][j] for j in Js] for i in It]
            corr = mmul(PhiJ, Zij, R)
            Zjj = [[x - y for x, y in zip(r1, r2)] for r1, r2 in zip(Zjj, corr)]
        Qh[(t, s)] = Zjj
    return GRep(R, sd, Sh), GRep(R, qd, Qh)

def nm(Z):
    p = Z.R.p
    return {k: to_nmod(M, p, Z.dims[k[0]], Z.dims[k[1]]) for k, M in Z.h.items()}

def minv(M, R):
    """inverse of a small square matrix (Gauss-Jordan), any backend"""
    n = len(M)
    A = [list(r) + [R.one if i == j else R.zero for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        piv = next(r for r in range(c, n) if not _isz(A[r][c]))
        A[c], A[piv] = A[piv], A[c]
        inv = R.one / A[c][c]
        A[c] = [x * inv for x in A[c]]
        for r in range(n):
            if r != c and not _isz(A[r][c]):
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [r[n:] for r in A]

def normalize_with(phi, I, R):
    """phi_v * (phi_v[I_v])^{-1} for given pivot rows I (any backend)"""
    out, J = {}, {}
    for v, M in phi.items():
        m = len(M); k = len(M[0]) if M else 0
        if k == 0: out[v] = M; J[v] = list(range(m)); continue
        B = [M[i] for i in I[v]]
        out[v] = mmul(M, minv(B, R), R)
        J[v] = [i for i in range(m) if i not in I[v]]
    return out, J
