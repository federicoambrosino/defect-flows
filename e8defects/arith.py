"""
arith.py -- exact and modular arithmetic over the cyclotomic field K = Q(w), w = exp(i pi/16).

* QW   : an element of K, stored as 16 rational coefficients in the basis w^0, ..., w^15 (w^16 = -1).
* QMat : an exact matrix over K, stored as 16 integer "coefficient planes" and a common denominator,
         M = (sum_k N_k w^k) / D.
* Reduction modulo primes p = 1 mod 32: x^16 + 1 has 16 distinct roots r_j in F_p, so K has 16
  reductions w -> r_j.  Linear algebra is done in F_p (python-flint nmod_mat), and exact objects are
  recovered by interpolation over the 16 roots, Chinese remaindering over primes and rational
  reconstruction.  Every exact object obtained this way is afterwards *certified* by exact identities
  (morphisms.verify_identity), so the modular steps are only a search method.

The size of the primes adapts to the platform: 62-bit primes where python-flint accepts 64-bit
moduli, 31-bit primes in WebAssembly (Pyodide), where C longs have 32 bits.
"""
from fractions import Fraction
import math, random
import numpy as np
import flint

NW = 16

def _max_modulus_bits():
    """62 if python-flint accepts 64-bit moduli on this platform, else 31 (e.g. WebAssembly)."""
    try:
        flint.nmod_mat(1, 1, [1], (1 << 61) - 1)
        return 62
    except (OverflowError, ValueError):
        return 31

MODULUS_BITS = _max_modulus_bits()

# ----------------------------------------------------------------------------
# scalars in Q(w)
# ----------------------------------------------------------------------------
class QW:
    """Element of Q(w), w^16=-1, as 16 Fraction coefficients."""
    __slots__ = ("c",)
    def __init__(self, c=None):
        if c is None:
            c = [Fraction(0)] * NW
        elif isinstance(c, (int, Fraction)):
            c = [Fraction(c)] + [Fraction(0)] * (NW - 1)
        self.c = [Fraction(x) for x in c]
    @staticmethod
    def w(k):
        k %= 2 * NW
        c = [Fraction(0)] * NW
        if k < NW: c[k] = Fraction(1)
        else:      c[k - NW] = Fraction(-1)
        return QW(c)
    def __add__(self, o):
        o = o if isinstance(o, QW) else QW(o)
        return QW([a + b for a, b in zip(self.c, o.c)])
    __radd__ = __add__
    def __neg__(self): return QW([-a for a in self.c])
    def __sub__(self, o): return self + (-(o if isinstance(o, QW) else QW(o)))
    def __rsub__(self, o): return QW(o) - self
    def __mul__(self, o):
        if not isinstance(o, QW): o = QW(o)
        r = [Fraction(0)] * NW
        for i, a in enumerate(self.c):
            if a == 0: continue
            for j, b in enumerate(o.c):
                if b == 0: continue
                k = i + j
                if k < NW: r[k] += a * b
                else:      r[k - NW] -= a * b
        return QW(r)
    __rmul__ = __mul__
    def mulmat(self):
        """16x16 rational matrix of multiplication by self (acting on coefficient vectors)."""
        M = [[Fraction(0)] * NW for _ in range(NW)]
        for j in range(NW):
            col = (self * QW.w(j)).c
            for i in range(NW): M[i][j] = col[i]
        return M
    def inv(self):
        M = flint.fmpq_mat(NW, NW, [flint.fmpq(x.numerator, x.denominator) for row in self.mulmat() for x in row])
        e = flint.fmpq_mat(NW, 1, [1] + [0] * (NW - 1))
        s = M.solve(e)
        return QW([Fraction(int(s[i, 0].p), int(s[i, 0].q)) for i in range(NW)])
    def __truediv__(self, o):
        o = o if isinstance(o, QW) else QW(o)
        return self * o.inv()
    def __eq__(self, o):
        o = o if isinstance(o, QW) else QW(o)
        return self.c == o.c
    def is_zero(self): return all(x == 0 for x in self.c)
    def conj(self):
        """complex conjugation w -> w^{-1} = -w^{16-k}"""
        c = [self.c[0]] + [-self.c[NW - k] for k in range(1, NW)]
        return QW(c)
    def is_real(self): return self == self.conj()
    def mod(self, p, r):
        s = 0
        rk = 1
        for a in self.c:
            if a != 0:
                s = (s + a.numerator * pow(a.denominator, -1, p) * rk) % p
            rk = rk * r % p
        return s
    def to_complex(self):
        w = complex(math.cos(math.pi / NW), math.sin(math.pi / NW))
        return sum(complex(float(a)) * w ** k for k, a in enumerate(self.c))
    def __repr__(self):
        t = [f"{a}*w^{k}" for k, a in enumerate(self.c) if a != 0]
        return " + ".join(t) if t else "0"

ONE = QW(1)
ZETA = QW.w(2)
SQRT2 = QW.w(4) - QW.w(12)
I_ = QW.w(8)

# ----------------------------------------------------------------------------
# exact matrices over Q(w)
# ----------------------------------------------------------------------------
class QMat:
    """Exact matrix over Q(w): (sum_k planes[k] w^k)/den, planes are fmpz_mat."""
    __slots__ = ("planes", "den", "m", "n")
    def __init__(self, planes, den=1, normalize=True):
        self.planes = list(planes)
        self.den = int(den)
        self.m, self.n = self.planes[0].nrows(), self.planes[0].ncols()
        if normalize: self._normalize()
    def _normalize(self):
        if self.den < 0:
            self.planes = [-P for P in self.planes]; self.den = -self.den
        g = self.den
        for P in self.planes:
            if g == 1: break
            for x in P.entries():
                g = math.gcd(g, int(x))
                if g == 1: break
        if g > 1:
            self.planes = [flint.fmpz_mat(self.m, self.n, [int(x) // g for x in P.entries()]) for P in self.planes]
            self.den //= g
    @staticmethod
    def zeros(m, n):
        return QMat([flint.fmpz_mat(m, n) for _ in range(NW)], 1, False)
    @staticmethod
    def identity(n):
        planes = [flint.fmpz_mat(n, n) for _ in range(NW)]
        planes[0] = flint.fmpz_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])
        return QMat(planes, 1, False)
    @staticmethod
    def from_entries(rows, m=None, n=None):
        """rows: list of lists of QW / Fraction / int."""
        if m is None: m = len(rows)
        if n is None: n = len(rows[0]) if m else 0
        E = [[x if isinstance(x, QW) else QW(x) for x in row] for row in rows]
        den = 1
        for row in E:
            for x in row:
                for a in x.c: den = den * a.denominator // math.gcd(den, a.denominator)
        planes = []
        for k in range(NW):
            planes.append(flint.fmpz_mat(m, n, [int(E[i][j].c[k] * den) for i in range(m) for j in range(n)]))
        return QMat(planes, den)
    def entry(self, i, j):
        return QW([Fraction(int(self.planes[k][i, j]), self.den) for k in range(NW)])
    def is_zero(self):
        return all(P.is_zero() for P in self.planes)
    def max_num(self):
        mx = 0
        for P in self.planes:
            for x in P.entries():
                v = abs(int(x))
                if v > mx: mx = v
        return mx
    def __add__(self, o):
        assert (self.m, self.n) == (o.m, o.n)
        L = self.den * o.den // math.gcd(self.den, o.den)
        a, b = L // self.den, L // o.den
        return QMat([P * a + Q * b for P, Q in zip(self.planes, o.planes)], L)
    def __neg__(self): return QMat([-P for P in self.planes], self.den, False)
    def __sub__(self, o): return self + (-o)
    def __mul__(self, o):
        """exact matrix product (256 plane products)."""
        if isinstance(o, (QW, int, Fraction)): return self.scale(o)
        assert self.n == o.m
        out = [flint.fmpz_mat(self.m, o.n) for _ in range(NW)]
        for s, P in enumerate(self.planes):
            if P.is_zero(): continue
            for t, Q in enumerate(o.planes):
                if Q.is_zero(): continue
                k = s + t
                if k < NW: out[k] += P * Q
                else:      out[k - NW] -= P * Q
        return QMat(out, self.den * o.den)
    def scale(self, q):
        q = q if isinstance(q, QW) else QW(q)
        dq = 1
        for a in q.c: dq = dq * a.denominator // math.gcd(dq, a.denominator)
        qi = [int(a * dq) for a in q.c]
        out = [flint.fmpz_mat(self.m, self.n) for _ in range(NW)]
        for s, a in enumerate(qi):
            if a == 0: continue
            for t, P in enumerate(self.planes):
                k = s + t
                if k < NW: out[k] += P * a
                else:      out[k - NW] -= P * a
        return QMat(out, self.den * dq)
    def T(self):
        return QMat([P.transpose() for P in self.planes], self.den, False)
    def mod(self, p, r):
        """evaluate at w = r in F_p -> flint.nmod_mat"""
        acc = flint.nmod_mat(self.m, self.n, p)
        rk = 1
        for P in self.planes:
            if not P.is_zero():
                acc += flint.nmod_mat(P, p) * rk
            rk = rk * r % p
        return acc * pow(self.den, -1, p)
    def to_numpy_complex(self):
        w = complex(math.cos(math.pi / NW), math.sin(math.pi / NW))
        A = np.zeros((self.m, self.n), complex)
        for k, P in enumerate(self.planes):
            if P.is_zero(): continue
            A += np.array([[int(x) for x in P.entries()]], dtype=float).reshape(self.m, self.n) * w ** k
        return A / self.den
    def to_json(self):
        return {"rows": self.m, "cols": self.n, "den": str(self.den),
                "planes": [[str(int(x)) for x in P.entries()] for P in self.planes]}
    @staticmethod
    def from_json(d):
        m, n = d["rows"], d["cols"]
        return QMat([flint.fmpz_mat(m, n, [int(x) for x in pl]) for pl in d["planes"]], int(d["den"]))

def qkron(A, B):
    """exact Kronecker product of QMats."""
    out = [flint.fmpz_mat(A.m * B.m, A.n * B.n) for _ in range(NW)]
    nzA = [(s, np.array([int(x) for x in P.entries()], dtype=object).reshape(A.m, A.n)) for s, P in enumerate(A.planes) if not P.is_zero()]
    nzB = [(t, np.array([int(x) for x in P.entries()], dtype=object).reshape(B.m, B.n)) for t, P in enumerate(B.planes) if not P.is_zero()]
    acc = [None] * NW
    for s, a in nzA:
        for t, b in nzB:
            k = s + t; sg = 1
            if k >= NW: k -= NW; sg = -1
            K = np.kron(a, b) * sg
            acc[k] = K if acc[k] is None else acc[k] + K
    for k in range(NW):
        if acc[k] is not None:
            out[k] = flint.fmpz_mat(A.m * B.m, A.n * B.n, [int(x) for x in acc[k].ravel()])
    return QMat(out, A.den * B.den)

def qblock(blocks, row_sizes, col_sizes):
    """assemble block matrix from dict {(i,j): QMat}."""
    m, n = sum(row_sizes), sum(col_sizes)
    L = 1
    for B in blocks.values(): L = L * B.den // math.gcd(L, B.den)
    acc = [np.zeros((m, n), dtype=object) for _ in range(NW)]
    ro = np.cumsum([0] + list(row_sizes)); co = np.cumsum([0] + list(col_sizes))
    for (i, j), B in blocks.items():
        if B.m == 0 or B.n == 0: continue
        f = L // B.den
        for k, P in enumerate(B.planes):
            if P.is_zero(): continue
            acc[k][ro[i]:ro[i + 1], co[j]:co[j + 1]] += np.array([int(x) * f for x in P.entries()], dtype=object).reshape(B.m, B.n)
    return QMat([flint.fmpz_mat(m, n, [int(x) for x in a.ravel()]) for a in acc], L)

# ----------------------------------------------------------------------------
# primes, embeddings, interpolation, reconstruction
# ----------------------------------------------------------------------------
def is_probable_prime(n):
    return flint.fmpz(n).is_prime()

def primes_1mod32(bits, count, start_offset=0):
    """deterministic list of primes p = 1 mod 32 just below 2^bits."""
    ps = []
    c = ((1 << bits) - 1) // 32 * 32 + 1 - 32 * start_offset
    while len(ps) < count:
        if is_probable_prime(c): ps.append(c)
        c -= 32
    return ps

def roots_x16p1(p):
    """the 16 roots of x^16+1 mod p, ordered r_j = rho^(2j+1) with rho a primitive 32nd root."""
    a = 2
    while True:
        rho = pow(a, (p - 1) // 32, p)
        if pow(rho, 16, p) == p - 1: break
        a += 1
    return [pow(rho, 2 * j + 1, p) for j in range(NW)]

def interpolate_coeffs(vals, p, roots):
    """vals[j] = sum_k a_k r_j^k (mod p), j=0..15  ->  a_k (mod p). vals: list of ints or nmod_mat."""
    inv16 = pow(16, -1, p)
    out = []
    for k in range(NW):
        acc = None
        for j, r in enumerate(roots):
            c = pow(pow(r, k, p), -1, p)          # r_j^{-k}
            term = vals[j] * c
            acc = term if acc is None else acc + term
        out.append(acc * inv16)
    return out

def ratrecon(a, M):
    """rational reconstruction of a mod M with |num|,den <= sqrt(M/2); None if fails."""
    a %= M
    bound = math.isqrt(M // 2)
    r0, r1 = M, a
    s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound: return None
    if math.gcd(r1, abs(s1)) != 1: return None
    return Fraction(r1, s1)

def crt_pair(a1, m1, a2, m2):
    t = ((a2 - a1) * pow(m1, -1, m2)) % m2
    return a1 + m1 * t, m1 * m2

def reconstruct_qmat(coeff_by_prime):
    """coeff_by_prime: list of (p, [16 nmod_mat]) -> QMat or None (if reconstruction fails)."""
    p0, planes0 = coeff_by_prime[0]
    m, n = planes0[0].nrows(), planes0[0].ncols()
    # residues as python ints
    res = [[[int(x) for x in P.entries()] for P in planes] for (p, planes) in coeff_by_prime]
    mods = [p for (p, _) in coeff_by_prime]
    M = 1
    for p in mods: M *= p
    fr_planes = []
    den = 1
    for k in range(NW):
        vals = []
        for e in range(m * n):
            a, mm = res[0][k][e], mods[0]
            for t in range(1, len(mods)):
                a, mm = crt_pair(a, mm, res[t][k][e], mods[t])
            if a == 0:
                vals.append(Fraction(0)); continue
            f = ratrecon(a, M)
            if f is None: return None
            vals.append(f)
            den = den * f.denominator // math.gcd(den, f.denominator)
        fr_planes.append(vals)
    planes = [flint.fmpz_mat(m, n, [int(v * den) for v in vals]) for vals in fr_planes]
    return QMat(planes, den)

# ----------------------------------------------------------------------------
# modular linear algebra helpers (python-flint nmod_mat)
# ----------------------------------------------------------------------------
def nm_zeros(m, n, p): return flint.nmod_mat(m, n, p)
def nm_eye(n, p): return flint.nmod_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)], p)

def nm_kron(A, B, p):
    a = np.array([int(x) for x in A.entries()], dtype=object).reshape(A.nrows(), A.ncols()) if A.nrows()*A.ncols() else np.zeros((A.nrows(), A.ncols()), dtype=object)
    b = np.array([int(x) for x in B.entries()], dtype=object).reshape(B.nrows(), B.ncols()) if B.nrows()*B.ncols() else np.zeros((B.nrows(), B.ncols()), dtype=object)
    K = np.kron(a, b) if a.size and b.size else np.zeros((A.nrows() * B.nrows(), A.ncols() * B.ncols()), dtype=object)
    return flint.nmod_mat(K.shape[0], K.shape[1], [int(x) % p for x in K.ravel()], p)

def nm_to_np(A):
    m, n = A.nrows(), A.ncols()
    if m * n == 0: return np.zeros((m, n), dtype=np.int64)
    return np.array([int(x) for x in A.entries()], dtype=np.int64).reshape(m, n)

def np_to_nm(a, p):
    a = np.asarray(a)
    return flint.nmod_mat(a.shape[0], a.shape[1], [int(x) % p for x in a.ravel()], p)
