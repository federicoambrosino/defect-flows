"""
cyclo.py -- exact and modular arithmetic over a cyclotomic field K_n = Q(w), w = exp(2 pi i / n).

Generalises arith.py (which is the case n = 32, Phi_32 = x^16 + 1) to any n with phi(n) = 16; the
tricritical Ising computations use n = 40, Phi_40 = x^16 - x^12 + x^8 - x^4 + 1.

* Field(n)        : the cyclotomic polynomial, the reduction of w^k to the basis w^0..w^15, primes
                    p = 1 mod n (where Phi_n splits), its roots mod p and the interpolation matrices.
* FElem           : an element of K_n (16 rational coefficients).
* FMat            : an exact matrix over K_n, (sum_k N_k w^k)/D with integer coefficient planes N_k.
"""
from fractions import Fraction
import math, cmath
import numpy as np
import flint


def _cyclotomic(n):
    """integer coefficients (low to high) of the n-th cyclotomic polynomial"""
    x = flint.fmpz_poly([0, 1])
    return [int(c) for c in flint.fmpz_poly.cyclotomic(n).coeffs()]

def _max_modulus_bits():
    try:
        flint.nmod_mat(1, 1, [1], (1 << 61) - 1)
        return 62
    except (OverflowError, ValueError):
        return 31

MODULUS_BITS = _max_modulus_bits()

class Field:
    def __init__(self, n):
        self.n = n
        self.poly = _cyclotomic(n)
        self.D = D = len(self.poly) - 1
        # w^k reduced, for 0 <= k < n
        self.red = []
        v = [0] * D; v[0] = 1
        for k in range(n):
            self.red.append(tuple(v))
            # multiply by w: shift, then reduce w^16 = -(sum_{j<16} poly[j] w^j)  (poly monic)
            top = v[D - 1]
            v = [0] + v[:D - 1]
            if top:
                for j in range(D): v[j] -= top * self.poly[j]
        self.C = max(sum(abs(self.red[(s + t) % n][j]) for s in range(D) for t in range(D)) for j in range(D))
        self.value = cmath.exp(2j * math.pi / n)
        self._primes = {}
        self._roots = {}
        self._vinv = {}
    # ------------------------------------------------------------------ elements
    def w(self, k):
        return FElem(self, [Fraction(x) for x in self.red[k % self.n]])
    def one(self): return self.w(0)
    def zero(self): return FElem(self, [Fraction(0)] * self.D)
    def const(self, q): return FElem(self, [Fraction(q)] + [Fraction(0)] * (self.D - 1))
    # ------------------------------------------------------------------ primes and roots
    def primes(self, kind):
        """'search' / 'verify' / 'small' lists of primes p = 1 mod n"""
        if kind not in self._primes:
            bits = {"search": MODULUS_BITS, "verify": MODULUS_BITS, "small": 21}[kind]
            count = {"search": 6 if bits >= 62 else 12, "verify": 40 if bits >= 62 else 80, "small": 12}[kind]
            offset = 1000 if kind == "verify" else 0
            ps = []
            c = ((1 << bits) - 1) // self.n * self.n + 1 - self.n * offset
            while len(ps) < count:
                if flint.fmpz(c).is_prime(): ps.append(c)
                c -= self.n
            self._primes[kind] = ps
        return self._primes[kind]
    def roots(self, p):
        """the 16 roots of Phi_n mod p: rho^j, gcd(j, n) = 1, rho a primitive n-th root"""
        if p not in self._roots:
            a = 2
            while True:
                rho = pow(a, (p - 1) // self.n, p)
                if all(pow(rho, self.n // q, p) != 1 for q in _prime_factors(self.n)): break
                a += 1
            rs = [pow(rho, j, p) for j in range(1, self.n) if math.gcd(j, self.n) == 1]
            assert len(rs) == self.D
            self._roots[p] = rs
        return self._roots[p]
    def vinv(self, p):
        """inverse Vandermonde matrix: coefficients = Vinv . values"""
        if p not in self._vinv:
            D = self.D
            rs = self.roots(p)
            V = flint.nmod_mat(D, D, [pow(r, k, p) for r in rs for k in range(D)], p)
            Vi = V.inv()
            self._vinv[p] = [[int(Vi[k, j]) for j in range(D)] for k in range(D)]
        return self._vinv[p]
    def interpolate(self, vals, p):
        """vals[j] = sum_k a_k r_j^k  (ints or nmod_mat)  ->  [a_k]"""
        Vi = self.vinv(p)
        D = self.D
        out = []
        for k in range(D):
            acc = None
            for j in range(D):
                c = Vi[k][j]
                if c == 0: continue
                term = vals[j] * c
                acc = term if acc is None else acc + term
            out.append(acc)
        return out

def _prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: out.append(n)
    return out

# ----------------------------------------------------------------------------
class FElem:
    __slots__ = ("F", "c")
    def __init__(self, F, c):
        self.F = F
        self.c = [Fraction(x) for x in c]
    def _coerce(self, o):
        if isinstance(o, FElem): return o
        return self.F.const(o)
    def __add__(self, o):
        o = self._coerce(o); return FElem(self.F, [a + b for a, b in zip(self.c, o.c)])
    __radd__ = __add__
    def __neg__(self): return FElem(self.F, [-a for a in self.c])
    def __sub__(self, o): return self + (-self._coerce(o))
    def __rsub__(self, o): return self._coerce(o) - self
    def __mul__(self, o):
        o = self._coerce(o)
        D = self.F.D
        acc = [Fraction(0)] * (2 * D - 1)
        for i, a in enumerate(self.c):
            if a == 0: continue
            for j, b in enumerate(o.c):
                if b: acc[i + j] += a * b
        out = [Fraction(0)] * D
        for k, a in enumerate(acc):
            if a == 0: continue
            for j, r in enumerate(self.F.red[k]):
                if r: out[j] += a * r
        return FElem(self.F, out)
    __rmul__ = __mul__
    def mulmat(self):
        D = self.F.D
        cols = [(self * self.F.w(j)).c for j in range(D)]
        return [[cols[j][i] for j in range(D)] for i in range(D)]
    def inv(self):
        D = self.F.D
        M = flint.fmpq_mat(D, D, [flint.fmpq(x.numerator, x.denominator) for row in self.mulmat() for x in row])
        s = M.solve(flint.fmpq_mat(D, 1, [1] + [0] * (D - 1)))
        return FElem(self.F, [Fraction(int(s[i, 0].p), int(s[i, 0].q)) for i in range(D)])
    def __truediv__(self, o): return self * self._coerce(o).inv()
    def __eq__(self, o):
        o = self._coerce(o); return self.c == o.c
    def is_zero(self): return all(x == 0 for x in self.c)
    def mod(self, p, r):
        s, rk = 0, 1
        for a in self.c:
            if a: s = (s + a.numerator * pow(a.denominator, -1, p) * rk) % p
            rk = rk * r % p
        return s
    def to_complex(self):
        return sum(complex(float(a)) * self.F.value ** k for k, a in enumerate(self.c))
    def __repr__(self):
        t = [f"{a}*w^{k}" for k, a in enumerate(self.c) if a]
        return " + ".join(t) if t else "0"

# ----------------------------------------------------------------------------
class FMat:
    __slots__ = ("F", "planes", "den", "m", "n")
    def __init__(self, F, planes, den=1, normalize=True):
        self.F = F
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
    def zeros(F, m, n):
        return FMat(F, [flint.fmpz_mat(m, n) for _ in range(F.D)], 1, False)
    @staticmethod
    def identity(F, n):
        planes = [flint.fmpz_mat(n, n) for _ in range(F.D)]
        planes[0] = flint.fmpz_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])
        return FMat(F, planes, 1, False)
    @staticmethod
    def from_entries(F, rows):
        m = len(rows); n = len(rows[0]) if m else 0
        E = [[x if isinstance(x, FElem) else F.const(x) for x in row] for row in rows]
        den = 1
        for row in E:
            for x in row:
                for a in x.c: den = den * a.denominator // math.gcd(den, a.denominator)
        planes = [flint.fmpz_mat(m, n, [int(E[i][j].c[k] * den) for i in range(m) for j in range(n)]) for k in range(F.D)]
        return FMat(F, planes, den)
    def entry(self, i, j):
        return FElem(self.F, [Fraction(int(self.planes[k][i, j]), self.den) for k in range(self.F.D)])
    def is_zero(self): return all(P.is_zero() for P in self.planes)
    def max_num(self):
        mx = 0
        for P in self.planes:
            for x in P.entries():
                v = abs(int(x))
                if v > mx: mx = v
        return mx
    def __add__(self, o):
        L = self.den * o.den // math.gcd(self.den, o.den)
        a, b = L // self.den, L // o.den
        return FMat(self.F, [P * a + Q * b for P, Q in zip(self.planes, o.planes)], L)
    def __neg__(self): return FMat(self.F, [-P for P in self.planes], self.den, False)
    def __sub__(self, o): return self + (-o)
    def __mul__(self, o):
        if not isinstance(o, FMat): return self.scale(o)
        assert self.n == o.m
        red = self.F.red
        out = [flint.fmpz_mat(self.m, o.n) for _ in range(self.F.D)]
        for s, P in enumerate(self.planes):
            if P.is_zero(): continue
            for t, Q in enumerate(o.planes):
                if Q.is_zero(): continue
                PQ = P * Q
                for j, c in enumerate(red[s + t]):
                    if c: out[j] += PQ * c
        return FMat(self.F, out, self.den * o.den)
    def scale(self, q):
        q = q if isinstance(q, FElem) else self.F.const(q)
        dq = 1
        for a in q.c: dq = dq * a.denominator // math.gcd(dq, a.denominator)
        qi = [int(a * dq) for a in q.c]
        red = self.F.red
        out = [flint.fmpz_mat(self.m, self.n) for _ in range(self.F.D)]
        for s, a in enumerate(qi):
            if a == 0: continue
            for t, P in enumerate(self.planes):
                if P.is_zero(): continue
                for j, c in enumerate(red[s + t]):
                    if c: out[j] += P * (a * c)
        return FMat(self.F, out, self.den * dq)
    def T(self):
        return FMat(self.F, [P.transpose() for P in self.planes], self.den, False)
    def mod(self, p, r):
        acc = flint.nmod_mat(self.m, self.n, p)
        rk = 1
        for P in self.planes:
            if not P.is_zero(): acc += flint.nmod_mat(P, p) * rk
            rk = rk * r % p
        return acc * pow(self.den, -1, p)
    def to_numpy_complex(self):
        A = np.zeros((self.m, self.n), complex)
        for k, P in enumerate(self.planes):
            if P.is_zero(): continue
            A += np.array([int(x) for x in P.entries()], dtype=float).reshape(self.m, self.n) * self.F.value ** k
        return A / self.den
    def to_json(self):
        return {"rows": self.m, "cols": self.n, "den": str(self.den), "n": self.F.n,
                "planes": [[str(int(x)) for x in P.entries()] for P in self.planes]}

def fkron(A, B):
    F = A.F
    red = F.red
    nzA = [(s, np.array([int(x) for x in P.entries()], dtype=object).reshape(A.m, A.n)) for s, P in enumerate(A.planes) if not P.is_zero()]
    nzB = [(t, np.array([int(x) for x in P.entries()], dtype=object).reshape(B.m, B.n)) for t, P in enumerate(B.planes) if not P.is_zero()]
    D = F.D
    acc = [None] * D
    for s, a in nzA:
        for t, b in nzB:
            K = np.kron(a, b)
            for j, c in enumerate(red[s + t]):
                if c:
                    acc[j] = K * c if acc[j] is None else acc[j] + K * c
    out = [flint.fmpz_mat(A.m * B.m, A.n * B.n, [int(x) for x in acc[k].ravel()]) if acc[k] is not None
           else flint.fmpz_mat(A.m * B.m, A.n * B.n) for k in range(D)]
    return FMat(F, out, A.den * B.den)

def fblock(F, blocks, row_sizes, col_sizes):
    m, n = sum(row_sizes), sum(col_sizes)
    L = 1
    for B in blocks.values(): L = L * B.den // math.gcd(L, B.den)
    D = F.D
    acc = [np.zeros((m, n), dtype=object) for _ in range(D)]
    ro = np.cumsum([0] + list(row_sizes)); co = np.cumsum([0] + list(col_sizes))
    for (i, j), B in blocks.items():
        if B.m == 0 or B.n == 0: continue
        f = L // B.den
        for k, P in enumerate(B.planes):
            if P.is_zero(): continue
            acc[k][ro[i]:ro[i + 1], co[j]:co[j + 1]] += np.array([int(x) * f for x in P.entries()], dtype=object).reshape(B.m, B.n)
    return FMat(F, [flint.fmpz_mat(m, n, [int(x) for x in a.ravel()]) for a in acc], L)

# ----------------------------------------------------------------------------
def ratrecon(a, M):
    a %= M
    bound = math.isqrt(M // 2)
    r0, r1, s0, s1 = M, a, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound or math.gcd(r1, abs(s1)) != 1: return None
    return Fraction(r1, s1)

def reconstruct(F, coeff_by_prime):
    """coeff_by_prime: list of (p, [16 nmod_mat]) -> FMat or None"""
    p0, planes0 = coeff_by_prime[0]
    m, n = planes0[0].nrows(), planes0[0].ncols()
    res = [[[int(x) for x in P.entries()] for P in planes] for (p, planes) in coeff_by_prime]
    mods = [p for (p, _) in coeff_by_prime]
    M = math.prod(mods)
    fr, den = [], 1
    D = F.D
    for k in range(D):
        vals = []
        for e in range(m * n):
            a, mm = res[0][k][e], mods[0]
            for t in range(1, len(mods)):
                tt = ((res[t][k][e] - a) * pow(mm, -1, mods[t])) % mods[t]
                a, mm = a + mm * tt, mm * mods[t]
            if a == 0:
                vals.append(Fraction(0)); continue
            f = ratrecon(a, M)
            if f is None: return None
            vals.append(f)
            den = den * f.denominator // math.gcd(den, f.denominator)
        fr.append(vals)
    return FMat(F, [flint.fmpz_mat(m, n, [int(v * den) for v in vals]) for vals in fr], den)

FIELDS = {}
def field(n):
    if n not in FIELDS: FIELDS[n] = Field(n)
    return FIELDS[n]
