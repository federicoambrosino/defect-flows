"""
recon.py -- reconstruction of rational functions of A from values modulo primes.

values(p, a) -> flat list of ints (same layout for every point).  For each prime we interpolate at N points,
recover num/den (den monic) by rational reconstruction (half extended Euclid), check at extra points, and
finally lift the coefficients to Q by CRT + rational number reconstruction across primes.
"""
import math, random
import flint
from .gen import RF
from .cyclo import MODULUS_BITS          # 62 natively, 31 where flint has 32-bit words (WebAssembly)

def _ratrecon_int(a, M):
    a %= M
    bound = math.isqrt(M // 2)
    r0, r1, s0, s1 = M, a, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound or math.gcd(r1, abs(s1)) != 1: return None
    if s1 < 0: r1, s1 = -r1, -s1
    return flint.fmpq(r1, s1)

def _poly_ratrecon(f, Mpoly, N, p):
    """find n/d with f = n/d mod Mpoly, deg n + deg d < N, minimal degree d (Euclid)"""
    r0, r1 = Mpoly, f
    t0, t1 = flint.nmod_poly([0], p), flint.nmod_poly([1], p)
    best = None
    while True:
        if r1.degree() < 0:
            break
        if r1.degree() + t1.degree() < N - 4 and r1.degree() < (N + 1) // 2:
            best = (r1, t1); break
        q, r = divmod(r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, t0 - q * t1
    if best is None: return None
    n, d = best
    if d.degree() < 0 or d(0) == 0 and d.degree() < 0: return None
    lc = int(d.coeffs()[-1]); inv = pow(lc, -1, p)
    return n * inv, d * inv

def reconstruct_mod(values, p, N, seed=0):
    """returns list of (num, den) nmod_polys for each entry, or None if unstable"""
    rng = random.Random(seed + p % 1000)
    pts = []
    while len(pts) < N + 6:
        a = rng.randrange(2, p - 1)
        if a not in pts: pts.append(a)
    vals = []
    good = []
    for a in pts:
        try:
            vals.append(values(p, a)); good.append(a)
        except ZeroDivisionError:
            continue
        if len(good) == N + 6: break
    pts = good
    E = len(vals[0])
    main, chk = pts[:N], pts[N:]
    # interpolation: V c = y  (Vandermonde)
    V = flint.nmod_mat(N, N, [pow(a, k, p) for a in main for k in range(N)], p)
    Y = flint.nmod_mat(N, E, [vals[i][e] for i in range(N) for e in range(E)], p)
    C = V.solve(Y)
    x = flint.nmod_poly([0, 1], p)
    Mpoly = flint.nmod_poly([1], p)
    for a in main: Mpoly = Mpoly * (x - a)
    out = []
    for e in range(E):
        f = flint.nmod_poly([int(C[k, e]) for k in range(N)], p)
        if f.degree() < 0:
            out.append((flint.nmod_poly([0], p), flint.nmod_poly([1], p))); continue
        rr = _poly_ratrecon(f, Mpoly, N, p)
        if rr is None: return None
        n, d = rr
        for j, a in enumerate(chk):
            dv = int(d(a))
            if dv == 0 or (int(n(a)) - vals[N + j][e] * dv) % p: return None
        out.append((n, d))
    return out

def lift(per_prime):
    """per_prime: list of (p, [(num, den)]) -> list of RF over Q, or None if not yet stable"""
    ps = [p for p, _ in per_prime]
    M = math.prod(ps)
    E = len(per_prime[0][1])
    res = []
    for e in range(E):
        polys = []
        for part in (0, 1):
            degs = {per[e][part].degree() for _, per in per_prime}
            if len(degs) != 1: return None
            deg = degs.pop()
            coeffs = []
            for k in range(deg + 1):
                a, mm = 0, 1
                for p, per in per_prime:
                    c = int(per[e][part].coeffs()[k]) if k < len(per[e][part].coeffs()) else 0
                    t = ((c - a) * pow(mm, -1, p)) % p
                    a, mm = a + mm * t, mm * p
                q = _ratrecon_int(a, M) if a else flint.fmpq(0)
                if q is None: return None
                coeffs.append(q)
            polys.append(flint.fmpq_poly(coeffs) if coeffs else flint.fmpq_poly([0]))
        res.append(RF(polys[0], polys[1]))
    return res

PRIMES = []
def primes(k):
    c = PRIMES[-1] - 2 if PRIMES else (1 << (MODULUS_BITS - 1)) - 1
    while len(PRIMES) < k:
        if flint.fmpz(c).is_prime(): PRIMES.append(c)
        c -= 2
    return PRIMES[:k]

def reconstruct(values, N0=24, maxN=400, max_primes=None):
    if max_primes is None: max_primes = 8 if MODULUS_BITS > 32 else 18
    """adaptive: increase N until reconstruction is stable mod p; then add primes until the lift is stable"""
    N = N0
    while True:
        r = reconstruct_mod(values, primes(1)[0], N)
        if r is not None: break
        N = int(N * 1.6) + 4
        if N > maxN: raise RuntimeError("degree too large")
    per = [(primes(1)[0], r)]
    prev = None
    for k in range(2, max_primes + 1):
        p = primes(k)[-1]
        r = reconstruct_mod(values, p, N)
        if r is None: raise RuntimeError("unstable at second prime")
        per.append((p, r))
        cur = lift(per)
        if cur is not None and prev is not None and all((x - y).is_zero() for x, y in zip(cur, prev)):
            return cur, N
        prev = cur
    raise RuntimeError("lift did not stabilise")
