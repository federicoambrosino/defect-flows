"""Exact Laurent regressions for the two parity belts, independent of the claim solvers."""
import math
import pytest
from flint import fmpz_mpoly_ctx
E = [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8)]

def nbr(n, a):
    return sorted((b for i, j in E if j <= n for b, c in ((i, j), (j, i)) if c == a))
P = {a: int(a in (2, 3, 5, 7)) for a in range(1, 9)}

class L:
    """Laurent polynomials represented as numerator over a monomial denominator."""

    def __init__(self, x, e=None):
        self.p = x
        self.e = e if e is not None else (0,) * x.context().nvars()

    def __mul__(self, b):
        if isinstance(b, int):
            return L(self.p * b, self.e)
        return L(self.p * b.p, tuple((i + j for i, j in zip(self.e, b.e))))
    __rmul__ = __mul__

    def scaled(self, v):
        return self.p * self.p.context().term(exp_vec=tuple((i - j for i, j in zip(v, self.e))))

    def __add__(self, b):
        v = tuple(map(max, self.e, b.e))
        return L(self.scaled(v) + b.scaled(v), v)

    def __eq__(self, b):
        v = tuple(map(max, self.e, b.e))
        return self.scaled(v) == b.scaled(v)

    def __truediv__(self, b):

        def extract(A):
            d = A.p.term_content().monoms()[0]
            return (A.p / A.p.context().term(exp_vec=d), tuple((x - y for x, y in zip(A.e, d))))
        a0, v = extract(self)
        b0, w = extract(b)
        z, r = divmod(a0, b0)
        assert not r and z * b0 == a0
        return L(z, tuple((i - j for i, j in zip(v, w))))

def solve(n, twist, graph, parity, period):
    R = fmpz_mpoly_ctx.get([f't{k}' for k in range(1, n + 1)], 'degrevlex')
    one = L(R.constant(1))
    y = {(a, parity[a]): L(x) for a, x in enumerate(R.gens(), 1)}
    for u in range(1, period + 1):
        for a in range(1, n + 1):
            if (a, u - 1) in y:
                t = math.prod((y[b, u] for b in graph(a)), start=one)
                y[a, u + 1] = (one * twist(a) + t) / y[a, u - 1]
    return (y, one)

@pytest.mark.parametrize("n,J", [(8, 1), (7, 1), (7, -1)])
def test_laurent_specialisation(n, J):
    period = 32 if n == 8 else 20
    tw = lambda a: J if n == 7 and a in (2, 5, 7) else 1
    y, one = solve(n, tw, lambda a: nbr(n, a), P, period)
    for a in range(1, n + 1):
        assert y[a, period + P[a]] == y[a, P[a]] * tw(a)

    def T(a, u):
        k, u = divmod(u, period)
        return y[a, u] * (tw(a) if k % 2 else 1)
    if n == 8:
        x = lambda u: T(8, u)
        for u in range(0, 32, 2):
            assert x(u + 6) * x(u - 6) == x(u + 16) + T(1, u)
            assert x(u + 10) * x(u - 10) == x(u) + T(1, u + 16)
            for s in (1, -1):
                assert x(u) * T(1, u + s * 18) == T(1, u + s * 12) + T(7, u - s * 9)
            assert x(u - 12) * x(u) * x(u + 12) + x(u + 16) + one == x(u - 12) * x(u - 10) + x(u + 10) * x(u + 12) + x(u - 6) * x(u + 6)
            assert x(u + 6) * T(1, u - 2) == x(u - 8) + T(2, u + 1)
    else:
        for u in range(0, 20, 2):
            d = lambda k: T(1, u + 2 * k)
            assert d(-2) * d(2) == d(5) + T(6, u)
            assert d(-4) * d(-2) * d(2) * d(4) + d(-4) + d(4) + d(-1) * d(1) + J * (d(-2) * d(-1) + d(1) * d(2)) == J * one + J * d(-1) * d(1) * d(5) + d(-2) * d(-1) * d(4) + d(-4) * d(1) * d(2) + d(-4) * d(4) * d(5)
