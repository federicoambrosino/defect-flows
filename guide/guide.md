## Defects, couplings and the field Q(w)

A defect is a `Rep`: three multiplicity spaces and four arrows $h_{1\sigma},h_{\sigma1},h_{\sigma\epsilon},h_{\epsilon\sigma}$, stored as exact matrices over $K=\mathbb Q(w)$, $w=\zeta^{1/2}=e^{i\pi/16}$. `fundamental()` is $\mathcal D_{1+\sigma}(\lambda)$ at the reference coupling $\lambda=1$, in the gauge $h_{1\sigma}=1$. The rotation $\lambda\to\zeta^{u/2}\lambda$, i.e. $T(u)$, is `shift(u)`: it multiplies the arrows into $\sigma$ by $w^u$. The loops $t_1=h_{\sigma1}h_{1\sigma}$ and $t_\epsilon=h_{\sigma\epsilon}h_{\epsilon\sigma}$ on $V_\sigma$ carry all gauge-invariant information. Use `show(...)` to render objects; strings passed to it are LaTeX.

```python
from e8defects.quiver import fundamental
X = fundamental()                 # D_{1+sigma}(lambda) at lambda = 1
show(X)                           # dimension vector, basis, arrows
X3 = X.shift(3)                   # T(3) = D_{1+sigma}(zeta^{3/2} lambda)
t1, te = X3.loops_sigma()
show(r"t_1(T(3)) = ", t1, r",\qquad t_\epsilon(T(3)) = ", te)
```

Elements of $K$ are `QW` objects: 16 rational coefficients in the basis $w^0,\dots,w^{15}$, with $w^{16}=-1$. `print` shows the coefficients, `show` the readable form in the basis $\cos\frac{j\pi}{16}$ of the real subfield, times a phase $\zeta^{k/2}$.

```python
from fractions import Fraction
from e8defects.arith import QW, SQRT2, ZETA
w = QW.w
a = w(3) - w(11)
print(a)                                          # coefficients
show(r"w^3-w^{11} = ", a)                         # = sqrt2 zeta^{-1/2}
c = (w(1) + w(-1)) * Fraction(1, 2)               # cos(pi/16)
show(r"\cos\tfrac{\pi}{16}\cdot\sqrt2 = ", c * SQRT2)
print("is real:", c.is_real(), "  inverse exists:", (c * c.inv()) == QW(1))
```

## Fusion

`fuse(A, B)` is the representation of $\mathcal D_A\mathcal D_B$, eq. \eqref{fusion_couplings} in the unitary gauge. Its spaces are $V_u=\bigoplus_{(c,d):N_{cd}^u=1}V'_c\otimes V''_d$, with the product basis shown as labels $x\otimes y$. Below: $\mathcal D_{1+\sigma}(\zeta^{1/2}\lambda)\mathcal D_{1+\sigma}(\zeta^{-1/2}\lambda)$, the left-hand side of (c7).

```python
from e8defects.quiver import fundamental, fuse, channels_latex
X = fundamental()
Z = fuse(X.shift(+1), X.shift(-1))
print("dimension vector:", Z.dims)
show(r"\quad ".join(channels_latex(Z).values()))
show(Z)
```

Couplings can also be any element of $K$, e.g. rational values of $\lambda,\mu$; this is how the fusion formula of the appendix is checked.

```python
from e8defects.arith import QW
from fractions import Fraction
Zlm = fuse(fundamental(QW(Fraction(3, 7))), fundamental(QW(-2)))
show(r"f_{\sigma 1} = ", Zlm.h[(1, 0)], r"\qquad (\lambda,\mu)=(\tfrac37,-2)")
```

## Exact sequences: how a new defect is built

`find_ses(S, Z)` finds the embedding $\phi:S\to Z$, builds the quotient and certifies the exact sequence $0\to S\to Z\to Q\to0$. Here is (c7) step by step. $\mathrm{Hom}(\mathbf 1,Z)$ modulo a prime is an upper bound on the exact dimension; the certified $\phi$ shows it is exactly 1.

```python
from e8defects.quiver import fundamental, fuse, unit
from e8defects.morphisms import find_ses, hom_dim
X = fundamental()
Z = fuse(X.shift(+1), X.shift(-1))
print("dim Hom(1, Z) mod p =", hom_dim(unit(), Z))
ses = find_ses(unit(), Z, "c7")
show(r"\phi_1 = ", ses.phi[0])
print("pivot rows of phi:", ses.piv, "   complement (basis of Q) at V_1:", ses.complement(0))
show(r"q_1 = ", ses.q[0])
print(ses.identities, "exact identities certified,", ses.nprimes, "search prime(s)")
show(ses.Q)
```

The quotient is written in the basis $[e_j]$ of complement coordinates, $q_v=E_\kappa-E_\kappa\phi_vL_vE_\pi$, $Q_{ts}=q_tZ_{ts}P_s$. The five certified identities are: $\phi$ and $q$ intertwine, $q\phi=0$, $L E_\pi\phi=1$ (injective), $qP=1$ (surjective). The same for (c4), with the defects built by the constructing relations:

```python
from e8defects.claims import Context
from e8defects.quiver import fuse
from e8defects.morphisms import find_ses
from e8defects.arith import QW
ctx = Context()
ctx.require(5, 6)                                   # builds X7, X6, X5 by (c7), (c6), (c5)
X, T5, T6 = ctx.X, ctx.T[5], ctx.T[6]
Z = fuse(X.shift(+4), T5.shift(-1))                 # D(zeta^2 lambda) D_{4+6s+5e}(zeta^{-1/2} lambda)
S = T6.shift(-2)                                    # D_{2+3s+3e}(zeta^{-1} lambda)
ses = find_ses(S, Z, "c4")
print("Z:", Z.dims, "  S:", S.dims, "  Q:", ses.Q.dims)
print("pivots:", ses.piv)
show(r"\phi_1 = ", ses.phi[0])
t1, te = ses.Q.loops_sigma()
show(r"\mathrm{tr}\,t_1(X_4) = ", sum((t1.entry(i, i) for i in range(t1.m)), QW(0)))
```

## Isomorphisms

`find_iso(A, B)` (dense linear algebra) and `find_iso_cyclic(A, B)` (the cyclic-vector method) find and certify an isomorphism; `find_isomorphism` picks one by size. Invertibility is proved by a non-zero determinant modulo a prime. Here: the T-system at node 6, $T_6(u+1)T_6(u-1)=1+T_5(u)T_7(u)$, with a 72-dimensional quotient.

```python
from e8defects.claims import Context
from e8defects.quiver import fuse, unit
from e8defects.morphisms import find_ses, find_isomorphism
ctx = Context(); ctx.require(5, 6, 7)
T = ctx.T
B = fuse(T[6].shift(+1), T[6].shift(-1))
ses = find_ses(unit(), B, "node 6")
C = fuse(T[5], T[7])
iso, method = find_isomorphism(C, ses.Q, "node 6")
print("B:", B.dims, " Q:", ses.Q.dims, " T5 T7:", C.dims, " method:", method)
print("entries of the isomorphism at V_1:", iso[0].m, "x", iso[0].n, ", denominator", iso[0].den)
```

The cyclic-vector method never sets up the $\sum_v n_v^2$ unknowns of the dense system: a morphism is fixed by its values on generators, $\phi_v=Y_v(b)W_v^{-1}$, and the constraints are linear in those values.

## Certification of identities

Every identity is proved by `verify_identity(terms)`, for $E=\sum_i s_i\prod_jM_{ij}$. With $L$ the common denominator, the coefficients of $LE\in\mathbb Z[w]$ are bounded by $B$, and $LE$ is checked modulo independent primes at all 16 roots of $x^{16}+1$ until their product exceeds $2B$. Vanishing at the 16 roots is vanishing of every coefficient modulo $p$, by $\mathbb F_p[x]/(x^{16}+1)\cong\mathbb F_p^{16}$.

```python
from e8defects.quiver import fundamental, fuse, unit
from e8defects.morphisms import find_ses, verify_identity, identity_bound
X = fundamental(); Z = fuse(X.shift(+1), X.shift(-1))
ses = find_ses(unit(), Z, "c7")
terms = [(1, [Z.h[(1, 0)], ses.phi[0]])]            # h_{sigma 1} phi_1 = 0: phi is a morphism from the unit
L, B, _ = identity_bound(terms)
print("L =", L, "  B =", B)
print("proved with", verify_identity(terms, "h phi = 0"), "prime(s)")
try:
    verify_identity([(1, [Z.h[(0, 1)]])], "h_{1 sigma} = 0")   # false: raises
except AssertionError as e:
    print("false identity detected:", e)
```

## Upper bounds and irreducibility

Ranks can only drop under reduction modulo $p$, so a Hom dimension computed modulo $p$ is an upper bound on the exact one. `hom_dim(X, X) == 1` therefore proves $\mathrm{End}(X)=\mathbb C$. `irreducible(Z)` certifies that $Z$ has no proper sub-defect: the loops $t_1,t_\epsilon$ generate all of $\mathrm{End}(V_\sigma)$, and the arrows at $\sigma$ are surjective/injective. At $\Delta=2$ the loop algebra is full but $h_{\sigma1}$ has a kernel: that kernel is the embedded $\mathcal D_1$ of (c7). At $\Delta=12$ the loops leave an invariant line, the $\mathcal D_{1+\sigma}(-\lambda)$ of (c1).

```python
from e8defects.claims import Context
from e8defects.quiver import fuse
from e8defects.morphisms import hom_dim, irreducible
ctx = Context(); ctx.require(4)
X = ctx.X
print("dim End(X4) <=", hom_dim(ctx.T[4], ctx.T[4]))
for delta in [5, 2, 12]:
    irr, info = irreducible(fuse(X.shift(delta), X))
    print(f"T8({delta}) T8(0): irreducible = {irr}; loop algebra dim {info['alg_dim']} of {info['n_sigma']**2}; "
          f"arrows at sigma surjective/injective: {info.get('arrows_ok')}")
```

## The explorer from code

`decompose(ctx, a, b, Delta)` decomposes $T_a(\Delta)T_b(0)$: irreducibility certificate, search of sub-defects and quotients, certification, identification of the terms, and the bound-state reading. `scan` runs over all $\Delta$.

```python
from e8defects.claims import Context
from e8defects.explore import decompose
ctx = Context()
r = decompose(ctx, 8, 1, 8)
show(r["statement"])
show(r["tstatement"])
for t in r["reading"]:
    print(t["mass"], "at U =", t["U"])
```

## The algebraic route

The T-system from the cubic relation: build the polynomials $T_a$ in $y_k=x(2k)$, the ideal of the 16 shifted cubics, its Gröbner basis, and reduce $n_a$.

```python
import flint
from e8defects.claims import _ring, _polys, _cubic
R, x = _ring()                                     # Q[y0..y15], x(u) = y_{u/2 mod 16}
T = _polys(x)                                      # T_a(u) from the constructing relations
G, done = flint.fmpz_mpoly_vec([_cubic(x, 2 * k) for k in range(16)], R).buchberger_naive(limits=(2000, 200000, 4000))
G = G.autoreduction()
print("Groebner basis:", len(G), "elements")
n3 = T[3](1) * T[3](-1) - 1 - T[1](0) * T[4](0)        # node 3 lives at odd u
print("n_3 reduces to", n3.reduction_primitive_part(G))
n4 = T[4](2) * T[4](0) - 1 - T[2](1) * T[3](1) * T[5](1)
g = x(-2) ** 2 + x(-2) + 1
print("n_4 in I:", n4.reduction_primitive_part(G) == 0, "   g n_4 in I:", (g * n4).reduction_primitive_part(G) == 0)
```

## Working with the repository

Natively, `run_all.py` runs every statement and `build_site.py` writes this page. The 928-dimensional node-4 check runs only natively.

```bash
pip install -r requirements.txt pytest
python run_all.py --model e8               # the checks of this page except node 4, about 2 minutes
python run_all.py --model e8 --node4       # with node 4, about 10 minutes
python run_all.py --node4 --record         # every page, about 15 minutes; stores the outputs in recorded/
python build_site.py                       # rebuild the website from the recorded outputs
python -m pytest tests                     # the checks and these guide cells as tests
```

A new statement is a function registered with `@claim`; at the next build it appears as a card, with its statement, code and recorded output.

```python norun
from e8defects.claims import claim
from e8defects.quiver import fuse
from e8defects.morphisms import find_ses

@claim("myid", "construction", "Node 6 again",
       r"\mathcal D_{1+\sigma}(\zeta\lambda)\,\mathcal D_{1+2\sigma+\epsilon}(\zeta^{-1/2}\lambda)=\dots",
       paper="eq:c6", how=r"why the computation proves it")
def myid(ctx, out):
    ctx.require(7)
    ses = find_ses(ctx.X.shift(-2), fuse(ctx.X.shift(+2), ctx.T[7].shift(-1)), "myid")
    out.check("quotient has dimension vector (2,3,3)", ses.Q.dims == (2, 3, 3))
```
