# Mathematical checks and their scope

## Exceptional diagrams and multiplication

The input consists of the fundamental defects, their coupling rotations and proposed subobjects.
The checks in [test_fusion_rules.py](../tests/test_fusion_rules.py) rebuild the fusion channels from
the Kac labels and reassemble the products using rational polynomials modulo the cyclotomic polynomial.
For the second tensor factor the test explicitly reassociates, braids across the first strand and
undoes the reassociation. It checks both signs of the hexagon, the pentagon and each allowed
recoupling. In the operator product $D_A D_B$, $B$ acts first on states.

The 52 products include a fixture with different rectangular multiplicities and both branch nodes.
The comparison includes zero entries. The tests use the stated gauges and read inputs from the
constructed representations, so they test the multiplication implementation within those conventions.
The diagram test enumerates all neighbour subsets and allows the vacuum in Ising and either
the vacuum or $J$ in tricritical Ising. Requiring symmetric adjacency leaves one simple graph
in each case, with $J$ at nodes 2, 5 and 7 in the latter. UV contents alone cannot prove a
defect identity. For each node the native checks also certify the maps over the number field.

The separate [Laurent tests](../tests/test_laurent.py) check the cubic and both mixed identities at all
16 parity-compatible shifts, and the tricritical quartic in both $J$ sectors. These identities
hold for specialisations of the Laurent family. The numerical examples on the generic card
illustrate the result.

The Coxeter calculations use integer root coordinates and projections modulo $\Phi_{60}$ for $E_8$ and $\Phi_{36}$ for $E_7$.
The $E_8$ check covers 240 distinct roots, closure under every simple reflection and nine identities in two
channels at 30 shifts of the permitted parity. The Appendix B check computes the two products
in opposite orders and verifies the conjugations after eliminating the radical. A numerical
sign check identifies the desired branch.

## Tricritical normalisation and commutativity

Let $x=(1,2)$. In the vacuum channel of $((xx)d)\to d$ the ratio of the primary BPZ
connection coefficient to the coded $F$ entry is $t_{xd}^{b}t_{xb}^{d}/t_{xx}^{0}$,
where $t$ converts trivalent bases with the unit maps fixed. Multiplying a two-arrow
loop by this ratio and taking ratios of loops removes the common scale. The numerical
test [primary_loop](../e7defects/claims.py) uses the hypergeometric connection formula and
the Kac weights. It reads $C$ from node 1, $d_1,d_2$ from node 6, and $B$ from the
two loops of the other kernel in the product of node 1 with itself. The $J$ action is
tested on the ratio of the transported loop to the original loop. The tolerance is $10^{-12}$.

For pairs $(7,7),(7,1),(1,1)$ the affine Hom systems have 4, 5 and 9 columns.
The degree argument below uses 5, 6 and 10 points respectively. A common scaling of
all input arrows scales the fused arrows by linearity. For node 1 the two-arrow coupling
scales quadratically. At the exceptional ratio $w^2$, $J$ embeds in just one order
of the node 7 product. Operator commutativity there uses analyticity.

## Division-free row calculation

The finite calculations in [a22runs.py](../outlook/a22runs.py) assume additivity for short
exact sequences and the interpretation of fusion as operator multiplication.

Write $A=e^{i\pi p/(2q)}$, $T_m=T^{(m)}$, $T_{-1}=0$, $T_0=1$, $T_1=X$. For $1\le m\le q-2$ take the following two sequences, with $S_1=X(-\lambda)$ so the first sequence is unnecessary at $m=1$.

$$
\begin{aligned}
0&\longrightarrow T_{m-2}(A^3\lambda)
\longrightarrow T_{m-1}(A^2\lambda)X(-A^{1-m}\lambda)
\longrightarrow S_m\longrightarrow0,\\
0&\longrightarrow S_m
\longrightarrow T_m(A\lambda)X(A^{-m}\lambda)
\longrightarrow T_{m+1}(\lambda)\longrightarrow0.
\end{aligned}
$$

Subtracting their additive identities gives

$$
T_{m+1}(\lambda)=T_m(A\lambda)X(A^{-m}\lambda)
-T_{m-1}(A^2\lambda)X(-A^{1-m}\lambda)
+T_{m-2}(A^3\lambda).
$$

At the top the program directly identifies $T_{q-1}(\lambda)$ with $T_{q-2}(\lambda)$ for odd $p$ or $J T_{q-2}(-\lambda)$ for $4\mid p$. In the latter case $J$ stays on the left. No cancellation of an operator occurs. The leading product has degree $q-1$ in rotated copies of $X$, with the other terms of lower degree. The resulting coefficients agree term by term with the formal elimination, including the Ising cubic and tricritical quartic.

### Why this gives the quadratic T-system

For commuting rotated $X$, let $H_0=1$ and $H_n=\det B^{(n)}$ for the following $n$ by $n$ band matrix, with one-based indices. Use the entries wherever they exist and zero elsewhere.

$$
 B_{i,i}=X(A^{n+1-2i}\lambda),\qquad
 B_{i,i+1}=X(-A^{n-2i}\lambda),\qquad
 B_{i+1,i}=B_{i,i+2}=1.
$$

Expanding the last column gives exactly the recurrence above, so $H_m=T_m$ at operator level where the sequences hold. Apply Desnanot–Jacobi to the first and last indices of $B^{(m+1)}$. The two principal minors are $H_m(A^{\pm1}\lambda)$ and the central minor is $H_{m-1}(\lambda)$. Of the two other minors, one is triangular with unit diagonal and the other is the determinant of $B^{(m)}(-\lambda)^{\mathsf T}$. This gives

$$
 H_m(A\lambda)H_m(A^{-1}\lambda)
 =H_{m+1}(\lambda)H_{m-1}(\lambda)+H_m(-\lambda).
$$

The determinant identity is general. The specific quiver constructions and the top identifications above have been checked in finite sets of models.

### Commutativity in the row calculation

The code tests ten ratios in each of the 23 row models. The intertwining equations from $X(1)X(t)$ to $X(t)X(1)$ are affine in $t$ with $2^2+2^2+1^2=9$ unknowns. Every maximal minor has degree at most nine. At all ten points an invertible intertwiner is verified exactly and the modular upper bound for the dimension of Hom is one. Hence the maximal minors vanish identically and some eight-row minor is nonzero. Solving locally using such a minor gives a rational kernel generator whose vertex determinants are nonzero at the chosen point and therefore generically.

For a common nonzero coupling rescaling $\lambda$, scale every arrow by $u=\sqrt{\lambda}$ and change basis with factor $u^s$ at vertex $s$. This multiplies only upward arrows by $\lambda$. Uniform scaling respects fusion by linearity, and basis changes induce basis changes on the fused channels. This extends the generic argument to two variable couplings. Closed-path traces are polynomial at each order and extend to exceptional ratios. For the physical operators the corresponding argument uses the manuscript's analyticity hypotheses. It does not assert isomorphism at every ratio.

### Reducible quotients

For the six examples with $p\equiv2\bmod 4$, the first reducible quotient occurs at
$m_0=(q-3)/2$. The recurrence still builds $T_{q-1}$, and the direct short exact
sequence for the quadratic relation works through $m_0$. A missing downward arrow
gives an invariant subrepresentation for $m_0<r<q-2$. At the top the first two
loop ratios exclude a uniform rescaling of $T_{q-2}$ or $JT_{q-2}$.
Other identifications remain open.

At $m=m_0+1$, take the particular representatives built above and write

$$
W=T_m(-\lambda),\quad Z_+=T_m(A\lambda)T_m(A^{-1}\lambda),\quad
P=T_{m+1}(\lambda)T_{m-1}(\lambda).
$$

Let $Z_-$ and $P'$ reverse the two factors in $Z_+$ and $P$ respectively. For these representatives at nonzero coupling, neither ordered product $Z_\pm$ can be a short exact extension of $W$ and $P$ or $P'$ in either direction.

* For $Z_+$ the modular upper bound on $\dim\operatorname{Hom}(W,Z_+)$ is one and an exact injection attains it. The image is forced. In $Q=Z_+/W$ an arrow has a different rank from the same arrow of both $P$ and $P'$. A vertex basis change preserves this rank. Also $\operatorname{Hom}(Z_+,W)=0$, excluding a surjection to $W$.
* For $Z_-$ the rank of the opposite arrow is smaller than the sum of its ranks on $W$ and $P$ or $P'$. An extension has a block triangular arrow in adapted bases, whose rank is at least the sum of its diagonal block ranks. This rules out both orientations.

| Row model | $m$ | Arrow $(\mathrm{target},\mathrm{source})$ | Rank in $Q$ | Rank in either $P$ or $P'$ | Opposite arrow in $Z_-$ versus required minimum |
|---|---:|---|---:|---:|---|
| $M(2,5)$ | 2 | (0,1) | 1 | 2 | $2<1+2$ |
| $M(2,7)$ and $M(6,7)$ | 3 | (1,2) | 4 | 5 | $5<1+5$ |
| $M(2,9)$ | 4 | (2,3) | 7 | 8 | $8<1+8$ |
| $M(6,11)$ and $M(10,11)$ | 5 | (3,4) | 11 | 12 | $12<1+12$ |

Index $i$ is $(1,i+1)$. The rank calculation replaces each entry in the cyclotomic field of degree $d$ by its rational $d$ by $d$ multiplication matrix and divides the rational rank by $d$. This avoids inferring rank deficiency from a single modular calculation.

The quadratic operator relation follows by the determinant identity in the row calculation even though this direct extension fails. The result is about these representatives. Changing the extension data of a reducible $T_r$ could change the answer. For $p=2$ the code uses an unfolded row with $q-1$ vertices. Transferring its subobject statements to physical Kac labels would require handling $s\sim q-s$. For $p>2$ the calculations are in the diagonal row. They do not settle the proposed $D$-series models.

## Terms for the single-exponential seed

For $r=\min(s,q-s)$ and $t=\min(n,q-1-n)$ the number of terms with multiplicity is
$F_{\min(2r,2t+1)}$. At $(s,n,q)=(5,4,11)$ the 34 terms give 32 distinct rates.

**Proof of the count for this seed.** Put $q=2d+1$. The boundary $r=1$ and the two seed columns have value 1. The mesh requires $M_s(n-1)M_s(n+1)-M_{s-1}(n)M_{s+1}(n)=1$. At $t=0$ the left side is $2-1$. For $r\ge2$ and $t\ge1$ the remaining cases give the following expressions.

| Range | Left side |
|---|---|
| $r\ge t+2$ | $F_{2t-1}F_{2t+3}-F_{2t+1}^2$ |
| $r=t+1$ | $F_{2t-1}F_{2t+2}-F_{2t}F_{2t+1}$ |
| $r=t<d$ | $F_{2t-1}F_{2t}-F_{2t-2}F_{2t+1}$ |
| $r\le t-1$ | $F_{2r}^2-F_{2r-2}F_{2r+2}$ |
| $r=t=d$ | $F_{2d-1}^2-F_{2d-2}F_{2d}$ |

Each expression equals 1 by the Fibonacci recurrence and Cassini's identity. Positivity allows the mesh to determine successive columns uniquely. This establishes the count for every odd $q\ge5$ with that seed. The choice of the physical seed requires separate evidence.

### Leading rates

The interval check groups rates by exact cyclotomic keys. It detects equality
algebraically and uses 192-bit real interval enclosures for strict signs.
With $\alpha=q/[2(q-2)]$, each difference as a function of $x=\alpha\theta$ has the form $f(x)=a\cos x+b\sin x$. On $[l,r]$ with $r-l\le\pi/(q-2)<\pi$,

$$
 f(x)=\frac{\sin(r-x)f(l)+\sin(x-l)f(r)}{\sin(r-l)}.
$$

Nonnegative endpoints with at least one strict inequality imply strict interior dominance. The tested leaders are $a_s$ up to $\pi$ and $e^{-2\pi i\alpha}a_s$ thereafter, giving reflection symmetry. For odd $q$ both occur at $\pi$ and tie. This covers the formal systems $5\le q\le13$ in the routine. Only odd $q$ are physical $M(2,q)$ here.
