"""
claims.py -- the statements of the E7 subsection, each with the code that checks it.

Every claim is a function f(ctx, out) registered with @claim(...).  ctx holds the seven defects at the
reference coupling lambda = 1 (T_a = T_a(0)); out is a Report.  R.shift(u) multiplies every coupling by
w^u, w = e^{i pi/20}, so T_a(u) = ctx.T[a].shift(u).  J = D_{eps''}.
"""
from collections import OrderedDict
from fractions import Fraction as Fr
import math, cmath

from .tim import CAT, F40, D_sigma, D_1eps, J as J_defect, check_category
from .gquiver import Rep, fuse, fuse_all, topological
from . import gmorph as G
from .e7 import (E7_EDGES, NBR, NBR_ORDER, CONTENT, TWIST, PARITY, MASS_INDEX, MASS_CLOSED, QDIM_CLOSED, NODES,
                 masses, qdims, incidence, triangle, H)
from .pretty import felem_latex, mat_latex, coupling_latex
from .report import Report

if not __debug__:
    raise RuntimeError("E7 certificates require assertions. Run without -O or -OO.")

W = F40.w
SECTIONS = OrderedDict()
CLAIMS = OrderedDict()

def section(id, title, intro):
    SECTIONS[id] = {"id": id, "title": title, "intro": intro}

class Claim:
    def __init__(self, fn, **kw):
        self.fn = fn; self.__dict__.update(kw)

def claim(id, section, title, statement, paper=None, how="", live=True, cost="fast", params=None):
    def deco(fn):
        CLAIMS[id] = Claim(fn, id=id, section=section, title=title, statement=statement,
                           paper=(paper,) if isinstance(paper, str) else tuple(paper or ()),
                           how=how, live=live, cost=cost, params=params or {})
        return fn
    return deco

PROVIDER = {6: "c6", 1: "c1", 5: "c5", 4: "c4", 3: "c3", 2: "c2"}

def restrict(Z, verts, name=""):
    """the subquiver representation on a set of vertices (a direct summand when no arrow leaves it)"""
    dims = [Z.dims[v] if v in verts else 0 for v in range(6)]
    return Rep(CAT, dims, {k: M for k, M in Z.h.items() if k[0] in verts and k[1] in verts}, name)

class Context:
    """the seven defects at lambda = 1, filled in by the constructing relations"""
    def __init__(self):
        self.X = D_sigma()
        self.U = topological(CAT, 0, "1")
        self.J = J_defect()
        self.T = {7: self.X}
    def Jx(self, R): return fuse(self.J, R)
    def require(self, *nodes):
        for a in nodes:
            if a not in self.T:
                report = Report(echo=False)
                CLAIMS[PROVIDER[a]].fn(self, report)
                if not report.ok or a not in self.T:
                    raise AssertionError(f"construction of node {a} failed")

def content(dims): return CAT.content_latex(dims)
def T(a, u):
    """LaTeX T_a(u)"""
    return rf"T_{{{a}}}({u})"
def fmt(x, n=5): return f"{x:.{n}f}"

# ----------------------------------------------------------------------------------------------
# 1. the category and the quiver
# ----------------------------------------------------------------------------------------------
section("tim", "Tricritical Ising, its quiver, and the fundamental defect",
    r"Tricritical Ising is $\mathrm{Ising}_7\boxtimes\mathrm{Fib}$ as a braided fusion category: "
    r"$1=(1,1)$, $\epsilon=(\epsilon'',\tau)$, $\epsilon'=(1,\tau)$, $\epsilon''=(\epsilon'',1)$, $\sigma=(\sigma',\tau)$, "
    r"$\sigma'=(\sigma',1)$. Its $F$- and $R$-symbols are products of those of the factors, in a gauge where all of them lie in "
    r"$K=\mathbb Q(w)$, $w=e^{i\pi/20}$. A $(1,2)$-perturbed defect is a representation of the quiver whose arrows "
    r"$h_{ab}:V_b\to V_a$ are the pairs with $N_{\epsilon b}^{\ a}\ne0$; fusion is the operation \eqref{fusion_couplings}, and an exact sequence "
    r"$0\to S\to Z\to Q\to 0$ gives $\mathcal D_Z=\mathcal D_S+\mathcal D_Q$. All computations below are exact over $K$.")

@claim("cat", "tim", "The braided fusion category of tricritical Ising",
       r"\begin{gathered}\epsilon\times\epsilon=1+\epsilon',\quad \sigma\times\sigma=1+\epsilon+\epsilon'+\epsilon'',\quad "
       r"\epsilon''\times\sigma=\sigma,\\ \text{pentagon and hexagon hold for }F,R\text{ in }\mathbb Q(e^{i\pi/20})\end{gathered}",
       how=r"The fusion rules and quantum dimensions are those of the product category. The pentagon and the hexagon are checked "
           r"numerically for every admissible label choice; they are what makes the fusion \eqref{fusion_couplings} associative and commutative "
           r"up to isomorphism.", cost="slow",
       paper=('table:TIM',))

def cat(ctx, out):
    N = CAT.N
    names = CAT.tex
    rows = []
    for a in range(6):
        rows.append([f"${names[a]}$"] + [("$" + "+".join(names[c] for c in range(6) if N(a, b, c)) + "$") for b in range(6)])
    out.table([r"$\times$"] + [f"${x}$" for x in names], rows, "fusion rules")
    phi = (1 + 5 ** 0.5) / 2
    d = [1, phi, phi, 1, 2 ** 0.5 * phi, 2 ** 0.5]
    ok = all(abs(d[a] * d[b] - sum(N(a, b, c) * d[c] for c in range(6))) < 1e-12 for a in range(6) for b in range(6))
    out.check(r"quantum dimensions $d=(1,\varphi,\varphi,1,\sqrt2\varphi,\sqrt2)$ are a character of the fusion ring", ok)
    bad_p, bad_h = check_category()
    out.check(r"pentagon equations", bad_p == 0, f"{bad_p} failures")
    out.check(r"hexagon equations", bad_h == 0, f"{bad_h} failures")

@claim("quiver", "tim", "The quiver and the defect $\\mathcal D_\\sigma(\\lambda)$; rotations of the coupling",
       r"\begin{gathered}1\rightleftarrows\epsilon\rightleftarrows\epsilon'\rightleftarrows\epsilon'',\qquad "
       r"\sigma'\rightleftarrows\sigma\circlearrowleft,\\ \mathcal D_\sigma(\lambda):\ V_\sigma=\mathbb C,\ h_{\sigma\sigma}=\lambda,\qquad "
       r"T_7(u)=\mathcal D_\sigma(e^{i\pi u/20}\lambda),\qquad (A\otimes B)^{(c)}\cong A^{(c)}\otimes B^{(c)}\end{gathered}",
       paper=('sec:TCIM',),
       how=r"$X^{(c)}$ multiplies every arrow by $c$: for $\mathcal D_\sigma$ this is $\lambda\to c\lambda$, and $T(u)=X^{(w^u)}$. "
           r"For any defect obtained by fusion, closed paths of length $\ell$ pick up $c^\ell$. Fusion is linear in the arrows of "
           r"each factor, hence the homogeneity: a relation proved at $\lambda=1$ holds for all $\lambda$, and so does a relation "
           r"proved for one $u$ for all shifts of $u$. Checked here with certified isomorphisms.")
def quiver(ctx, out):
    arr = sorted(CAT.arrows)
    out.math(r",\ ".join(rf"h_{{{CAT.tex[t]}{CAT.tex[s]}}}" for t, s in arr), f"the {len(arr)} arrows (pairs with $N_{{\\epsilon b}}^{{\\ a}}\\ne0$)")
    out.check(r"arrows form the chain $1-\epsilon-\epsilon'-\epsilon''$ and $\sigma'-\sigma$ with a loop at $\sigma$",
              set(arr) == {(0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2), (4, 4), (4, 5), (5, 4)})
    X = ctx.X
    out.check(r"the loop of $T_7(u)$ is $w^u$, and $T_7(u+40)=T_7(u)$",
              all(X.shift(u).h[(4, 4)].entry(0, 0) == W(u) for u in range(41)))
    for (u, v, c) in [(0, 5, 3), (1, -1, 7), (0, 10, 4)]:
        iso, _ = G.certified_iso(fuse(X.shift(u), X.shift(v)).shift(c), fuse(X.shift(u + c), X.shift(v + c)), "homogeneity")
        out.check(rf"$(T_7({u})\,T_7({v}))^{{(w^{{{c}}})}}\cong T_7({u + c})\,T_7({v + c})$", iso is not None)
    out.rep(X, r"$\mathcal D_\sigma(\lambda)$ at $\lambda=1$")

def primary_loop(R, d, b):
    """Convert a two-arrow loop to the primary gauge up to one common scale.

    Take the vacuum channel in ((x x) d) -> d with x=(1,2). The ratio of
    the primary BPZ coefficient to the coded F-entry is t[x,d,b] t[x,b,d]
    divided by t[x,x,0]. The common denominator drops out of all ratios.
    """
    r, s = [(1, 1), (1, 2), (1, 3), (1, 4), (2, 2), (2, 1)][d]
    def weight(j):
        return Fr((5*r - 4*j)**2 - 1, 80)
    hx, hd, hb = (CAT.weights[i] for i in (1, d, b))
    # Local exponents include the formal channel excluded at the Kac boundary.
    A, B = (hb - 2*hx - 2*hd + weight(s + j) for j in (1, -1))
    C = 1 - CAT.weights[2]
    primary = math.gamma(C)*math.gamma(C-A-B)/(math.gamma(C-A)*math.gamma(C-B))
    code = CAT.F_(1, 1, d, d, 0, b)
    loop = R.h[d, b].entry(0, 0) * R.h[b, d].entry(0, 0)
    return primary * (loop / code).to_complex()


@claim("jsym", "tim", "The $\\mathbb Z_2$ charge $J=\\mathcal D_{\\epsilon''}$",
       r"J\,\mathcal D_\sigma(\lambda)=\mathcal D_\sigma(-\lambda),\qquad\text{i.e.}\qquad J\,T_7(u)=T_7(u+20)",
       paper=('TIM_reflection1', 'eq:E7-Tdef'),
       how=r"$J\otimes X$ is again one-dimensional on $\sigma$ ($\epsilon''\times\sigma=\sigma$); its loop is $-\lambda$ up to a change "
           r"of basis, which is a certified isomorphism $J\,T_7(0)\cong T_7(20)$. Also shown: $J$ maps $\mathcal D_{1+\epsilon}$ to a "
           r"defect on $\epsilon'+\epsilon''$, with its coupling checked numerically in the primary gauge.")
def jsym(ctx, out):
    X = ctx.X
    iso, _ = G.certified_iso(ctx.Jx(X), X.shift(20), "J X ~ X(20)")
    out.check(r"$J\,T_7(0)\cong T_7(20)$", iso is not None)
    out.check(r"$J\,T_7(0)\not\cong T_7(0)$ (so $J$ acts non-trivially)", G.hom_dim(ctx.Jx(X), X) == 0)
    JD = ctx.Jx(D_1eps())
    out.check(r"$J\,\mathcal D_{1+\epsilon}$ is supported on $\epsilon'+\epsilon''$", list(JD.dims) == [0, 0, 1, 1, 0, 0])
    factor = primary_loop(JD, 2, 3) / primary_loop(D_1eps(), 0, 1)
    out.check(r"the factor $\frac37$ of \eqref{TIM_reflection1} in the primary gauge (numerical)", abs(factor - 3/7) < 1e-12, f"{factor.real:.12f} vs {3/7:.12f}")
    out.rep(ctx.Jx(X), r"$J\,\mathcal D_\sigma(1)$")

@claim("comm", "tim", "Generic commutativity of the fundamental products",
       r"X(1)Y(t)\cong Y(t)X(1)\quad\text{for generic arrow scale }t,\quad X,Y\in\{T_7,T_1,J\}",
       how=r"The Hom matrix is affine in $t$ with $N=\sum_v d_v^2$ columns. Exact maps at $N+1$ "
           r"distinct points force all maximal minors to vanish identically. A modular upper bound of one "
           r"on the kernel gives a nonzero minor of size $N-1$. A rational generator of the kernel is "
           r"therefore invertible generically, since it is invertible at a regular sample. Common rescaling "
           r"preserves fusion. Extension to exceptional ratios uses analyticity of the operators.",
       paper=('eq:E7-Tsystem',))
def comm(ctx, out):
    X, Y, J = ctx.X, D_1eps(), ctx.J
    for left, right, name in [(X, X, "T_7T_7"), (X, Y, "T_7T_1"), (Y, Y, "T_1T_1"), (X, J, "T_7J"), (Y, J, "T_1J")]:
        cols = sum(d*d for d in fuse(left, right).dims)
        count = 1 if right is J else cols + 1
        for t in range(2, 2 + count):
            other = right.scaled_arrows({key: t for key in right.h})
            A, B = fuse(left, other), fuse(other, left)
            assert sum(d*d for d in A.dims) == cols and G.hom_dim(A, B) == 1
            G.certified_iso(A, B, name)
        out.check(f"${name}$: " + (f"one certified isomorphism, since $J$ has no coupling" if right is J else
                                   f"$N={cols}$ columns, isomorphisms certified at {count} values of $t$"), count > cols or right is J)
    G.certified_ses(J, fuse(X.shift(1), X.shift(-1)), "exceptional ratio")
    out.check(r"At $w^{\pm 2}$ only one order admits $J$ as a subobject",
              G.hom_dim(J, fuse(X.shift(-1), X.shift(1))) == 0)

# ----------------------------------------------------------------------------------------------
# 2. construction
# ----------------------------------------------------------------------------------------------
section("construction", "Constructing the seven defects",
    r"Starting from $T_7=\mathcal D_\sigma$, six fusing relations produce the other six nodes. In each, a known defect embeds "
    r"in (or is a quotient of) the fused representation in exactly one way up to scale, and the other constituent is a new "
    r"perturbed defect, with couplings fixed up to a change of basis. Each new defect is indecomposable ($\mathrm{End}=\mathbb C$), "
    r"its UV content agrees with the TIM fusion ring, and the relative rotation is a fusing angle of the $E_7$ scattering theory: "
    r"$m_ae^{i\pi s/18}+m_be^{-i\pi r/18}=m_c$ for $T_a(u+s)T_b(u-r)=T_c(u)+\dots$")

def _new_defect(ctx, out, node, Q, ses_ids, rel_tex, s, a, r, b):
    """common checks for a constructed defect Q at node"""
    out.check(rf"exact sequence certified ({ses_ids} identities)", ses_ids > 0)
    out.check(rf"dimension vector ${tuple(Q.dims)}$, i.e. content ${content(Q.dims)}$, as predicted",
              tuple(Q.dims) == CONTENT[node])
    out.check(rf"$\mathrm{{End}}(T_{node})=\mathbb C$ (indecomposable)", G.hom_dim(Q, Q) == 1)
    m, _ = masses()
    z = triangle(m[a], s, m[b], r)
    out.check(rf"mass triangle $m_{{{MASS_INDEX[a]}}}e^{{{s if s > 1 else ''}\pi i/18}}+m_{{{MASS_INDEX[b]}}}e^{{-{r if r > 1 else ''}\pi i/18}}=m_{{{MASS_INDEX[node]}}}$",
              abs(z - m[node]) < 1e-12, f"{z.real:.6f} vs {m[node]:.6f}")
    if out.ok:
        ctx.T[node] = Q
    out.rep(Q, rf"$T_{node}(0)=\mathcal D_{{{content(Q.dims)}}}$ at $\lambda=1$")

@claim("c6", "construction", "Node 6 from node 7: $\\mathcal D_{1+\\epsilon+\\epsilon'}$",
       r"T_7(u+1)\,T_7(u-1)=J+T_6(u)", paper=('eq:E7c6', 'TIMrel3'),
       how=r"This is \eqref{TIMrel3} multiplied by $J$, using $J\,T_7(u)=T_7(u+20)$. $J$ is the subrepresentation; the quotient is "
           r"$\mathcal D_{1+\epsilon+\epsilon'}$ and defines $T_6$.")
def c6(ctx, out):
    X = ctx.X
    Z = fuse(X.shift(1), X.shift(-1))
    ses = G.certified_ses(ctx.J, Z, "c6")
    out.check(r"$\dim\mathrm{Hom}(J,\,T_7(1)T_7(-1))=1$", G.hom_dim(ctx.J, Z) == 1)
    _new_defect(ctx, out, 6, ses.Q, ses.identities, None, 1, 7, 1, 7)

@claim("c1", "construction", "Node 1 from node 7: $\\mathcal D_{1+\\epsilon}$",
       r"T_7(u+5)\,T_7(u-5)=T_1(u)+J\,T_1(u+10)", paper=('eq:E7c1', 'TIMrel1'),
       how=r"This is \eqref{TIMrel1}. The fused representation splits on the chain: its restriction to $\{1,\epsilon\}$ is a quotient "
           r"(no arrow of the fused representation leaves $\{\epsilon',\epsilon''\}$), it defines $T_1$, and the kernel is "
           r"isomorphic to $J\,T_1(10)$.")
def c1(ctx, out):
    X = ctx.X
    Z = fuse(X.shift(5), X.shift(-5))
    T1 = restrict(Z, [0, 1], "T1")
    onto = G.certified_onto(Z, T1, "c1")
    iso, _ = G.certified_iso(ctx.Jx(T1.shift(10)), onto.K, "c1 kernel")
    out.check(r"kernel $\cong J\,T_1(10)$ (certified isomorphism)", iso is not None)
    _new_defect(ctx, out, 1, T1, onto.identities, None, 5, 7, 5, 7)

@claim("c5", "construction", "Node 5: $\\mathcal D_{2\\sigma+2\\sigma'}$",
       r"T_7(u+2)\,T_6(u-1)=J\,T_7(u-2)+T_5(u)",
       how=r"$J\,T_7(-2)=T_7(18)$ embeds uniquely; the quotient has content $\sigma(1+\epsilon+\epsilon')-\sigma=2\sigma+2\sigma'$.",
       paper=('eq:E7c5',))

def c5(ctx, out):
    ctx.require(6)
    Z = fuse(ctx.X.shift(2), ctx.T[6].shift(-1))
    ses = G.certified_ses(ctx.Jx(ctx.X.shift(-2)), Z, "c5")
    _new_defect(ctx, out, 5, ses.Q, ses.identities, None, 2, 7, 1, 6)

@claim("c4", "construction", "Node 4, the branch node: $\\mathcal D_{2+3\\epsilon+3\\epsilon'+\\epsilon''}$",
       r"T_7(u+3)\,T_5(u-1)=J\,T_6(u-2)+T_4(u)",
       how=r"The fused representation has dimension vector $(2,4,4,2)$ on $(1,\epsilon,\epsilon',\epsilon'')$; "
           r"$J\,T_6(-2)$ embeds uniquely and the quotient is $\mathcal D_{2+3\epsilon+3\epsilon'+\epsilon''}$.",
       paper=('eq:E7c4',))

def c4(ctx, out):
    ctx.require(5, 6)
    Z = fuse(ctx.X.shift(3), ctx.T[5].shift(-1))
    out.check(rf"fused dimension vector ${tuple(Z.dims)}$", tuple(Z.dims) == (2, 4, 4, 2, 0, 0))
    ses = G.certified_ses(ctx.Jx(ctx.T[6].shift(-2)), Z, "c4")
    _new_defect(ctx, out, 4, ses.Q, ses.identities, None, 3, 7, 1, 5)

@claim("c3", "construction", "Node 3 from node 1: $\\mathcal D_{1+2\\epsilon+\\epsilon'}$",
       r"T_1(u+1)\,T_1(u-1)=1+T_3(u)",
       how=r"The node-1 analogue of the node-7 relation: the identity defect embeds, and the quotient is "
           r"$(1+\epsilon)^2-1=1+2\epsilon+\epsilon'$.",
       paper=('eq:E7c3',))

def c3(ctx, out):
    ctx.require(1)
    Z = fuse(ctx.T[1].shift(1), ctx.T[1].shift(-1))
    ses = G.certified_ses(ctx.U, Z, "c3")
    _new_defect(ctx, out, 3, ses.Q, ses.identities, None, 1, 1, 1, 1)

@claim("c2", "construction", "Node 2: $\\mathcal D_{\\sigma+\\sigma'}$",
       r"T_7(u+4)\,T_1(u-3)=J\,T_7(u-8)+T_2(u)",
       how=r"$\mathcal D_\sigma\mathcal D_{1+\epsilon}$ contains a copy of $\mathcal D_\sigma$ exactly at the separations "
           r"$\pm7,\pm13$ (see the scan below); at separation $7$ the quotient is the new defect $\mathcal D_{\sigma+\sigma'}$, "
           r"the bound state $m_1m_2\to m_3$.",
       paper=('eq:E7c2',))

def c2(ctx, out):
    ctx.require(1)
    Z = fuse(ctx.X.shift(4), ctx.T[1].shift(-3))
    ses = G.certified_ses(ctx.Jx(ctx.X.shift(-8)), Z, "c2")
    _new_defect(ctx, out, 2, ses.Q, ses.identities, None, 4, 7, 3, 1)

# ----------------------------------------------------------------------------------------------
# 3. the T-system
# ----------------------------------------------------------------------------------------------
section("tsystem", "The twisted E7 T-system",
    r"$T_a(u+1)\,T_a(u-1)=J^{\,n_a}+\prod_bT_b(u)^{I_{ab}}$ with $n_a=1$ at nodes $2,5,7$ (the non-trivial class of the centre "
    r"of $E_7$) and $n_a=0$ at nodes $1,3,4,6$. For each node the fused representation contains $J^{\,n_a}$ in exactly one way, "
    r"and the quotient is isomorphic to the fusion of the neighbouring defects (certified isomorphism, dense for small "
    r"representations and by the cyclic-vector method for large ones).")

def _tnode(a):
    def fn(ctx, out):
        ctx.require(*range(1, 7))
        Ta = ctx.T[a]
        Z = fuse(Ta.shift(1), Ta.shift(-1))
        R, rname = (ctx.J, "J") if TWIST[a] else (ctx.U, "1")
        out.check(rf"$\dim\mathrm{{Hom}}({rname},\,T_{a}(1)T_{a}(-1))=1$", G.hom_dim(R, Z) == 1)
        ses = G.certified_ses(R, Z, f"node{a}")
        P = fuse_all([ctx.T[b] for b in NBR_ORDER[a]])
        iso, meth = G.certified_iso(P, ses.Q, f"node{a}")
        nb = "".join(rf"T_{{{b}}}" for b in NBR_ORDER[a])
        out.check(rf"quotient $\cong {nb}(0)$ ({meth} certificate)", iso is not None)
        out.text(rf"fused dimension vector ${tuple(Z.dims[:4])}$ on $(1,\epsilon,\epsilon',\epsilon'')$, "
                 rf"quotient ${tuple(ses.Q.dims[:4])}$")
    return fn

for a in [7, 6, 5, 4, 3, 2, 1]:
    nb = "".join(rf"T_{{{b}}}(u)" for b in NBR_ORDER[a])
    claim(f"t{a}", "tsystem", f"Node {a}",
          rf"T_{{{a}}}(u+1)\,T_{{{a}}}(u-1)={'J' if TWIST[a] else '1'}+{nb}", paper=("eq:E7-Tsystem", "eq:E7-Tsystem-explicit"),
          how=("The branch node: the fused representation has 117 dimensions and the isomorphism is certified with the cyclic-vector method."
               if a == 4 else ""), cost="slow" if a == 4 else "fast", params={"a": a})(_tnode(a))

@claim("period", "tsystem", "Periodicity",
       r"T_a(u+20)=J^{\,n_a}\,T_a(u),\qquad T_a(u+40)=T_a(u)",
       paper=('eq:E7-period',),
       how=r"For the chain nodes closed paths have even length, so $T_a(u+20)=T_a(u)$ identically. For nodes $2,5,7$ the "
           r"isomorphism $J\,T_a(0)\cong T_a(20)$ is certified. On $J=+1$ sectors this is Zamolodchikov's period $h+2=20$.")
def period(ctx, out):
    ctx.require(*range(1, 7))
    for a in [7, 5, 2]:
        iso, _ = G.certified_iso(ctx.Jx(ctx.T[a]), ctx.T[a].shift(20), f"period {a}")
        out.check(rf"$J\,T_{a}(0)\cong T_{a}(20)$", iso is not None)
    for a in [1, 3, 4, 6]:
        iso, _ = G.certified_iso(ctx.T[a], ctx.T[a].shift(20), f"period {a}")
        out.check(rf"$T_{a}(20)\cong T_{a}(0)$", iso is not None)

# ----------------------------------------------------------------------------------------------
# 4. the tricritical Ising relations (paper: sec:TCIM) inside the T-system
# ----------------------------------------------------------------------------------------------
section("paper", r"The tricritical Ising relations of §\ref{sec:TCIM} inside the T-system",
    r"The fusing relations derived in the paper for $\mathcal D_\sigma$ and $\mathcal D_{1+\epsilon}$ are identities of the twisted "
    r"$E_7$ T-system: \eqref{TIMrel1} is the constructing relation of node 1, \eqref{TIMrel3} is the node-7 relation, and \eqref{TIMrel5} is checked here. "
    r"In the dictionary $T_1(u)=\mathcal D_{1+\epsilon}(Ce^{i\pi u/10}\lambda^2)$, "
    r"$T_6(u)=\mathcal D_{1+\epsilon+\epsilon'}(d_1e^{i\pi u/10}\lambda^2,d_2e^{i\pi u/10}\lambda^2)$.")

@claim("p644", "paper", r"Relation \eqref{TIMrel3} in the paper's form",
       r"\mathcal D_\sigma(\lambda)\,\mathcal D_\sigma(e^{-9\pi i/10}\lambda)=\mathcal D_1+J\,T_6(1)", paper=('TIMrel3',),
       how=r"Here $e^{-9\pi i/10}=w^{-18}$: the fused representation maps onto $\mathcal D_1$ and the kernel is $J\,T_6(1)$, "
           r"i.e. $J\,\mathcal D_{1+\epsilon+\epsilon'}(d_1e^{i\pi/10}\lambda^2,d_2e^{i\pi/10}\lambda^2)$.")
def p644(ctx, out):
    ctx.require(6)
    Z = fuse(ctx.X, ctx.X.shift(-18))
    onto = G.certified_onto(Z, ctx.U, "6.44")
    iso, _ = G.certified_iso(ctx.Jx(ctx.T[6].shift(1)), onto.K, "6.44 kernel")
    out.check(r"$\mathcal D_\sigma(\lambda)\mathcal D_\sigma(e^{-9\pi i/10}\lambda)\twoheadrightarrow\mathcal D_1$ (certified)", onto.identities > 0)
    out.check(r"kernel $\cong J\,T_6(1)$", iso is not None)

@claim("p647", "paper", r"Relation \eqref{TIMrel5}, i.e. \eqref{eq:E7-TIMrel5}",
       r"T_1(u-4)\,T_1(u+4)=T_1(u+10)+T_6(u)", paper=('eq:E7-TIMrel5', 'TIMrel5'),
       how=r"With $\lambda'$ the coupling of $T_1(u-4)$: $e^{4\pi i/5}\lambda'$ is $T_1(u+4)$, $e^{-3\pi i/5}\lambda'$ is "
           r"$T_1(u-10)=T_1(u+10)$, and $2e^{2\pi i/5}\lambda'=d_1e^{i\pi u/10}\lambda^2$ is the first invariant of $T_6(u)$.")
def p647(ctx, out):
    ctx.require(1, 6)
    Z = fuse(ctx.T[1].shift(-4), ctx.T[1].shift(4))
    onto = G.certified_onto(Z, ctx.T[1].shift(10), "6.47")
    iso, _ = G.certified_iso(ctx.T[6], onto.K, "6.47 kernel")
    out.check(r"$T_1(-4)T_1(4)\twoheadrightarrow T_1(10)$ (certified)", onto.identities > 0)
    out.check(r"kernel $\cong T_6(0)$", iso is not None)
    mu1 = lambda R: R.h[(0, 1)].entry(0, 0) * R.h[(1, 0)].entry(0, 0)
    out.check(r"$\mu_1(T_6)=2\,\mu_1(T_1)$, i.e. $d_1=2C$", mu1(ctx.T[6]) == mu1(ctx.T[1]) * 2)

def _tsys(J):
    """T_a(u) for all integer u in the sector J = +1 or -1, as Laurent polynomials in the seed (towers.march),
    extended by the period T_a(u+20) = J^{n_a} T_a(u)"""
    from . import towers as TW
    y = TW.march(J)
    def T(a, u):
        k, r = divmod(u + 1, 20); r -= 1
        v = y[a][r]
        return (v[0] * ((J ** k) if TWIST[a] else 1), v[1])
    return T

def _lsum(terms):
    """sum of signed Laurent products [(sign, [factors...])] as one polynomial over a common shift"""
    from . import towers as TW
    prods = []
    for sgn, fs in terms:
        P = (TW._CTX.constant(1), TW._Z)
        for f in fs: P = TW._lmul(P, f)
        prods.append((sgn, P))
    E = tuple(min(P[1][i] for _, P in prods) for i in range(14))
    return sum((sgn * P[0] * TW._mono(tuple(a - e for a, e in zip(P[1], E))) for sgn, P in prods), TW._CTX.constant(0))

@claim("quartic", "paper", r"The $A_2^{(2)}$ chain of $\mathcal D_{1+\epsilon}$ and the quartic relation",
       r"\begin{gathered}X_k=\mathcal D_{1+\epsilon}(e^{i\pi k/5}\lambda')=T_1(u+2k):\qquad X_{-2}X_2=X_5+T_6(u),\\"
       r"X_{-4}X_{-2}X_2X_4+X_{-4}+X_4+X_{-1}X_1+J(X_{-2}X_{-1}+X_1X_2)=J+JX_{-1}X_1X_5+X_{-2}X_{-1}X_4+X_{-4}X_1X_2+X_{-4}X_4X_5"
       r"\end{gathered}",
       paper=("eq:TIMq2", "eq:E7-TIMrel5", "eq:concl-A22"),
       how=r"$\lambda'=C\lambda^2$ is the coupling of $\mathcal D_{1+\epsilon}=T_1$; rotating it by $e^{i\pi k/5}$ rotates $\lambda$ by "
           r"$2k$ units of $\pi/20$ and "
           r"$X_5=\mathcal D_{1+\epsilon}(-\lambda')$. For $p=4$, $q=5$ the step of \eqref{eq:concl-A22} is $e^{2\pi i/5}$, i.e. "
           r"$X_{\pm2}$: its first relation is \eqref{eq:E7-TIMrel5} with $T^{(2)}=T_6$, and the quartic \eqref{eq:TIMq2} is "
           r"the truncation $T^{(4)}(\lambda')=J\,T^{(3)}(-\lambda')$. Both are tested as identities of the twisted T-system: "
           r"$T_a(u)$ is the exact Laurent-polynomial solution in the 14 seed variables of (towers), in each sector $J=\pm1$, "
           r"for all 20 values of $u$.")
def quartic(ctx, out):
    for J in (+1, -1):
        T = _tsys(J)
        d = lambda k, u, c=2: T(1, u + c * k)
        rel5 = all(_lsum([(1, [d(-2, u), d(2, u)]), (-1, [d(5, u)]), (-1, [T(6, u)])]) == 0 for u in range(20))
        one = (T(1, 0)[0].context().constant(1), (0,) * 14)
        def q(u, c=2):
            D = lambda k: d(k, u, c)
            lhs = [(1, [D(-4), D(-2), D(2), D(4)]), (1, [D(-4)]), (1, [D(4)]), (1, [D(-1), D(1)]),
                   (J, [D(-2), D(-1)]), (J, [D(1), D(2)])]
            rhs = [(J, [one]), (J, [D(-1), D(1), D(5)]), (1, [D(-2), D(-1), D(4)]), (1, [D(-4), D(1), D(2)]),
                   (1, [D(-4), D(4), D(5)])]
            return _lsum(lhs + [(-sg, fs) for sg, fs in rhs]) == 0
        out.check(rf"$J={J:+d}$: $X_{{-2}}X_2=X_5+T_6(u)$ \eqref{{eq:E7-TIMrel5}}, all $u$", rel5)
        out.check(rf"$J={J:+d}$: the quartic \eqref{{eq:TIMq2}}, all $u$", all(q(u) for u in range(20)))
        if J == 1:
            out.check(r"with $X_k=T_1(u+k)$ or $T_1(u+4k)$ instead it fails for every $u$",
                      not any(q(u, c) for c in (1, 4) for u in range(20)))
    out.text(r"The Laurent identity uses $X_k=T_1(u+2k)$ and holds in both $J$ sectors.")

@claim("d2", "paper", "The primary-gauge constants",
       r"X_1=2C,\qquad X_2=BC", paper=('TIMrel_all', 'eq:E7-T16'),
       how=r"Compare the two kernels exactly. For the numerical normalisation, divide the vacuum-channel "
           r"BPZ connection coefficient by the corresponding $F$ entry. This converts two-arrow loops "
           r"to the primary gauge up to a common factor. Extract $B$ from the second kernel and "
           r"$C,d_1,d_2$ from the first constructions.")
def d2(ctx, out):
    ctx.require(1, 6)
    ratio = lambda R: (R.h[(1, 2)].entry(0, 0) * R.h[(2, 1)].entry(0, 0)) / (R.h[(0, 1)].entry(0, 0) * R.h[(1, 0)].entry(0, 0))
    K44 = G.certified_onto(fuse(ctx.X, ctx.X.shift(-18)), ctx.U, "6.44").K
    K47 = G.certified_onto(fuse(ctx.T[1].shift(-4), ctx.T[1].shift(4)), ctx.T[1].shift(10), "6.47").K
    JK44 = ctx.Jx(K44).shift(-1)               # J J T6(1) shifted back = T6(0)
    out.check(r"\eqref{TIMrel3} and \eqref{TIMrel5} give isomorphic $T_6(0)$", G.certified_iso(JK44, K47)[0] is not None)
    r1, r2 = ratio(ctx.T[6]), ratio(K47)
    out.check(r"$\mu_2/\mu_1$ is the same for both (invariant of the isomorphism class)", r1 == r2)
    C = 5 ** 0.5 * math.gamma(0.6) ** 2 / (2 ** 0.4 * math.pi ** 0.5 * math.gamma(0.7))
    expected = (20 - 8 * 5 ** 0.5) ** 0.5 / 3
    x = primary_loop(ctx.X, 4, 4)
    measured_C = primary_loop(ctx.T[1], 0, 1) / x
    d1 = primary_loop(ctx.T[6], 0, 1) / x
    d2 = primary_loop(ctx.T[6], 1, 2) / x
    B = 2 * primary_loop(K47, 1, 2) / primary_loop(K47, 0, 1)
    for name, actual, target in [("C", measured_C, C), ("d_1", d1, 2*C),
                                 ("d_2", d2, expected), ("B", B, expected/C)]:
        out.check(f"${name}$ in the primary gauge (numerical)", abs(actual - target) < 1e-12,
                  f"{actual.real:.12g} vs {target:.12g}")
    out.check(r"$d_2=BC$, from separate products (numerical)", abs(d2-B*measured_C) < 1e-12)

# ----------------------------------------------------------------------------------------------
# 5. masses, bound states, coupling data
# ----------------------------------------------------------------------------------------------
section("masses", "Masses, bound states and coupling data",
    r"Inserting $T_a\sim\mathcal D_{\mathrm{IR},a}e^{(f_a/f_7)te^{10i\theta/9}}$ into the T-system gives "
    r"$2\cos\frac{\pi}{18}f_a=\sum_bI_{ab}f_b$: the IR free energies are the Perron-Frobenius vector of $E_7$, i.e. the masses "
    r"of the $E_7$ scattering theory. The rotations in the fusing relations are its fusing angles, and the reducibility points "
    r"of the fused representations are the bound-state poles of its S-matrix.")

@claim("masses", "masses", "Perron-Frobenius vector and constant solution",
       r"2\cos\tfrac{\pi}{18}\,m_a=\sum_bI_{ab}m_b,\qquad g_a^2=1+\prod_bg_b^{I_{ab}}\ \ (g_a=\dim X_a)",
       paper=('eq:E7-masses', 'tab:E7nodes', 'fig:E7'),
       how=r"The largest eigenvalue of the $E_7$ incidence matrix is $2\cos\frac{\pi}{h}$, $h=18$, and its eigenvector is positive. "
           r"The quantum dimensions of the UV contents solve the constant T-system on the bulk vacuum, where $J=1$.")
def masses_claim(ctx, out):
    m, ev = masses()
    out.check(r"largest eigenvalue $=2\cos\frac{\pi}{18}$", abs(ev[-1] - 2 * math.cos(math.pi / 18)) < 1e-12)
    rows = [[str(a), f"${MASS_CLOSED[a][0]}$", fmt(m[a]), f"${content(CONTENT[a])}$", f"${QDIM_CLOSED[a]}$", fmt(qdims()[a])] for a in NODES]
    out.table(["node", "$m_a/m_1$", "value", "$X_a$", "$g_a$", "value"], rows)
    out.check(r"closed forms agree with the eigenvector", all(abs(m[a] - MASS_CLOSED[a][1]) < 1e-12 for a in m))
    g = qdims()
    out.check(r"$g_a^2=1+\prod_bg_b^{I_{ab}}$ for all seven nodes",
              all(abs(g[a] ** 2 - 1 - math.prod(g[b] for b in NBR[a])) < 1e-9 for a in g))
    fus = [(r"\sigma^2", r"\epsilon''+(1+\epsilon+\epsilon')"), (r"(1+\epsilon)^2", r"1+(1+2\epsilon+\epsilon')")]
    out.math(r",\qquad ".join(f"{a}={b}" for a, b in fus), "at $\\lambda=0$, e.g.")

@claim("triangles", "masses", "Fusing angles of the constructing relations",
       r"T_a(u+s)\,T_b(u-r)=T_c(u)+T_d(u+v):\quad m_ae^{i\pi s/18}+m_be^{-i\pi r/18}=m_c,\quad U_{ab}^c=\tfrac{\pi(s+r)}{18}",
       how=r"The second term is the bound state at the complementary angle $\pi\frac{h+2}{h}-U$: there "
           r"$m_ae^{i\pi(s-20)/18}+m_be^{-i\pi r/18}=m_de^{i\pi v/18}$, and it is the vacuum ($1$ or $J$) when that angle is $\pi$.",
       paper=('tab:E7nodes', 'eq:E7-construction'))

def triangles(ctx, out):
    m, _ = masses()
    m[0] = 0.0
    rels = [("c6", 7, 1, 7, 1, 6, 0, 0), ("c1", 7, 5, 7, 5, 1, 1, -10), ("c5", 7, 2, 6, 1, 5, 7, -2),
            ("c4", 7, 3, 5, 1, 4, 6, -2), ("c3", 1, 1, 1, 1, 3, 0, 0), ("c2", 7, 4, 1, 3, 2, 7, -8)]
    rows = []
    allok = True
    for cid, a, s, b, r, c, d, v in rels:
        z1 = triangle(m[a], s, m[b], r)
        z2 = triangle(m[a], s - 20, m[b], r)
        ok1 = abs(z1 - m[c]) < 1e-12
        ok2 = abs(z2 - m[d] * cmath.exp(1j * math.pi * v / H)) < 1e-12
        allok &= ok1 and ok2
        U = Fr(s + r, 18)
        rows.append([cid, f"$m_{{{MASS_INDEX[a]}}}m_{{{MASS_INDEX[b]}}}\\to m_{{{MASS_INDEX[c]}}}$",
                     f"$\\frac{{{U.numerator if U.numerator > 1 else ''}\\pi}}{{{U.denominator}}}$",
                     "vacuum" if d == 0 else f"$m_{{{MASS_INDEX[d]}}}$", "✓" if ok1 and ok2 else "✗"])
    out.table(["relation", "first channel", "$U$", "second channel", "check"], rows)
    out.check("both mass triangles hold for all six constructing relations", allok)

@claim("orbits", "masses", r"The rotations from the Coxeter orbits of the $E_7$ roots",
       r"\beta_{a,u}\mapsto\frac{f_a}{f_7}\,e^{i\pi u/18},\qquad u\equiv\epsilon_a\pmod 2,\qquad "
       r"\epsilon_{2,3,5,7}=0,\ \ \epsilon_{1,4,6}=1",
       how=r"The $E_7$ analogue of \eqref{eq:E8-orbits}. The Coxeter element $w$ has order 18 and splits the 126 roots into seven orbits, "
           r"one for each node, with $\beta_{a,u+2}=w\,\beta_{a,u}$. The projection to the Coxeter plane is exact, in "
           r"$\mathbb Z[x]/\Phi_{36}(x)$ with $x=e^{i\pi/18}$. Sending $\lambda\to-\lambda$ is a shift of $u$ by 20 and gives "
           r"$T_a(u+20)=J^{n_a}T_a(u)$, with $n_a=1$ for $a=2,5,7$. A fusing relation "
           r"$T_a(u+s)\,T_b(u-r)=T_c(u)+J^{n_a}\,T_d(u+v)$ is then two sums of roots: $\beta_{a,u+s}+\beta_{b,u-r}=\beta_{c,u}$, and "
           r"$\beta_{a,u+s-20}+\beta_{b,u-r}=\beta_{d,u+v}$, which is zero when the second term is $1$ or $J$. The factor $J$ of the "
           r"second term is that of the first factor turned by 20 steps. The sums are checked as integer vectors at every "
           r"$u\equiv\epsilon_c$, for the six constructing relations and for \eqref{eq:E7-TIMrel5}.",
       paper=('eq:E7-construction', 'eq:E7-TIMrel5', 'tab:E7nodes'))

def orbits(ctx, out):
    import flint
    from .coxeter import figure
    X, phi = flint.fmpz_poly([0, 1]), flint.fmpz_poly.cyclotomic(36)
    w = lambda k: X ** (k % 36) % phi                                  # e^{i pi k/18}
    c = lambda k: w(k) + w(-k)                                         # 2 cos(pi k/18)
    V = range(1, 8)
    m = {7: w(0), 1: c(5), 2: c(2), 6: c(1), 3: c(1) * c(5) % phi, 5: c(2) * c(4) % phi, 4: c(1) * c(2) % phi}
    out.check(r"$2\cos\frac{\pi}{18}f_a=\sum_bI_{ab}f_b$ for the closed forms of $f_a/f_7$, exactly",
              all((c(1) * m[a] - sum((m[b] for b in NBR[a]), flint.fmpz_poly([]))) % phi == 0 for a in V))
    # simple root alpha_a -> m_a for eps_a = 0 and -w^{-1} m_a for eps_a = 1: the Coxeter element then rotates by w^2
    proj = lambda x: sum((x[a - 1] * m[a] * (-w(-1) if PARITY[a] else 1) for a in V), flint.fmpz_poly([])) % phi
    def reflect(x, a):
        y = list(x); y[a - 1] = sum(y[b - 1] for b in NBR[a]) - y[a - 1]
        return tuple(y)
    def step(x):
        for p in (1, 0):
            for a in V:
                if PARITY[a] == p: x = reflect(x, a)
        return x
    table, projected = {}, True
    for a in V:
        v = tuple(int(a == b) for b in V)
        if PARITY[a]: v = tuple(-z for z in step(v))
        start = v
        for u in range(PARITY[a], 36, 2):
            projected &= proj(v) == m[a] * w(u) % phi
            table[a, u] = v
            v = step(v)
        assert v == start
    roots = set(table.values())
    out.check(r"seven disjoint Coxeter orbits of length 18, with projections $\frac{f_a}{f_7}e^{i\pi u/18}$", projected and len(roots) == 126)
    out.check("they are all the roots: the set is closed under the simple reflections", all(reflect(v, a) in roots for v in roots for a in V))
    rel = [("eq:E7c6", (7, 1, 7, 1, 6, 0, 0)), ("eq:E7c1", (7, 5, 7, 5, 1, 1, -10)), ("eq:E7c5", (7, 2, 6, 1, 5, 7, -2)),
           ("eq:E7c4", (7, 3, 5, 1, 4, 6, -2)), ("eq:E7c3", (1, 1, 1, 1, 3, 0, 0)), ("eq:E7c2", (7, 4, 1, 3, 2, 7, -8)),
           ("eq:E7-TIMrel5", (1, 4, 1, 4, 6, 1, -10))]
    root = lambda a, u: table[a, u % 36] if a else (0,) * 7
    plus = lambda x, y: tuple(i + j for i, j in zip(x, y))
    sums = [ok for _, (a, s, b, r, c1, d, v) in rel for u in range(PARITY[c1], 36, 2)
            for ok in (plus(root(a, u + s), root(b, u - r)) == root(c1, u), plus(root(a, u + s - 20), root(b, u - r)) == root(d, u + v))]
    out.check("both terms of the seven relations are sums of roots, at every $u$ (252 identities)", len(sums) == 252 and all(sums))
    out.html(figure(table, proj, rel),
             r"The 126 roots in the Coxeter plane. Each ring is the orbit of one node, with radius $f_a/f_7=m_i/m_1$. Choose a fusing relation: "
             r"the arrows are its roots at $u=\epsilon_c$. Blue: the sum of roots for the first term. Orange: the one for the second term. "
             r"Black: the root of the second factor, which both share.")

@claim("scan77", "masses", "Reducibility of $\\mathcal D_\\sigma\\mathcal D_\\sigma$: the poles of $S_{11}$",
       r"\mathcal D_\sigma(e^{i\pi s/20}\lambda)\,\mathcal D_\sigma(\lambda)\ \text{reducible}\iff s\in\{\pm2,\pm10,\pm18,\pm30\}\ (\mathrm{mod}\ 40)",
       how=r"The fused representation is one-dimensional at each of $1,\epsilon,\epsilon',\epsilon''$. Such a representation of the "
           r"chain is irreducible exactly when all six arrows are non-zero, so the scan is a proof. $s=\pm2$ and $\pm10$ are the poles "
           r"of $S_{11}$ at $\theta=\frac{i\pi}{9},\frac{5i\pi}{9}$ (channels $m_4$, $m_2$); $\pm18,\pm30$ are their images under $J$.",
       paper=('TIMrel3', 'TIMrel1'))

def scan77(ctx, out):
    red = []
    rows = []
    for s in range(40):
        Z = fuse(ctx.X.shift(s), ctx.X)
        zero = [k for k, M in Z.h.items() if M.m * M.n and M.is_zero()]
        assert tuple(Z.dims) == (1, 1, 1, 1, 0, 0)
        if zero:
            red.append(s)
            rows.append([str(s), ", ".join(f"$h_{{{CAT.tex[t]}{CAT.tex[q]}}}=0$" for t, q in zero)])
    out.table(["$s$", "vanishing arrow"], rows, "reducible values")
    out.check(r"reducible exactly at $s\in\{2,10,18,22,30,38\}$", red == [2, 10, 18, 22, 30, 38])

@claim("scan71", "masses", "$\\mathcal D_\\sigma$ inside $\\mathcal D_\\sigma\\mathcal D_{1+\\epsilon}$: the poles of $S_{12}$",
       r"T_7(s)\,T_1(0)\supset T_7(t)\ \text{(as sub or quotient)}\iff (s,t)\in\{(7,15),(13,5),(27,35),(33,25)\}",
       how=r"A scan over all $s,t$ modulo 40 of $\dim\mathrm{Hom}$ in both directions (modulo a prime: an upper bound, so the "
           r"zeros are proofs; the four hits are certified by the constructing relation c2 and its images). $s=7,13$ are the poles "
           r"of $S_{12}$ in the channels $m_3$ and $m_1$; $27\equiv-13$ and $33\equiv-7$.", cost="slow",
       paper=())

def scan71(ctx, out):
    ctx.require(1)
    hits = []
    for s in range(40):
        Z = fuse(ctx.X.shift(s), ctx.T[1])
        for t in range(40):
            R = ctx.X.shift(t)
            if G.hom_dim(R, Z) or G.hom_dim(Z, R): hits.append((s, t))
    out.text("hits: " + ", ".join(f"$(s,t)=({s},{t})$" for s, t in hits))
    out.check(r"exactly the four separations $\pm7,\pm13$", hits == [(7, 15), (13, 5), (27, 35), (33, 25)])

def _det(M):
    n = M.m
    E = [[M.entry(i, j) for j in range(n)] for i in range(n)]
    def d(rows, cols):
        if len(rows) == 1: return E[rows[0]][cols[0]]
        s = F40.zero()
        for k, c in enumerate(cols):
            term = E[rows[0]][c] * d(rows[1:], cols[:k] + cols[k + 1:])
            s = s + term if k % 2 == 0 else s - term
        return s
    return d(list(range(n)), list(range(n)))
def _tr(M): return sum((M.entry(i, i) for i in range(M.m)), F40.zero())

def _unit(x, u):
    t = felem_latex(x)
    if t == "1": return u
    if t == "-1": return "-" + u
    if any(op in t[1:] for op in "+-"): t = r"\big(" + t + r"\big)"
    return t + r"\," + u

def invariants(ctx):
    """gauge-invariant data at u = 0 (lambda = 1): chain nodes in units of mu_1(T_1) = C lambda^2"""
    ctx.require(*range(1, 7))
    c = ctx.T[1].h[(0, 1)].entry(0, 0) * ctx.T[1].h[(1, 0)].entry(0, 0)
    out = {}
    for a in range(1, 8):
        R = ctx.T[a]
        if a in (2, 5, 7):
            L = R.h[(4, 4)]
            out[a] = [(r"h_{\sigma\sigma}" if L.m == 1 else r"\mathrm{tr}\,h_{\sigma\sigma}", _unit(_tr(L), r"\lambda"))]
            if L.m == 2: out[a].append((r"\det h_{\sigma\sigma}", _unit(_det(L), r"\lambda^2")))
        else:
            t1 = R.h[(0, 1)] * R.h[(1, 0)]
            row = [(r"\mathrm{tr}\,t_1", _unit(_tr(t1) / c, r"C\lambda^2"))]
            if t1.m == 2: row.append((r"\det t_1", _unit(_det(t1) / (c * c), r"C^2\lambda^4")))
            out[a] = row
    return out

@claim("data", "masses", "Gauge-invariant coupling data",
       r"\mathcal D_{\sigma+\sigma'}:\ h_{\sigma\sigma}=\varphi\lambda,\qquad "
       r"t_1=h_{1\epsilon}h_{\epsilon1}:\ C\lambda^2,\ 2C\lambda^2,\ \sqrt{5+2\sqrt5}\,C\lambda^2\ \ (\text{nodes }1,6,3)",
       how=r"At $u=0$. The loop $h_{\sigma\sigma}$ is normalised as in $\mathcal D_\sigma(\lambda)$; on the chain, "
           r"$t_1=h_{1\epsilon}h_{\epsilon1}$ is given in units of the coupling $C\lambda^2$ of $T_1(0)=\mathcal D_{1+\epsilon}(C\lambda^2)$. "
           r"Traces and determinants are invariant under changes of basis, and these ratios do not depend on the normalisation "
           r"of the defect fields.",
       paper=('eq:E7-T16',))

def data(ctx, out):
    inv = invariants(ctx)
    rows = [[str(a), f"${content(CONTENT[a])}$", ", ".join(f"${k}={v}$" for k, v in inv[a])] for a in NODES]
    out.table(["node", "defect", "invariants at $u=0$"], rows)
    phi = W(4) + W(-4)
    out.check(r"$h_{\sigma\sigma}(T_2)=\varphi$", ctx.T[2].h[(4, 4)].entry(0, 0) == phi)
    c = ctx.T[1].h[(0, 1)].entry(0, 0) * ctx.T[1].h[(1, 0)].entry(0, 0)
    t3 = _tr(ctx.T[3].h[(0, 1)] * ctx.T[3].h[(1, 0)]) / c
    out.check(r"$t_1(T_3)^2=(5+2\sqrt5)\,(C\lambda^2)^2$", t3 * t3 == F40.const(5) + (W(4) + W(-4)) * 4 - 2)

# ----------------------------------------------------------------------------------------------
# 5. sub-leading defects: multiplicities
# ----------------------------------------------------------------------------------------------
section("frieze", "Multiplicities of sub-leading defects",
    r"In the sector $S_n=(\frac{n\pi}{20},\frac{(n+1)\pi}{20})$ of $\theta=\arg\lambda$, "
    r"$T_a\sim\sum_{b\in\mathcal B_a[n]}e^{f_7b\,\lambda^{10/9}}\,(A_b\,\mathcal D_1+B_b\,J)$ with $J=\mathcal D_{\epsilon''}$ and "
    r"$f_7>0$ as in \eqref{eq:E7-leading} (the analogue of the expansion \eqref{Ising_sub_exp2} for $E_8$): "
    r"the IR defects are $\mathcal D_1$ and $J$, and the twist $J^{n_a}$ of the T-system feeds $J$ into the expansion. "
    r"Setting every exponential to 1 is a ring map, so the total IR defect $T_a[n]=\sum_b(A_b+B_bJ)\in\mathbb N[\mathbb Z_2]$ "
    r"obeys the twisted T-system $T_a[n+1]\,T_a[n-1]=J^{n_a}+\prod_{b\sim a}T_b[n]$, seeded by $T_a[-1]=T_a[0]=1$: only the "
    r"leading exponential, with IR defect $\mathcal D_1$, in the two sectors next to $\lambda>0$. On states with $J=+1$ this is "
    r"the $E_7$ frieze with two adjacent columns of 1's; with $J=-1$ the twist changes signs and entries can vanish. Since "
    r"$\mathcal D_{X_a}(-\lambda)=J^{n_a}\mathcal D_{X_a}(\lambda)$, $\theta\in(0,\pi)$ is a full period: it is the whole circle "
    r"of $\lambda^2$, the coupling of $\mathcal D_{1+\epsilon}$.")

def _towers_solution(ctx):
    from . import towers as TW
    if getattr(ctx, "towers", None) is None: ctx.towers = TW.solve()
    return ctx.towers

@claim("frieze", "frieze", "The multiplicities form a twisted $E_7$ frieze over $\\mathbb Z[\\mathbb Z_2]$",
       r"\begin{gathered}T_a[n+1]\,T_a[n-1]=J^{n_a}+\prod_{b\sim a}T_b[n],\qquad T_a[-1]=T_a[0]=1,\\"
       r"T_a[n+20]=J^{n_a}\,T_a[n],\qquad T_a[19-n]=J^{n_a}\,T_a[n]\end{gathered}",
       how=r"$T_a[n]=A+BJ$ is the sum of the IR defects of the exact solution in (towers), i.e. its value at $e^b=1$; it is "
           r"computed in the two sectors $J=\pm1$ (giving $A\pm B$) and recombined. The mesh rule is then checked in "
           r"$\mathbb Z[\mathbb Z_2]$, and the $J=+1$ row is compared with the $E_7$ frieze generated from 1's by exact integer "
           r"recursion. Note that $T_a[n]$ cannot be generated by recursion in $\mathbb Z[\mathbb Z_2]$ alone: $1+J$ is a zero "
           r"divisor, and in the sector $J=-1$ entries vanish (e.g. $T_7[1]=1+J$).",
       paper=("sec:E7", "sec:conclusions"))

def frieze(ctx, out):
    from . import towers as TW
    S = _towers_solution(ctx)
    K = TW.counts(S)
    out.check(r"$A,B$ are non-negative integers in every entry", S["integral"])
    out.check(r"mesh rule $T_a[n+1]T_a[n-1]=J^{n_a}+\prod_bT_b[n]$ in $\mathbb Z[\mathbb Z_2]$, $n=0,\dots,19$", TW.mesh_ok(K))
    tw = lambda a: (0, 1) if TWIST[a] else (1, 0)
    out.check(r"period: $T_a[19]=T_a[20]=J^{n_a}$", all(K[a][19] == tw(a) and K[a][20] == tw(a) for a in range(1, 8)))
    out.check(r"reflection: $T_a[19-n]=J^{n_a}T_a[n]$",
              all(K[a][19 - n] == ((K[a][n][1], K[a][n][0]) if TWIST[a] else K[a][n]) for a in range(1, 8) for n in range(20)))
    t = {a: {-1: 1, 0: 1} for a in range(1, 8)}
    for n in range(0, 20):
        for a in range(1, 8):
            t[a][n + 1] = (1 + math.prod(t[b][n] for b in NBR[a])) // t[a][n - 1]
    out.check(r"$J=+1$: $A+B$ is the $E_7$ frieze generated from two columns of 1's (period 20)",
              all(sum(K[a][n]) == t[a][n] for a in range(1, 8) for n in range(21)))
    out.table(["$n$"] + [f"$T_{a}$" for a in NODES],
              [[str(n)] + [f"${TW.zz2_text(K[a][n])}$" for a in NODES] for n in range(20)],
              r"$T_a[n]=A+BJ$ in the sectors $n=0,\dots,19$ (columns ordered by mass)")

# ----------------------------------------------------------------------------------------------
# 6. sub-leading towers in 3d
# ----------------------------------------------------------------------------------------------
section("towers", "Sub-leading towers in 3d",
    r"With $\omega=e^{i\pi/18}$ (one sector multiplies $\lambda^{10/9}$ by $\omega$) and "
    r"$y_a[n]=\sum_{b\in\omega^n\mathcal B_a[n]}e^b(A_b+B_bJ)$, the twisted T-system reads "
    r"$y_a[n+1]\,y_a[n-1]=J^{n_a}+\prod_{c\sim a}y_c[n]$ over $\mathbb N[\mathbb Z_2][\mathbb C]$, with the seed "
    r"$\mathcal B_a[-1]=\mathcal B_a[0]=\{f_a/f_7\}$, IR defect $\mathcal D_1$, $f_a/f_7=m_{i(a)}/m_1$ \eqref{eq:E7-masses}. "
    r"The T-system is invariant under $T_a\to J\,T_a$ on nodes 2, 5, 7, so the other choice of seed "
    r"($J$ on those nodes) only multiplies their IR defects by $J$. In each sector $J=\pm1$ the system is solved exactly as "
    r"Laurent polynomials with integer coefficients in $u_c=y_c[-1]$, $v_c=y_c[0]$, specialised to "
    r"$u_c=e^{\omega^{-1}f_c/f_7}$, $v_c=e^{f_c/f_7}$. A tower $b$ is drawn as "
    r"$\theta\mapsto(\theta,\mathrm{Im}\,\mathcal E_b,\mathrm{Re}\,\mathcal E_b)$, "
    r"$\mathcal E_b(\theta)=-\frac{f_7}{f_a}\,b\,e^{10i\theta/9}$, for $\theta\in(0,\pi)$: the free energy density of the term "
    r"in units of $f_a$, since $|e^{f_7b\lambda^{10/9}}|=e^{-f_a\mathrm{Re}\,\mathcal E_b|\lambda|^{10/9}}$, so larger "
    r"$\mathrm{Re}\,\mathcal E_b$ means more suppressed. "
    r"On $\theta\in(\pi,2\pi)$ the picture repeats with the IR defects multiplied by $J^{n_a}$.")

def _cfmt(z): return f"{z.real:.4f}{z.imag:+.4f}i"

def _ir(k):
    """LaTeX of the IR defect A D_1 + B J"""
    parts = []
    if k[0]: parts.append(("" if k[0] == 1 else str(k[0])) + r"\mathcal D_1")
    if k[1]: parts.append(("" if k[1] == 1 else str(k[1])) + "J")
    return "$" + "+".join(parts) + "$"

@claim("towers", "towers", "The towers of $\\mathcal D_\\sigma$",
       r"\textstyle\bigcup_{n=0}^{19}\mathcal B_7[n]\ \text{has 49 elements: } b=1\ (\chi_{0,19},\ \mathcal D_1),\ "
       r"b=\omega^{16}=e^{-10\pi i/9}\ (\chi_{1,20},\ J),\ \text{and 47 sub-leading towers}",
       how=r"The march $n=1,\dots,20$ for all seven nodes in both sectors $J=\pm1$ is exact (Laurent polynomials, exact divisions; "
           r"$\mathbb Z[\mathbb C]$ is a domain, so the quotients are unique). Exponents are compared exactly in "
           r"$\mathbb Z[x]/\Phi_{36}(x)$. In each sector a tower's weight $A+JB$ may change only at a ray $\theta=r\pi/20$ where it is "
           r"phase-aligned with and subdominant to a tower $b'$ present on both sides, $(b'-b)\,\omega^r\in\mathbb R_{>0}$: tested "
           r"exactly for every change, including the jumps of the IR defect of a tower that stays. The eye inequalities are "
           r"sampled at 7 interior points of every sector. The other six nodes are tested in the same way.",
       paper=("sec:E7", "sec:conclusions"))

def towers(ctx, out):
    from . import towers as TW
    out.check(r"$\sum_{c\sim a}f_c=2\cos\frac{\pi}{18}\,f_a$, exactly in $\mathbb Z[\omega]$", TW.perron_frobenius_ok())
    S = _towers_solution(ctx)
    out.check(r"both sectors: 140 Laurent polynomials each, and the march closes: $y_a[19]=J^{n_a}u_a$, $y_a[20]=J^{n_a}v_a$",
              TW.closes(S["yp"], +1) and TW.closes(S["ym"], -1))
    out.check(r"$J=+1$: all coefficients positive; combined, $A,B\ge0$ integers", 
              all(int(c) > 0 for a in S["yp"] for n in S["yp"][a] for c in S["yp"][a][n][0].coeffs()) and S["integral"])
    out.check("distinct monomials give distinct exponents", S["injective"])
    C = S["C"]
    out.check(r"reflection $\mathcal B_a[19-n]=\omega^{16}\,\overline{\mathcal B_a[n]}$, IR defects times $J^{n_a}$",
              all(C[a][19 - n] == TW.reflect(C[a][n], a) for a in range(1, 8) for n in range(20)))
    T = TW.towers(C[7])
    blue, red = TW.MASS[7], TW.W
    out.check(r"49 towers: $b=1$ on $\chi_{0,19}$ with $\mathcal D_1$, $b=\omega^{16}$ on $\chi_{1,20}$ with $J$, 47 sub-leading",
              len(T) == 49 and T[blue] == [(n, (1, 0)) for n in range(19)] and T[red] == [(n, (0, 1)) for n in range(1, 20)])
    out.check("every tower is present on a contiguous range of sectors, with a constant IR defect", 
              TW.contiguous(T) and all(len({k for _, k in v}) == 1 for v in T.values()))
    kinds = {}
    for v in T.values(): kinds[v[0][1]] = kinds.get(v[0][1], 0) + 1
    mixed = [c for c, v in T.items() if v[0][1] == (1, 1)]
    cm = mixed[0] if len(mixed) == 1 else None
    out.check(r"IR defects: 24 towers with $\mathcal D_1$, 24 with $J$, one with $\mathcal D_1+J$: "
              r"$b=1+i\cot\frac{\pi}{18}$ on $\chi_{9,11}$, with $\mathcal E_b(\frac\pi2)=1/\sin\frac{\pi}{18}$ real; it is absent "
              r"for $J=-1$",
              kinds == {(1, 0): 24, (0, 1): 24, (1, 1): 1} and cm is not None and [n for n, _ in T[cm]] == [9, 10]
              and abs(TW.zval(cm) - complex(1, 1 / math.tan(math.pi / 18))) < 1e-12
              and TW.is_positive_real(TW.zmul(cm, TW.wpow(28)))
              and abs(TW.zval(TW.zmul(cm, TW.wpow(28))).real - 1 / math.sin(math.pi / 18)) < 1e-12)
    rows = []
    for J in (+1, -1):
        num, bad = TW.stokes(C[7], J)
        pts, badeye = TW.eye(T, 7, J)
        npres = sum(1 for v in T.values() if any(TW.weight(k, J) for _, k in v))
        out.check(f"$J={J:+d}$: {npres} towers; each of the {num} changes at a ray is phase-aligned with and subdominant to a "
                  f"tower present on both sides; inside the eye at all {pts} sample points", not bad and badeye == 0)
    for a in TW.NODES:
        Ta = TW.towers(C[a])
        kinds = {}
        for v in Ta.values():
            for k in {k for _, k in v}: kinds[k] = kinds.get(k, 0) + 1
        jumps = sum(1 for v in Ta.values() if len({k for _, k in v}) > 1)
        st = [TW.stokes(C[a], J) for J in (+1, -1)]
        ey = [TW.eye(Ta, a, J)[1] for J in (+1, -1)]
        ok = TW.contiguous(Ta) and not st[0][1] and not st[1][1] and ey == [0, 0]
        if a != 7:
            out.check(f"node {a}: {len(Ta)} towers, contiguous, Stokes rule and eye in both sectors", ok)
        rows.append([str(a), f"${content(CONTENT[a])}$", str(len(Ta)),
                     " / ".join(str(sum(c for k, c in kinds.items() if t(*k))) for t in
                                (lambda A, B: not B, lambda A, B: not A, lambda A, B: A and B)), _ir(max(kinds, key=sum)),
                     str(jumps), f"{st[0][0]} / {st[1][0]}", " / ".join(str(len(TW.least_suppressed(C[a], a, J))) for J in (1, -1))])
    out.table(["node", "defect", "towers", r"IR defect $A\mathcal D_1$ / $BJ$ / both", "largest IR defect", "IR defect jumps", "changes at rays ($J=\\pm1$)", "least suppressed ($J=\\pm1$)"],
              rows)
    col = TW.least_suppressed(C[7], 7, +1)
    out.text(f"For $J=+1$, {len(col)} sub-leading towers of $\\mathcal D_\\sigma$ are, somewhere in their window, the least "
             "suppressed after blue and red; they are coloured in the plot:")
    out.table(["", "$b$", "window", "IR defect"],
              [[str(k + 1), _cfmt(TW.zval(c)), f"$\\chi_{{{T[c][0][0]},{T[c][-1][0] + 1}}}$",
                _ir(T[c][0][1])]
               for k, c in enumerate(col)])
