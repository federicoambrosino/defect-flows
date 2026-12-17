r"""
claims.py -- the computational statements of the paper about the E8 T-system (sections labelled sec:E8_1 and
sec:E8_2, and appendix sec_Appendix_Ising), each with the code that checks it. Paper references are LaTeX labels:
the `paper` argument of @claim and \eqref{...} / \ref{...} in the texts; the website shows them as numbers.

Every claim is a function  f(ctx, out)  registered with @claim(...).  The decorator stores the
statement (LaTeX), a short explanation of why the computation proves it, and the paper label;
the web page shows these next to the source of f and its output.  ctx holds the eight defects at
the reference coupling lambda = 1; out is a Report.
"""
from collections import OrderedDict
import math, cmath, random
from fractions import Fraction as Fr
import numpy as np
import flint

from .arith import QW, QMat, ONE, ZETA, SQRT2
from .quiver import Rep, ARROWS, VNAME, fuse, fuse_all, fundamental, unit, channels_latex, content_latex
from .morphisms import find_ses, find_iso, find_isomorphism, hom_dim, verify_identity, verify_iso
from .pretty import qw_latex, mat_latex, defect_latex, coupling_latex
from .e8 import (NBR, NBR_ORDER, CONTENT, MASS_INDEX, MASS_CLOSED, PARITY, E8_EDGES,
                 masses, fusing_angle_ok)
from .report import Report

if not __debug__:
    raise RuntimeError("E8 certificates require Python assertions. Run without -O or -OO.")

# ----------------------------------------------------------------------------------------------
# registry
# ----------------------------------------------------------------------------------------------
SECTIONS = OrderedDict()
CLAIMS = OrderedDict()

def section(id, title, intro):
    SECTIONS[id] = {"id": id, "title": title, "intro": intro}

class Claim:
    def __init__(self, fn, **kw):
        self.fn = fn
        self.__dict__.update(kw)

def claim(id, section, title, statement, paper=None, how="", live=True, cost="fast", params=None):
    """register a check.  live=False: too heavy for the browser (run with run_all.py)."""
    def deco(fn):
        CLAIMS[id] = Claim(fn, id=id, section=section, title=title, statement=statement,
                           paper=(paper,) if isinstance(paper, str) else tuple(paper or ()),
                           how=how, live=live, cost=cost, params=params or {})
        return fn
    return deco

PROVIDER = {7: "c7", 6: "c6", 5: "c5", 4: "c4", 1: "c1", 3: "c3", 2: "c2"}

class Context:
    """the eight defects at the reference coupling lambda = 1, filled in by the constructing relations"""
    def __init__(self):
        self.X = fundamental()          # D_{1+sigma}(lambda) at lambda = 1
        self.T = {8: self.X}
        self.ses = {}
    def require(self, *nodes):
        for a in nodes:
            if a not in self.T:
                report = Report(echo=False)
                CLAIMS[PROVIDER[a]].fn(self, report)
                if not report.ok or a not in self.T:
                    raise AssertionError(f"construction of node {a} failed")

def D(node, u=None):
    """LaTeX symbol of the defect at a node, D_{content}(zeta^{u/2} lambda)"""
    return defect_latex(content_latex(CONTENT[node]), u)

# ----------------------------------------------------------------------------------------------
# 1. quiver representations and fusion
# ----------------------------------------------------------------------------------------------
section("fusion", "Defects as quiver representations, and their fusion",
    r"A defect $\mathcal D_X(\lambda)$ of the $(1,2)$-perturbed Ising model is given by a representation "
    r"$X=(V_1,V_\sigma,V_\epsilon;\,h_{1\sigma},h_{\sigma1},h_{\sigma\epsilon},h_{\epsilon\sigma})$ of the quiver "
    r"$1\rightleftarrows\sigma\rightleftarrows\epsilon$, with $h_{ab}:V_b\to V_a$. The defect operator only depends on the "
    r"isomorphism class of $X$, i.e. it is invariant under $h_{ab}\to g_a h_{ab} g_b^{-1}$, and in perturbation theory it "
    r"depends on the couplings only through traces of closed paths, that is of words in "
    r"$t_1=h_{\sigma1}h_{1\sigma}$ and $t_\epsilon=h_{\sigma\epsilon}h_{\epsilon\sigma}$. "
    r"Fusion is the operation \eqref{fusion_couplings} on representations. If $0\to S\to Z\to Q\to0$ is exact, the arrows of $Z$ are block "
    r"triangular in an adapted basis and $\mathcal D_Z=\mathcal D_S+\mathcal D_Q$: every fusion relation on this page is "
    r"established as an exact sequence. The map certificates use exact arithmetic over $K=\mathbb Q(w)$, $w=\zeta^{1/2}=e^{i\pi/16}$.")

@claim("fund", "fusion", "The fundamental defect, rotations of the coupling, and homogeneity",
       r"\begin{gathered}\mathcal D_{1+\sigma}(\lambda):\ V=(\mathbb C,\mathbb C,0),\ h_{1\sigma}=1,\ h_{\sigma1}=\lambda,\\"
       r"T(u)=\mathcal D_{1+\sigma}(\zeta^{u/2}\lambda),\qquad (A\otimes B)^{(c)}\cong A^{(c)}\otimes B^{(c)}\end{gathered}",
       paper=('fusion_couplings', 'eq:Tdef'),
       how=r"Under $h_{ab}\to g_ah_{ab}g_b^{-1}$ only $t_1=h_{\sigma1}h_{1\sigma}=\lambda$ is invariant, so "
           r"$h_{1\sigma}=1$ fixes the gauge. A closed path of length $2\ell$ contains $\ell$ arrows into $\sigma$; "
           r"multiplying those arrows by $c$ (the representation $X^{(c)}$) therefore realises $\lambda\to c\lambda$, and "
           r"$T(u)$ is $X^{(w^u)}$. Fusion is linear in the arrows of each factor, which gives the homogeneity "
           r"$(A\otimes B)^{(c)}\cong A^{(c)}\otimes B^{(c)}$: a relation proved at $\lambda=1$ holds for all $\lambda$. "
           r"It is checked here with certified isomorphisms, including a reducible product.")
def fund(ctx, out):
    X = ctx.X
    t1 = [X.shift(u).loops_sigma()[0].entry(0, 0) for u in range(33)]
    out.check(r"the loop $t_1$ of $T(u)$ is $w^u$ (at $\lambda=1$), and $T(u+32)=T(u)$",
              all(t1[u] == QW.w(u) for u in range(33)))
    for (u, v, c) in [(0, 5, 3), (1, -4, 7), (1, -1, 5)]:
        lhs = fuse(X.shift(u), X.shift(v)).shift(c)          # (T(u) T(v))^(c)
        rhs = fuse(X.shift(u + c), X.shift(v + c))           # T(u+c) T(v+c)
        iso = find_iso(lhs, rhs, "homogeneity")              # certified isomorphism
        out.check(rf"$(T({u})\,T({v}))^{{(w^{{{c}}})}}\cong T({u + c})\,T({v + c})$", iso is not None)
    out.rep(X, r"$\mathcal D_{1+\sigma}(\lambda)$ at $\lambda=1$")

@claim("fusion11", "fusion", "Fusion of two fundamental defects",
       r"\begin{gathered}\mathcal D_{1+\sigma}(\lambda)\mathcal D_{1+\sigma}(\mu):\quad "
       r"f_{1\sigma}=\begin{pmatrix}1&1\\\lambda&\zeta^{-1}\mu\end{pmatrix},\quad "
       r"f_{\sigma1}=\begin{pmatrix}\mu&\frac{1}{\sqrt2}\\\lambda&\frac{\zeta}{\sqrt2}\end{pmatrix},\\ "
       r"f_{\sigma\epsilon}=\frac{1}{\sqrt2}\begin{pmatrix}1\\\zeta^{-3}\end{pmatrix},\quad "
       r"f_{\epsilon\sigma}=\begin{pmatrix}\lambda&\zeta^3\mu\end{pmatrix}\end{gathered}",
       paper=('gen_fus_I',),
       how=r"The fused spaces are $V_1=(1,1)\oplus(\sigma,\sigma)$, $V_\sigma=(1,\sigma)\oplus(\sigma,1)$, "
           r"$V_\epsilon=(\sigma,\sigma)$, and \eqref{fusion_couplings} gives the arrows (unitary gauge; the paper's gauge has "
           r"$f_{\sigma\epsilon}/2$). Every entry is affine in $(\lambda,\mu)$, so equality at three non-collinear "
           r"points proves the identity for all $\lambda,\mu$.")
def fusion11(ctx, out):
    for lam, mu in [(Fr(3, 7), Fr(-5, 2)), (Fr(2), Fr(1, 3)), (Fr(-1), Fr(4))]:
        l, m = QW(lam), QW(mu)
        Z = fuse(fundamental(l), fundamental(m))
        expected = {(0, 1): [[1, 1], [l, ZETA.inv() * m]],
                    (1, 0): [[m, SQRT2.inv()], [l, ZETA / SQRT2]],
                    (1, 2): [[SQRT2.inv()], [QW.w(-6) / SQRT2]],
                    (2, 1): [[l, QW.w(6) * m]]}
        ok = all((Z.h[k] - QMat.from_entries(M)).is_zero() for k, M in expected.items())
        out.check(rf"fused arrows agree at $(\lambda,\mu)=({lam},{mu})$", ok)
    Z = fuse(ctx.X, ctx.X.shift(4))
    out.math(r"\quad ".join(channels_latex(Z)[u] for u in range(3)), "channels of the fused representation")
    out.rep(Z, r"$\mathcal D_{1+\sigma}(\lambda)\mathcal D_{1+\sigma}(\zeta^2\lambda)$ at $\lambda=1$ (product basis)")

@claim("t0", "fusion", "The fused couplings at the reducible point",
       r"\begin{gathered}\mu=\zeta\lambda:\quad f_{\sigma1}f_{1\sigma}=\Lambda\,t_1^{(0)},\quad f_{\sigma\epsilon}f_{\epsilon\sigma}=\Lambda\,t_\epsilon^{(0)},"
       r"\quad \Lambda=\zeta^{1/2}\lambda,\\ t_1^{(0)}=\zeta^{-1/2}\begin{pmatrix}\zeta+2^{-1/2}&\zeta+2^{-1/2}\\1+\zeta 2^{-1/2}&1+\zeta 2^{-1/2}\end{pmatrix},"
       r"\quad t_\epsilon^{(0)}=\frac{\zeta^{-1/2}}{2\sqrt2}\begin{pmatrix}1&i\\\zeta^{-3}&\zeta\end{pmatrix}\end{gathered}",
       paper=('t1teps0', '1+2+1 defect app'),
       how=r"In the paper's gauge ($f_{\sigma\epsilon}\to f_{\sigma\epsilon}/2$) the loops of the fused representation at "
           r"$\mu=\zeta\lambda$ are compared with the matrices \eqref{t1teps0} of appendix \ref{sec_Appendix_Ising}. Both sides are polynomials of degree "
           r"at most 2 in $\lambda$, so three values of $\lambda$ prove the identity.")
def t0(ctx, out):
    t10 = QMat.from_entries([[ZETA + SQRT2.inv(), ZETA + SQRT2.inv()],
                             [ONE + ZETA / SQRT2, ONE + ZETA / SQRT2]]).scale(QW.w(-1))
    te0 = QMat.from_entries([[1, QW.w(8)], [QW.w(-6), ZETA]]).scale(QW.w(-1) / (SQRT2 * 2))
    for lam in [Fr(2, 3), Fr(-3, 5), Fr(7, 4)]:
        l = QW(lam)
        Z = fuse(fundamental(l), fundamental(ZETA * l)).to_paper_gauge()
        t1, te = Z.loops_sigma()
        Lam = QW.w(1) * l
        out.check(rf"$t_1=\Lambda\,t_1^{{(0)}}$ and $t_\epsilon=\Lambda\,t_\epsilon^{{(0)}}$ at $\lambda={lam}$",
                  (t1 - t10.scale(Lam)).is_zero() and (te - te0.scale(Lam)).is_zero())

@claim("appendix", "fusion", "Both changes of basis in Appendix B",
       r"U_1^{-1}t_i^{(0)}U_1=t_i^{(1)},\qquad U_2t_i^{(0)}=t_i^{\rm rev}U_2",
       paper=("sim_tr1", "sim_tr2", "t1teps0"),
       how=r"Fuse at the two centred couplings in both orders. Eliminate the square root $T$ "
           r"using $T^2=\tau$ and check the two intertwining equations for each invertible matrix. "
           r"The radical equations are exact. Numerical signs only identify the branches.")
def appendix(ctx, out):
    w = QW.w
    z=w(2)
    I=w(8)
    h=w(4)+w(-4)
    sn=(z-w(-2))/(2*I)
    a=h*(z+w(-2))/2
    cos=(w(1)+w(-1))/2
    tau=2*(a-1)  # T^2 = tau, T positive
    def mat(a,b,c,d,f=1):return QMat.from_entries([[a,b],[c,d]]).scale(QW(1)*f)
    def det(A):return A.entry(0,0)*A.entry(1,1)-A.entry(0,1)*A.entry(1,0)
    def equal(A,B):assert (A-B).is_zero()
    def loops(lam,mu):
        return fuse(fundamental(lam), fundamental(mu)).to_paper_gauge().loops_sigma()
    A,B=loops(w(-1),w(1))
    C,D=loops(w(1),w(-1))
    equal(A,mat(z+h/2,z+h/2,1+z/h,1+z/h,w(-1)))
    equal(B,mat(1,I,w(-6),z,w(-1)/(2*h)))
    equal(C,mat(w(-2)+h/2,w(-2)+w(-4)/h,1+z/h,1+w(-2)/h,w(1)))
    equal(D,mat(1,w(4),w(-6),w(-2),w(1)/(2*h)))
    out.check("Both orders agree entry by entry and the reversed epsilon loop has rank one",
              det(D) == 0 and not D.is_zero())
    u=(2*z+h)/(2+z*h)
    kappa=cos/((2*a-1)*h)
    k=-kappa*(1+u)/(B.entry(0,0)-B.entry(0,1)+B.entry(1,0)-B.entry(1,1))
    r2=k*k*tau
    den=-5+I+4*w(10)+2*I*h-z*h+2*h*w(14)
    b=w(-6)*(60-16*h+(44-21*h)/sn)/(den*den)
    # U1=U0 diag(1,T). Conjugate the target by diag(1,T) so both equations are over Q(w).
    U0=mat(u,k,1,-k)
    equal(A*U0,U0*mat((2+h)*cos,0,0,0))
    equal(B*U0,U0*mat(1,-1,-tau,tau,kappa))
    out.check("First change of basis and its fourth-root equation", det(U0) != 0 and r2*r2 == b)
    c=(D.entry(0,0)-B.entry(0,0))/(B.entry(1,0)-D.entry(0,1))
    V=mat(1,c,c,z)
    assert det(V)!=0
    assert c*c==w(-30)*(2-h-h*sn)
    equal(V*A,C*V)
    equal(V*B,D*V)
    out.check("Second change of basis and its square-root equation", det(V) != 0 and c*c == w(-30)*(2-h-h*sn))
    root = k.to_complex() * tau.to_complex().real**0.5
    out.check("Numerical branch markers", root.real > 0 > root.imag and (c*w(15)).to_complex().real > 0)

@claim("commute", "fusion", "The defects commute",
       r"\begin{gathered}\mathcal D_{1+\sigma}(\lambda)\mathcal D_{1+\sigma}(\mu)\cong\mathcal D_{1+\sigma}(\mu)\mathcal D_{1+\sigma}(\lambda)"
       r"\ \text{ for }\ \mu/\lambda\notin\{\zeta^{\pm1},\zeta^{\pm6}\},\\ [\mathcal D_{1+\sigma}(\lambda),\mathcal D_{1+\sigma}(\mu)]=0\end{gathered}",
       paper=('eq:E8-Tsystem',),
       how=r"With $A=f_{1\sigma}$, $A'$ the same for the opposite order, $a=\det A$, $\Delta=\zeta^6\lambda-\mu$ and "
           r"$P=\begin{pmatrix}(\zeta^6-1)\lambda&\zeta^3(\lambda-\mu)\\\zeta^3(\lambda-\mu)&(\zeta^6-1)\mu\end{pmatrix}$, "
           r"the maps $S_1=A'P\,\mathrm{adj}A$, $S_\sigma=aP$, $S_\epsilon=a\Delta$ intertwine the two fusions. The residuals "
           r"have degree at most 4 in each variable, so a $5\times5$ grid proves the identity. "
           r"$\det P=\Delta\Delta'$ shows that $S$ is invertible away from the four ratios; the defect operators then "
           r"agree on an open set, hence everywhere.")
def commute(ctx, out):
    h = QW.w(6)                                   # zeta^3
    vals = [QW(Fr(k, 3)) for k in (1, 2, 4, 5, 7)]
    ok_int, ok_det = True, True
    for lam in vals:
        for mu in vals:
            Z, Zp = fuse(fundamental(lam), fundamental(mu)), fuse(fundamental(mu), fundamental(lam))
            A, Ap = Z.h[(0, 1)], Zp.h[(0, 1)]
            a = A.entry(0, 0) * A.entry(1, 1) - A.entry(0, 1) * A.entry(1, 0)
            adjA = QMat.from_entries([[A.entry(1, 1), -A.entry(0, 1)], [-A.entry(1, 0), A.entry(0, 0)]])
            Delta = h * h * lam - mu
            P = QMat.from_entries([[(h * h - 1) * lam, h * (lam - mu)], [h * (lam - mu), (h * h - 1) * mu]])
            S = {0: Ap * P * adjA, 1: P.scale(a), 2: QMat.from_entries([[a * Delta]])}
            ok_int &= all((Zp.h[(t, s)] * S[s] - S[t] * Z.h[(t, s)]).is_zero() for (t, s) in ARROWS)
            detP = P.entry(0, 0) * P.entry(1, 1) - P.entry(0, 1) * P.entry(1, 0)
            ok_det &= detP == (h * h * lam - mu) * (h * h * mu - lam)
    out.check(r"$S$ intertwines the two fusions on the $5\times5$ grid (an identity in $\lambda,\mu$)", ok_int)
    out.check(r"$\det P=\Delta\Delta'$: $S$ is invertible unless $\mu/\lambda\in\{\zeta^{\pm1},\zeta^{\pm6}\}$", ok_det)

# ----------------------------------------------------------------------------------------------
# 2. construction of the eight defects
# ----------------------------------------------------------------------------------------------
section("construction", "Eight defects from seven fusion relations",
    r"Starting from $X_8=\mathcal D_{1+\sigma}$, seven fusion relations define the other seven defects "
    r"(Bourbaki labels). In each, the fused representation $Z$ contains a unique sub-defect $S$ "
    r"($\mathrm{Hom}(S,Z)\cong\mathbb C$), found modulo primes and lifted to $K$; the exact sequence "
    r"$0\to S\to Z\to Q\to 0$ is then certified by exact identities, and the quotient $Q$ <em>is</em> the new defect. "
    r"Its basis is inherited: it consists of the classes $[\,\cdot\,]$ of the product-basis vectors of $Z$ that are "
    r"not pivot rows of the embedding $\phi$. The matrices are shown at the reference coupling $\lambda=1$ in the "
    r"unitary gauge; $\mathcal D_a(\lambda)$ is obtained by multiplying the arrows into $\sigma$ by $\lambda$.")

def _verify_sequence(ses, S, Z, label):
    # Bind the returned maps to this product and the requested subobject.
    if ses is None or ses.S is not S or ses.Z is not Z:
        raise AssertionError(f"{label}: missing exact sequence or wrong endpoints")
    return ses.verify(label) is True

def _construct(ctx, out, node, S, Z):
    label = f"c{node}"
    ses = find_ses(S, Z, label)
    exact = _verify_sequence(ses, S, Z, label)
    Q = ses.Q
    ch = channels_latex(Z)
    out.math(r"\quad ".join(ch[u] for u in range(3)),
             f"fused representation $Z$, dimension vector ${tuple(Z.dims)}$; channels $(c,d)$ stand for $V'_c\\otimes V''_d$")
    out.check(r"$\mathrm{Hom}(S,Z)\cong\mathbb C$: the embedding is unique up to scale",
              exact and hom_dim(S, Z) == 1, "modular upper bound and an exact embedding")
    out.check(r"the exact sequence $0\to S\to Z\to Q\to0$ is certified", exact,
              f"{ses.identities} exact identities; {ses.nprimes} search prime(s)")
    out.check(f"the quotient has UV content ${content_latex(CONTENT[node])}$", Q.dims == CONTENT[node],
              f"dimension vector {Q.dims}")
    if not out.ok:
        return
    phis = [rf"\phi_{{{VNAME[v]}}}={mat_latex(ses.phi[v], 12, 12)}" for v in range(3) if S.dims[v]]
    if phis and max(Z.dims) <= 12:
        out.math(r",\qquad ".join(phis), r"the embedding $\phi:S\to Z$ (normalised: first non-zero entry $=1$)")
    piv = {VNAME[v]: [Z.labels[v][j] for j in ses.piv[v]] for v in range(3) if ses.piv[v]}
    if piv and sum(Z.dims) <= 40:
        out.text("pivot rows of $\\phi$ (replaced by the sub-defect): " +
                 ";  ".join(f"$V_{{{k}}}$: " + ", ".join(f"${x}$" for x in xs) for k, xs in piv.items()))
    out.rep(Q, rf"$X_{node}$: ${D(node, None)}$ at $\lambda=1$", max_entries=6)
    t1, te = Q.loops_sigma()
    tr = lambda M: sum((M.entry(i, i) for i in range(M.m)), QW(0))
    out.math(rf"\mathrm{{tr}}\,t_1={qw_latex(tr(t1))},\qquad \mathrm{{tr}}\,t_\epsilon={qw_latex(tr(te))}",
             "gauge-invariant loop traces (unitary gauge)")
    # Only verified quotients may become inputs to later claims.
    ctx.T[node] = Q.named(f"X{node}")
    ctx.ses[node] = ses

@claim("c7", "construction", "Node 7 from two fundamental defects",
       r"\mathcal D_{1+\sigma}(\zeta^{1/2}\lambda)\,\mathcal D_{1+\sigma}(\zeta^{-1/2}\lambda)=\mathcal D_1+\mathcal D_{1+2\sigma+\epsilon}(\lambda)",
       paper=('eq:c7', 'eq:T-rel1', 'Ising_rel1', 'eq:E8-polys-8'), how=r"$T_8(u+1)T_8(u-1)=1+T_7(u)$: the identity defect $\mathcal D_1$ embeds uniquely; the quotient defines $X_7$.")
def c7(ctx, out):
    X = ctx.X                                       # D_{1+sigma} at lambda = 1
    Z = fuse(X.shift(+1), X.shift(-1))              # D(zeta^{1/2} lambda) D(zeta^{-1/2} lambda)
    _construct(ctx, out, 7, unit(), Z)

@claim("c6", "construction", "Node 6",
       r"\mathcal D_{1+\sigma}(\zeta\lambda)\,\mathcal D_{1+2\sigma+\epsilon}(\zeta^{-1/2}\lambda)=\mathcal D_{1+\sigma}(\zeta^{-1}\lambda)+\mathcal D_{2+3\sigma+3\epsilon}(\lambda)",
       paper=('eq:c6', 'eq:E8-polys'), how=r"$T_8(u+2)T_7(u-1)=T_8(u-2)+T_6(u)$.")
def c6(ctx, out):
    ctx.require(7)
    X, T7 = ctx.X, ctx.T[7]
    Z = fuse(X.shift(+2), T7.shift(-1))             # D(zeta lambda) D_{121}(zeta^{-1/2} lambda)
    _construct(ctx, out, 6, X.shift(-2), Z)

@claim("c5", "construction", "Node 5",
       r"\mathcal D_{1+\sigma}(\zeta^{3/2}\lambda)\,\mathcal D_{2+3\sigma+3\epsilon}(\zeta^{-1/2}\lambda)=\mathcal D_{1+2\sigma+\epsilon}(\zeta^{-1}\lambda)+\mathcal D_{4+6\sigma+5\epsilon}(\lambda)",
       paper=('eq:c5', 'eq:E8-polys'), how=r"$T_8(u+3)T_6(u-1)=T_7(u-2)+T_5(u)$.")
def c5(ctx, out):
    ctx.require(6, 7)
    X, T6, T7 = ctx.X, ctx.T[6], ctx.T[7]
    Z = fuse(X.shift(+3), T6.shift(-1))
    _construct(ctx, out, 5, T7.shift(-2), Z)

@claim("c4", "construction", "Node 4",
       r"\mathcal D_{1+\sigma}(\zeta^{2}\lambda)\,\mathcal D_{4+6\sigma+5\epsilon}(\zeta^{-1/2}\lambda)=\mathcal D_{2+3\sigma+3\epsilon}(\zeta^{-1}\lambda)+\mathcal D_{8+12\sigma+8\epsilon}(\lambda)",
       paper=('eq:c4', 'eq:E8-polys'), how=r"$T_8(u+4)T_5(u-1)=T_6(u-2)+T_4(u)$.")
def c4(ctx, out):
    ctx.require(5, 6)
    X, T5, T6 = ctx.X, ctx.T[5], ctx.T[6]
    Z = fuse(X.shift(+4), T5.shift(-1))
    _construct(ctx, out, 4, T6.shift(-2), Z)

@claim("c1", "construction", "Node 1",
       r"\mathcal D_{1+\sigma}(\zeta^{3}\lambda)\,\mathcal D_{1+\sigma}(\zeta^{-3}\lambda)=\mathcal D_{1+\sigma}(-\lambda)+\mathcal D_{1+\sigma+\epsilon}(\lambda)",
       paper=('eq:c1', 'eq:T-rel4', 'Ising_rel4b', 'eq:E8-polys', 'eq:concl-A22'), how=r"$T_8(u+6)T_8(u-6)=T_8(u+16)+T_1(u)$; note $\zeta^8=-1$.")
def c1(ctx, out):
    X = ctx.X
    Z = fuse(X.shift(+6), X.shift(-6))              # D(zeta^3 lambda) D(zeta^{-3} lambda)
    _construct(ctx, out, 1, X.shift(16), Z)

@claim("c3", "construction", "Node 3",
       r"\mathcal D_{1+\sigma+\epsilon}(\zeta^{1/2}\lambda)\,\mathcal D_{1+\sigma+\epsilon}(\zeta^{-1/2}\lambda)=\mathcal D_1+\mathcal D_{2+4\sigma+3\epsilon}(\lambda)",
       paper=('eq:c3', 'eq:E8-polys-3'), how=r"$T_1(u+1)T_1(u-1)=1+T_3(u)$.")
def c3(ctx, out):
    ctx.require(1)
    T1 = ctx.T[1]
    Z = fuse(T1.shift(+1), T1.shift(-1))
    _construct(ctx, out, 3, unit(), Z)

@claim("c2", "construction", "Node 2",
       r"\mathcal D_{1+\sigma}(\zeta^{5/2}\lambda)\,\mathcal D_{1+\sigma+\epsilon}(\zeta^{-3/2}\lambda)=\mathcal D_{1+\sigma}(\zeta^{-9/2}\lambda)+\mathcal D_{1+2\sigma+2\epsilon}(\lambda)",
       paper=('eq:c2', 'eq:E8-polys'), how=r"$T_8(u+5)T_1(u-3)=T_8(u-9)+T_2(u)$.")
def c2(ctx, out):
    ctx.require(1)
    X, T1 = ctx.X, ctx.T[1]
    Z = fuse(X.shift(+5), T1.shift(-3))
    _construct(ctx, out, 2, X.shift(-9), Z)

@claim("bricks", "construction", "The eight defects are indecomposable",
       r"\mathrm{End}(X_a)=\mathbb C\,\mathbf 1\qquad (a=1,\dots,8)",
       paper=('eq:E8-construction',),
       how=r"A modular Hom dimension is an upper bound for the exact one (ranks can only drop under reduction), "
           r"and $\mathbf 1\in\mathrm{End}(X_a)$. Dimension 1 modulo a prime therefore proves $\mathrm{End}(X_a)=\mathbb C$.")
def bricks(ctx, out):
    ctx.require(*range(1, 9))
    for a in [8, 7, 6, 5, 4, 1, 3, 2]:
        out.check(rf"$\dim\mathrm{{End}}(X_{a})=1$", hom_dim(ctx.T[a], ctx.T[a]) == 1, f"dimension vector {ctx.T[a].dims}")

def _tr(M):
    return sum((M.entry(i, i) for i in range(M.m)), QW(0))

def _cosq(k):                                        # cos(k pi/16) in Q(w)
    return (QW.w(k) + QW.w(-k)) * Fr(1, 2)

@claim("couplings", "construction", "Coupling data in the conventions of the paper",
       r"\begin{gathered}\mathcal D_{1+2\sigma+2\epsilon}:\quad t_1=2(1+\sqrt2)\cos\tfrac{\pi}{16}\,\mathrm{diag}(1,0),\quad "
       r"t_\epsilon=\begin{pmatrix}c_{11}&-\kappa\\-\kappa&c_{22}\end{pmatrix},\\ "
       r"c_{11}=\cos\tfrac{3\pi}{16}-\cos\tfrac{7\pi}{16},\quad c_{22}=(\sqrt2-1)\cos\tfrac{3\pi}{16}+\cos\tfrac{5\pi}{16},\quad "
       r"\kappa=\frac{\cos\frac{\pi}{16}}{\sqrt{2+2\sqrt2-2\cos\frac{\pi}{8}}}\end{gathered}",
       paper=('t1teps', 'sim_tr1', 'sim_tr2'),
       how=r"Representations are compared through gauge invariants, since the bases differ. For "
           r"$\mathcal D_{1+2\sigma+\epsilon}$, with $\det t_1=\det t_\epsilon=0$, the traces of all words are functions "
           r"of $(\mathrm{tr}\,t_1,\mathrm{tr}\,t_\epsilon,\mathrm{tr}\,t_1t_\epsilon)$; these agree with the paper's "
           r"matrices. For the new $\mathcal D_{1+2\sigma+2\epsilon}$ the invariants $\mu_2=\mathrm{tr}\,t_1$, "
           r"$c_{11}=\mathrm{tr}(t_1t_\epsilon)/\mu_2$, $c_{22}=\mathrm{tr}\,t_\epsilon-c_{11}$, "
           r"$\kappa^2=c_{11}c_{22}-\det t_\epsilon$ are those of the normal form above (basis $e_1\in\mathrm{im}\,t_1$, "
           r"$e_2\in\ker t_1$, relative scale fixed by symmetry of $t_\epsilon$). All comparisons are exact in $K$, "
           r"in the paper's gauge $h_{\sigma\epsilon}\to h_{\sigma\epsilon}/2$.")
def couplings(ctx, out):
    ctx.require(7, 1, 2)
    P = {a: ctx.T[a].to_paper_gauge() for a in (7, 1, 2)}
    a_ = SQRT2 * _cosq(2)                                   # a = sqrt(1 + 1/sqrt2) = sqrt2 cos(pi/8)
    # D_{1+2s+e}: invariants of the paper's t_1 = mu7 diag(1,0), t_e = tes [[1,-r],[-r,2(a-1)]]
    t1, te = P[7].loops_sigma()
    mu7 = (SQRT2 + 2) * _cosq(1)
    tes = _cosq(1) / ((a_ * 2 - 1) * SQRT2)
    paper = (mu7, tes * (ONE + (a_ - 1) * 2), mu7 * tes)
    ours = (_tr(t1), _tr(te), _tr(t1 * te))
    out.check(r"$\mathcal D_{1+2\sigma+\epsilon}$: $(\mathrm{tr}\,t_1,\mathrm{tr}\,t_\epsilon,\mathrm{tr}\,t_1t_\epsilon)$ agree with the paper", ours == paper)
    t1, te = P[1].loops_sigma()
    out.check(r"$\mathcal D_{1+\sigma+\epsilon}$: $t_1=1+a$, $t_\epsilon=1/(2^{3/2}a)$, $a=\sqrt2\cos\frac{\pi}{8}$",
              _tr(t1) == ONE + a_ and _tr(te) == (a_ * SQRT2 * 2).inv())
    t1, te = P[2].loops_sigma()
    mu = _tr(t1); c11 = _tr(t1 * te) / mu; c22 = _tr(te) - c11
    det = te.entry(0, 0) * te.entry(1, 1) - te.entry(0, 1) * te.entry(1, 0)
    out.check(r"$\mathcal D_{1+2\sigma+2\epsilon}$: $\mu_2=2(1+\sqrt2)\cos\frac{\pi}{16}$", mu == (SQRT2 + 1) * _cosq(1) * 2)
    out.check(r"$c_{11}=\cos\frac{3\pi}{16}-\cos\frac{7\pi}{16}$, $c_{22}=(\sqrt2-1)\cos\frac{3\pi}{16}+\cos\frac{5\pi}{16}$",
              c11 == _cosq(3) - _cosq(7) and c22 == (SQRT2 - 1) * _cosq(3) + _cosq(5))
    out.check(r"$\det t_\epsilon=\frac14$, $\mathrm{tr}\,t_\epsilon=\cos\frac{\pi}{16}+\cos\frac{5\pi}{16}$", det == QW(Fr(1, 4)) and _tr(te) == _cosq(1) + _cosq(5))
    out.check(r"$\kappa^2=\cos^2\frac{\pi}{16}\,/\,(2+2\sqrt2-2\cos\frac{\pi}{8})$",
              c11 * c22 - det == _cosq(1) * _cosq(1) / (SQRT2 * 2 - _cosq(2) * 2 + 2))
    out.math(rf"\mu_2={qw_latex(mu)},\quad c_{{11}}={qw_latex(c11)},\quad c_{{22}}={qw_latex(c22)},\quad \kappa^2={qw_latex(c11 * c22 - det)}",
             "the same numbers in the cosine basis of the real subfield")

@claim("spectra", "construction", "Real non-negative loop spectra",
       r"\mathrm{spec}\,t_1,\ \mathrm{spec}\,t_\epsilon\subset\mathbb R_{\ge0}\qquad\text{for all eight defects}",
       paper=('sec:E8_1',),
       how=r"Eigenvalues are computed numerically in double precision from the exact matrices (paper gauge). "
           r"This check is numerical.")
def spectra(ctx, out):
    ctx.require(*range(1, 9))
    for a in [8, 7, 6, 5, 4, 1, 3, 2]:
        t1, te = ctx.T[a].to_paper_gauge().loops_sigma()
        ev = np.concatenate([np.linalg.eigvals(M.to_numpy_complex()) for M in (t1, te)])
        out.check(rf"$X_{a}$: spectra of $t_1$ and $t_\epsilon$ real and $\ge0$",
                  np.max(np.abs(ev.imag)) < 1e-9 and np.min(ev.real) > -1e-9,
                  f"largest eigenvalue of t₁: {max(np.linalg.eigvals(t1.to_numpy_complex()).real):.6f}")

# ----------------------------------------------------------------------------------------------
# 3. the T-system by direct fusion
# ----------------------------------------------------------------------------------------------
section("tsystem", "The E8 T-system by direct fusion",
    r"With the eight defects in hand, $T_a(u+1)T_a(u-1)=1+\prod_{b\sim a}T_b(u)$ is checked at every node: "
    r"$\mathbf 1$ embeds uniquely in $T_a(u+1)\otimes T_a(u-1)$, and the quotient is isomorphic to the fusion of "
    r"the neighbours, by a certified isomorphism (dense linear algebra up to 30 dimensions, the cyclic-vector "
    r"method above). By homogeneity the check at $u=0$, $\lambda=1$ covers all $u$ and $\lambda$. Nodes 8 and 1 hold by "
    r"construction and nodes 7, 6, 5 by the Desnanot–Jacobi identity; the direct check is independent of both.")

def _tsystem(a):
    def tsystem(ctx, out):
        ctx.require(a, *NBR_ORDER[a])
        T = ctx.T
        B = fuse(T[a].shift(+1), T[a].shift(-1))             # T_a(u+1) T_a(u-1)
        S, label = unit(), f"node {a}"
        ses = find_ses(S, B, label)
        exact = _verify_sequence(ses, S, B, label)
        if not out.check(rf"$0\to\mathbf 1\to T_{a}(u+1)T_{a}(u-1)\to Q\to0$ certified", exact,
                         f"fused dimension vector {B.dims}; {ses.identities} identities"):
            return
        C = fuse_all([T[b] for b in NBR_ORDER[a]])            # prod_{b ~ a} T_b(u)
        iso, method = find_isomorphism(C, ses.Q, label)
        out.check(r"$Q\cong " + "".join(f"T_{b}" for b in NBR_ORDER[a]) + "$ (certified isomorphism)",
                  verify_iso(C, ses.Q, iso, label) is True, f"dimension vector {C.dims}, {method} method")
    tsystem.__name__ = f"tsystem_{a}"
    return tsystem

for _a in [8, 7, 1, 2, 6, 3, 5, 4]:
    _nb = " ".join(f"T_{{{b}}}(u)" for b in NBR_ORDER[_a])
    claim(f"t{_a}", "tsystem", f"Node {_a}",
          rf"T_{{{_a}}}(u+1)\,T_{{{_a}}}(u-1)=1+{_nb}",
          paper=("eq:E8-Tsystem", "eq:E8-Tsystem-explicit"),
          how={8: "Two-dimensional fusion; the quotient is $X_7$.",
               7: "The neighbour product $T_6T_8$ has dimension vector $(5,8,6)$.",
               1: r"The quotient is $X_3$, by construction \eqref{eq:c3}; here it is re-derived independently.",
               2: "The quotient is isomorphic to $X_4$, constructed through the chain 7, 6, 5, 4.",
               6: "Neighbour product $T_5T_7$, 72-dimensional: cyclic-vector method.",
               3: "Neighbour product $T_1T_4$, 96-dimensional.",
               5: r"Neighbour product $T_4T_6$, 260-dimensional. Takes about a minute in the browser.",
               4: r"Neighbour product $(T_2T_3)T_5$, 927-dimensional; the fused representation has 928 dimensions. "
                  r"Too heavy for the browser (about 8 minutes natively): run <code>python run_all.py --node4</code>."}[_a],
          live=(_a != 4), cost={5: "slow", 4: "heavy"}.get(_a, "fast"),
          params={"a": _a})(_tsystem(_a))

# ----------------------------------------------------------------------------------------------
# 4. the algebraic route
# ----------------------------------------------------------------------------------------------
section("algebraic", "The algebraic route: the cubic relation",
    r"Each $T_a$ is a polynomial in shifted $x(u)=T_8(u)$, read off from the constructing relations. "
    r"The T-system then follows from the cubic relation of $\mathcal D_{1+\sigma}$ by a Gröbner-basis computation "
    r"in $\mathbb Q[y_0,\dots,y_{15}]$, $y_k=x(2k)$, $x(u+32)=x(u)$.")

def _polys(x):
    """T_a(u) as polynomials in x(u) = T_8(u), from the constructing relations (eq:E8-polys)"""
    T = {}
    T[8] = lambda u: x(u)
    T[7] = lambda u: x(u + 1) * x(u - 1) - 1
    T[6] = lambda u: x(u + 2) * T[7](u - 1) - x(u - 2)
    T[5] = lambda u: x(u + 3) * T[6](u - 1) - T[7](u - 2)
    T[4] = lambda u: x(u + 4) * T[5](u - 1) - T[6](u - 2)
    T[1] = lambda u: x(u + 6) * x(u - 6) - x(u + 16)
    T[3] = lambda u: T[1](u + 1) * T[1](u - 1) - 1
    T[2] = lambda u: x(u + 5) * T[1](u - 3) - x(u - 9)
    return T

def _ring():
    ctx = flint.fmpz_mpoly_ctx.get([f"y{k}" for k in range(16)], "degrevlex")
    y = ctx.gens()
    def x(u):
        assert u % 2 == 0
        return y[(u // 2) % 16]
    return ctx, x

def _cubic(x, u):
    return (x(u - 12) * x(u) * x(u + 12) + x(u + 16) + 1
            - x(u - 12) * x(u - 10) - x(u + 10) * x(u + 12) - x(u - 6) * x(u + 6))

@claim("groebner", "algebraic", "The cubic relation implies the E8 T-system",
       r"\begin{gathered}n_a=T_a(u+1)T_a(u-1)-1-\prod_{b\sim a}T_b(u):\\ n_8=n_7=n_6=n_5=n_1=0,\quad n_2,n_3\in I,\quad "
       r"g\,n_4\in I,\quad g=x(u-3)^2+x(u-3)+1\end{gathered}",
       paper=('eq:cubic-via-T', 'Ising_rel_cubic', 'eq:E8-Tsystem-explicit'),
       how=r"Here $x(u)=T_8(u)$, and $I$ is the ideal generated by the 16 shifts of the cubic relation "
           r"$x(u-12)x(u)x(u+12)+x(u+16)+1=x(u-12)x(u-10)+x(u+10)x(u+12)+x(u-6)x(u+6)$. Its Gröbner basis "
           r"(degrevlex over $\mathbb Q$, FLINT's Buchberger algorithm) decides membership by normal forms. "
           r"$n_8,n_1$ vanish by the definitions of $T_7,T_3$, and $n_7,n_6,n_5$ by the Desnanot–Jacobi identity "
           r"for continuants.")
def groebner(ctx, out):
    R, x = _ring()
    T = _polys(x)
    C = [_cubic(x, 2 * k) for k in range(16)]
    G, done = flint.fmpz_mpoly_vec(C, R).buchberger_naive(limits=(2000, 200000, 4000))
    G = G.autoreduction()
    out.check("Gröbner basis of the 16 shifted cubics", done and G.is_groebner(), f"{len(G)} elements")
    def n(a, u):
        prod = None
        for b in NBR[a]:
            prod = T[b](u) if prod is None else prod * T[b](u)
        return T[a](u + 1) * T[a](u - 1) - 1 - prod
    for a in [8, 7, 6, 5, 1]:
        out.check(f"$n_{a}=0$ identically", n(a, 1 - PARITY[a]) == 0)
    for a in [2, 3]:
        out.check(rf"$n_{a}\in I$", n(a, 1 - PARITY[a]).reduction_primitive_part(G) == 0)
    n4 = n(4, 1)
    g = x(-2) ** 2 + x(-2) + 1
    out.check(r"$n_4\notin I$, but $g\,n_4\in I$", n4.reduction_primitive_part(G) != 0
              and (g * n4).reduction_primitive_part(G) == 0)
    out.check(r"\eqref{eq:T-rel5} at $u-12$ is the cubic: at $u=0$ it equals $x(-12)\,T_1(6)-T_1(0)-T_7(11)$",
              _cubic(x, 0) == x(-12) * T[1](6) - T[1](0) - T[7](11))

@claim("a22", "algebraic", r"The $A_2^{(2)}$ chain of $\mathcal D_{1+\sigma}$ and its truncation",
       r"\begin{gathered}T^{(1)}=x,\quad T^{(2)}=T_1:\qquad x(u+6)\,x(u-6)=T_1(u)+x(u+16),\\"
       r"T_1(u+6)\,T_1(u-6)-T_1(u)\,x(u)-T_1(u+16)\in I\end{gathered}",
       paper=("eq:concl-A22", "eq:T-rel1", "eq:T-rel4", "Ising_rel_cubic"),
       how=r"For Ising, $p=3$, $q=4$: the rotation $e^{i\pi p/2q}=e^{3i\pi/8}$ is 6 units of $\pi/16$ and $-\lambda$ is 16 units. "
           r"The first relation of \eqref{eq:concl-A22} is \eqref{eq:c1}, i.e. the definition of $T_1$; the second, with the "
           r"truncation $T^{(3)}=T^{(2)}(\lambda)$ that holds for odd $p$, lies in the ideal $I$ of the 16 shifts of the cubic "
           r"\eqref{Ising_rel_cubic} (Gröbner normal forms, as in (groebner)). So the cubic is the truncation of the chain, "
           r"as stated in §\ref{sec:conclusions}.")
def a22(ctx, out):
    R, x = _ring()
    T = _polys(x)
    G, done = flint.fmpz_mpoly_vec([_cubic(x, 2 * k) for k in range(16)], R).buchberger_naive(limits=(2000, 200000, 4000))
    G = G.autoreduction()
    us = range(0, 32, 2)
    out.check(r"$m=1$: $x(u+6)x(u-6)=T^{(2)}(u)+x(u+16)$ with $T^{(2)}=T_1$, identically",
              all(T[8](u + 6) * T[8](u - 6) - T[1](u) - T[8](u + 16) == 0 for u in us))
    c2 = [T[1](u + 6) * T[1](u - 6) - T[1](u) * T[8](u) - T[1](u + 16) for u in us]
    out.check(r"$m=2$ with $T^{(3)}=T^{(2)}(\lambda)$: $T_1(u+6)T_1(u-6)=T_1(u)\,x(u)+T_1(u+16)$ modulo the cubic, all 16 shifts",
              done and all(c.reduction_primitive_part(G) == 0 for c in c2))
    out.check(r"it is not an identity of the variables alone: the truncation needs the cubic", all(c != 0 for c in c2))

def _ising_mul(a, b):
    a1, s1, e1 = a; a2, s2, e2 = b
    return (a1 * a2 + s1 * s2 + e1 * e2, a1 * s2 + s1 * a2 + s1 * e2 + e1 * s2, a1 * e2 + e1 * a2 + s1 * s2)

@claim("ginv", "algebraic", "The factor g is invertible; exceptional solutions of the cubic",
       r"g\big|_{\lambda=0}=4+3\sigma+\epsilon,\qquad (4+3\sigma+\epsilon)^{-1}=\tfrac{1}{21}(11-9\sigma+4\epsilon)",
       paper=('eq:E8-Tsystem-explicit',),
       how=r"At $\lambda=0$, $x=1+\sigma$ in the Ising fusion ring, so $g=x^2+x+1=4+3\sigma+\epsilon$, which is invertible. "
           r"Hence $g(\lambda)$ is invertible near $\lambda=0$, $n_4=0$ there, and everywhere by analyticity. "
           r"The points $y_{\rm even}=-1-\omega$, $y_{\rm odd}=\omega$ with $\omega^2+\omega+1=0$ solve the cubic but not "
           r"$n_4=0$: there $g=0$, so $n_4\notin I$ is not an artefact (floating-point evaluation).")
def ginv(ctx, out):
    X0 = (1, 1, 0)                                         # 1 + sigma
    g0 = tuple(p + q + r for p, q, r in zip(_ising_mul(X0, X0), X0, (1, 0, 0)))
    inv = (Fr(11, 21), Fr(-9, 21), Fr(4, 21))
    out.check(r"$g(1+\sigma)=4+3\sigma+\epsilon$, and $(4+3\sigma+\epsilon)(11-9\sigma+4\epsilon)/21=1$",
              g0 == (4, 3, 1) and _ising_mul(g0, inv) == (1, 0, 0))
    R, x = _ring()
    T = _polys(x)
    wc = complex(-0.5, math.sqrt(3) / 2)
    vals = {k: (-1 - wc) if k % 2 == 0 else wc for k in range(16)}
    def ev(P):
        return sum(complex(int(c)) * np.prod([vals[i] ** int(e) for i, e in enumerate(mon)]) for mon, c in P.to_dict().items())
    n4 = T[4](2) * T[4](0) - 1 - T[2](1) * T[3](1) * T[5](1)
    out.check("the exceptional points solve all 16 cubics", all(abs(ev(_cubic(x, 2 * k))) < 1e-9 for k in range(16)))
    out.check(r"but violate $n_4=0$", abs(ev(n4)) > 1e-6, f"n₄ = {ev(n4):.4f}".replace("j", "i"))

@claim("uv", "algebraic", "UV contents and constant solutions",
       r"X_a\big|_{\lambda=0}\ \text{as in the table},\qquad X_a^2=1+\prod_{b\sim a}X_b\ \text{in the Ising fusion ring}",
       paper=('fig:E8', 'tab:E8nodes'),
       how=r"At $\lambda=0$ the polynomials reduce to the fusion ring, with $\sigma^2=1+\epsilon$, $\sigma\epsilon=\sigma$, "
           r"$\epsilon^2=1$. Evaluating with the three characters $(\sigma,\epsilon)\mapsto(\sqrt2,1),(-\sqrt2,1),(0,-1)$ gives the "
           r"constant solutions of the T-system in the three bulk sectors.")
def uv(ctx, out):
    sub = lambda a, b: tuple(x - y for x, y in zip(a, b))
    one, X = (1, 0, 0), (1, 1, 0)
    U = {8: X}
    U[7] = sub(_ising_mul(X, X), one); U[6] = sub(_ising_mul(X, U[7]), X)
    U[5] = sub(_ising_mul(X, U[6]), U[7]); U[4] = sub(_ising_mul(X, U[5]), U[6])
    U[1] = sub(_ising_mul(X, X), X); U[3] = sub(_ising_mul(U[1], U[1]), one); U[2] = sub(_ising_mul(X, U[1]), X)
    out.check("UV contents from the polynomials", all(U[a] == CONTENT[a] for a in U))
    ok = True
    for a in range(1, 9):
        r = one
        for b in NBR[a]: r = _ising_mul(r, U[b])
        ok &= _ising_mul(U[a], U[a]) == tuple(p + q for p, q in zip(one, r))
    out.check(r"$X_a^2=1+\prod_{b\sim a}X_b$ at all eight nodes", ok)
    rows = []
    for name, (s, e) in [("vacuum", (math.sqrt(2), 1)), ("$\\epsilon$", (-math.sqrt(2), 1)), ("$\\sigma$", (0, -1))]:
        g = {a: U[a][0] + U[a][1] * s + U[a][2] * e for a in U}
        res = max(abs(g[a] ** 2 - 1 - np.prod([g[b] for b in NBR[a]])) for a in U)
        out.check(f"constant solution in the {name.replace('$', '').replace(chr(92), '')} sector", res < 1e-12)
        rows.append([name] + [f"{g[a]:.4f}" for a in [8, 1, 7, 2, 6, 3, 5, 4]])
    out.table(["sector"] + [f"$X_{a}$" for a in [8, 1, 7, 2, 6, 3, 5, 4]], rows, "quantum dimensions")

@claim("generic", "algebraic", "Identities on sampled T-system solutions",
       r"\begin{gathered}T_a(u+32)=T_a(u),\quad T_8(u+6)T_8(u-6)=T_8(u+16)+T_1(u),\ \dots,\ \text{cubic};\\"
       r"\text{but }(0,1,-1,0,1,0,-1,0)\ \text{solves the T-system and not the cubic}\end{gathered}",
       paper=('eq:Tperiod', 'eq:T-rel', 'eq:cubic-via-T'),
       how=r"Random complex initial data on the two parity classes are propagated with "
           r"$T_a(u+1)=(1+\prod_bT_b(u))/T_a(u-1)$, and the relations of §\ref{sec:E8_1} are evaluated at $u\in[80,112)$. "
           r"This check is numerical; the counterexample is exact.")
def generic(ctx, out):
    rng = random.Random(7)
    T = {}
    for a in range(1, 9):
        T[(a, -PARITY[a])] = complex(rng.uniform(.5, 2), rng.uniform(-1, 1))
    for u in range(0, 160):
        for a in range(1, 9):
            if (u + 1 - PARITY[a]) % 2: continue
            prod = 1
            for b in NBR[a]: prod *= T[(b, u)]
            T[(a, u + 1)] = (1 + prod) / T[(a, u - 1)]
    t = lambda a, u: T[(a, u)]
    ev = [u for u in range(80, 112) if u % 2 == 0]; od = [u + 1 for u in ev]
    def chk(label, f, us):
        e = max(abs(l - r) / (1 + abs(l) + abs(r)) for l, r in (f(u) for u in us))
        out.check(label, e < 1e-10, f"max relative residual {e:.1e}")
    per = max(abs(t(a, u + 32) - t(a, u)) / (1 + abs(t(a, u))) for a in range(1, 9) for u in range(80, 112) if (u - PARITY[a]) % 2 == 0)
    out.check("period 32", per < 1e-10, f"{per:.1e}")
    chk(r"$T_8(u+6)T_8(u-6)=T_8(u+16)+T_1(u)$", lambda u: (t(8, u + 6) * t(8, u - 6), t(8, u + 16) + t(1, u)), ev)
    chk(r"$T_8(u+10)T_8(u-10)=T_8(u)+T_1(u+16)$", lambda u: (t(8, u + 10) * t(8, u - 10), t(8, u) + t(1, u + 16)), ev)
    chk(r"$T_8(u)T_1(u+18)=T_1(u+12)+T_7(u-9)$", lambda u: (t(8, u) * t(1, u + 18), t(1, u + 12) + t(7, u - 9)), ev)
    chk(r"$T_8(u)T_1(u-18)=T_1(u-12)+T_7(u+9)$", lambda u: (t(8, u) * t(1, u - 18), t(1, u - 12) + t(7, u + 9)), ev)
    chk(r"$T_8(u+5)T_1(u-3)=T_8(u-9)+T_2(u)$", lambda u: (t(8, u + 5) * t(1, u - 3), t(8, u - 9) + t(2, u)), od)
    chk("cubic relation", lambda u: (t(8, u - 12) * t(8, u) * t(8, u + 12) + t(8, u + 16) + 1,
        t(8, u - 12) * t(8, u - 10) + t(8, u + 10) * t(8, u + 12) + t(8, u - 6) * t(8, u + 6)), ev)
    sol = {1: 0, 2: 1, 3: -1, 4: 0, 5: 1, 6: 0, 7: -1, 8: 0}
    ts = all(sol[a] ** 2 == 1 + np.prod([sol[b] for b in NBR[a]]) for a in range(1, 9))
    out.check(r"$(0,1,-1,0,1,0,-1,0)$ solves the T-system but violates \eqref{eq:T-rel5} and the cubic",
              ts and sol[8] * sol[1] - sol[1] - sol[7] != 0 and sol[8] ** 3 + sol[8] + 1 - 3 * sol[8] ** 2 != 0)

# ----------------------------------------------------------------------------------------------
# 5. masses and fusing angles
# ----------------------------------------------------------------------------------------------
section("masses", "Masses and fusing angles",
    r"With $\mathcal D_{X_a}(\lambda)\sim\mathcal D_{\mathrm{IR},a}\,e^{-Rf_a\lambda^{8/15}}$, a unit shift of $u$ multiplies "
    r"$\lambda^{8/15}$ by $e^{i\pi/30}$. Matching leading exponentials in the T-system gives "
    r"$2\cos\frac{\pi}{30}f_a=\sum_bI_{ab}f_b$, so $f_a/f=m_a/m_1$ are Zamolodchikov's masses. Matching them in the "
    r"constructing relations gives mass triangles: both terms of each relation are bound states.")

@claim("pf", "masses", "Perron–Frobenius masses and the wedge",
       r"2\cos\tfrac{\pi}{30}\,f_a=\sum_bI_{ab}f_b\ \Rightarrow\ \frac{f_a}{f}=\frac{m_a}{m_1},\qquad |\arg\lambda|<\tfrac{15\pi}{16}",
       paper=('eq:PF2', 'eq:fa-masses', 'tab:E8nodes'),
       how=r"Numerical diagonalisation of the $E_8$ incidence matrix. The product dominates the 1 in the T-system iff "
           r"$\mathrm{Re}(2\cos\frac{\pi}{30}m_ae^{i\pi u/30})>0$, i.e. $|u|<15$, i.e. $|\arg\lambda|<15\pi/16$.")
def pf(ctx, out):
    m, w = masses()
    out.check(r"largest eigenvalue $2\cos\frac{\pi}{30}$, non-degenerate", abs(w[-1] - 2 * math.cos(math.pi / 30)) < 1e-12 and w[-1] - w[-2] > 1e-3)
    out.check(r"$f_a/f$ agree with the closed forms", all(abs(m[a] - MASS_CLOSED[a][1]) < 1e-12 for a in m))
    out.check(r"the product dominates for $|u|\le14$; boundary at $u=15$",
              all((2 * math.cos(math.pi / 30) * m[a] * cmath.exp(1j * math.pi * u / 30)).real > 0 for a in m for u in range(-14, 15))
              and all(abs((cmath.exp(1j * math.pi * 15 / 30)).real) < 1e-12 for a in m))
    out.table(["node", "mass", "closed form", "value"],
              [[str(a), f"$m_{MASS_INDEX[a]}$", f"${MASS_CLOSED[a][0]}$", f"{m[a]:.6f}"] for a in [8, 1, 7, 2, 6, 3, 5, 4]])

@claim("angles", "masses", "Both terms of every constructing relation are bound states",
       r"\begin{gathered}T_a(u+s)T_b(u-r)=T_d(u+v)+T_c(u):\\ m_ae^{i\pi s/30}+m_be^{-i\pi r/30}=m_c,\quad "
       r"m_ae^{i\pi(s-32)/30}+m_be^{-i\pi r/30}=m_de^{i\pi v/30}\end{gathered}",
       paper=('eq:generic-rel', 'eq:triangle', 'eq:triangle2'),
       how=r"The first channel is the mass triangle at fusing angle $U=(s+r)\pi/30$. Shifting the first factor by a full "
           r"turn leaves the defect operator unchanged but moves the asymptotic expansion to another sheet; the second "
           r"term is then the bound state at angle $(32-s-r)\pi/30$ (the vacuum at angle $\pi$). Numerical.")
def angles(ctx, out):
    m, _ = masses()
    st = math.pi / 30
    rels = [(r"\eqref{eq:c7}", 8, 1, 8, 1, 7, 0, 0), (r"\eqref{eq:c6}", 8, 2, 7, 1, 6, 8, -2), (r"\eqref{eq:c5}", 8, 3, 6, 1, 5, 7, -2),
            (r"\eqref{eq:c4}", 8, 4, 5, 1, 4, 6, -2), (r"\eqref{eq:c1}", 8, 6, 8, 6, 1, 8, -16), (r"\eqref{eq:c3}", 1, 1, 1, 1, 3, 0, 0),
            (r"\eqref{eq:c2}", 8, 5, 1, 3, 2, 8, -9), (r"\eqref{Ising_rel6}", 8, 12, 1, 6, 1, 7, -11)]
    rows = []
    for name, a, s, b, r, c, d, v in rels:
        z1 = m[a] * cmath.exp(1j * st * s) + m[b] * cmath.exp(-1j * st * r)
        z2 = m[a] * cmath.exp(1j * st * (s - 32)) + m[b] * cmath.exp(-1j * st * r)
        tgt2 = 0 if d == 0 else m[d] * cmath.exp(1j * st * v)
        lab = lambda n: r"\text{vacuum}" if n == 0 else f"m_{{{MASS_INDEX[n]}}}"
        out.check(f"{name}: $m_{{{MASS_INDEX[a]}}}m_{{{MASS_INDEX[b]}}}\\to {lab(c)}$ at $U={s + r}$; second channel $\\to {lab(d)}$ at $U={32 - s - r}$",
                  abs(z1 - m[c]) < 1e-12 and abs(z2 - tgt2) < 1e-12)

@claim("orbits", "masses", r"The rotations from the Coxeter orbits of the $E_8$ roots",
       r"\beta_{a,u}\mapsto m_a e^{i\pi u/30},\quad u\equiv\epsilon_a\pmod 2",
       paper=("eq:E8-orbits", "eq:triangle", "eq:triangle2", "eq:T-rel5"),
       how=r"The Coxeter element $w$ is the product of the reflections of the nodes $2,3,5,7$ and those of $1,4,6,8$. It acts on the "
           r"roots as integer vectors, and $\beta_{a,u+2}=w\,\beta_{a,u}$. The projection to the Coxeter plane is exact, in "
           r"$\mathbb Z[x]/\Phi_{60}(x)$ with $x=e^{i\pi/30}$. A fusion relation $T_a(u+s)\,T_b(u-r)=T_c(u)+T_d(u+v)$ is then two sums of "
           r"roots, $\beta_{a,u+s}+\beta_{b,u-r}=\beta_{c,u}$ and $\beta_{a,u+s-32}+\beta_{b,u-r}=\beta_{d,u+v}$ (zero when the second "
           r"term is $1$). They are checked as integer vectors at every $u\equiv\epsilon_c$, for the seven constructing relations, "
           r"for \eqref{eq:T-rel5} and for its mirror image.")
def orbits(ctx, out):
    X = flint.fmpz_poly([0, 1])
    phi=flint.fmpz_poly.cyclotomic(60)
    def w(k):return X**(k%60)%phi
    def c(k):return w(k)+w(-k)
    m=[0, c(6),c(6)*c(7),c(6)*c(1),c(6)**2*c(4),c(6)**2*c(7),c(6)*c(4),c(1),w(0)]
    V=range(1,9)
    # In the simple-root basis project black roots onto m_a, white onto -w^-1 m_a.
    # The bipartite Coxeter action then rotates by w^2.
    def proj(x):return sum(x[a-1]*m[a]*(1 if not PARITY[a] else -w(-1)) for a in V)%phi
    def step(x):
        y=list(x)
        for p in (1,0):
            for a in V:
                if PARITY[a]==p:y[a-1]=sum(y[b-1] for b in NBR[a])-y[a-1]
        return tuple(y)
    table={}
    for a in V:
        base=tuple(int(a==b) for b in V)
        v=base if not PARITY[a] else tuple(-z for z in step(base))
        start=v
        for u in range(PARITY[a],60,2):
            assert proj(v)==m[a]*w(u)%phi
            table[a,u]=v
            v=step(v)
        assert v==start
    out.check(r"eight disjoint Coxeter orbits of length 30, with the projections \eqref{eq:E8-orbits}", len(set(table.values())) == 240)
    # Exhaustiveness via closure under every simple reflection.
    orbit=set(table.values())
    for v in orbit:
        for a in V:
            y=list(v); y[a-1]=sum(y[b-1] for b in NBR[a])-y[a-1]
            assert tuple(y) in orbit
    rel=[(8,1,8,1,7,0,0),(8,2,7,1,6,8,-2),(8,3,6,1,5,7,-2),(8,4,5,1,4,6,-2),
         (8,6,8,6,1,8,-16),(1,1,1,1,3,0,0),(8,5,1,3,2,8,-9),(1,6,8,12,1,7,-21),(8,12,1,6,1,7,-11)]
    def rt(a,u):return table[a,u%60] if a else (0,)*8
    total=0
    for a,s,b,r,c1,d,v in rel:
        for u in range(PARITY[c1],60,2):
            for rotation,target,off in [(0,c1,0),(-32,d,v)]:
                assert tuple(x+y for x,y in zip(rt(a,u+s+rotation),rt(b,u-r)))==rt(target,u+off)
                total+=1
    out.check("they are all the roots: the set is closed under the simple reflections", len(orbit) == 240)
    out.check("both terms of the nine relations are sums of roots, at every $u$ (540 identities)", total == 540)
    from .coxeter import figure
    names = ["eq:c7", "eq:c6", "eq:c5", "eq:c4", "eq:c1", "eq:c3", "eq:c2", "eq:T-rel5"]
    out.html(figure(table, proj, list(zip(names, rel))),
             r"The 240 roots in the Coxeter plane. Each ring is one orbit $\Omega_a$, with radius $f_a/f=m_i/m_1$. Choose a fusion relation: "
             r"the arrows are its roots at $u=\epsilon_c$. Blue: the sum of roots for the first term. Orange: the one for the second term. Black: the root "
             r"of the second factor, which both share.")

@claim("poles", "masses", r"Bound-state poles of $S_{11}$ and $S_{12}$",
       r"S_{11}:\ U\in\{2,12,20\}\to m_3,m_2,m_1;\qquad S_{12}:\ U\in\{8,14,18,24\}\to m_4,m_3,m_2,m_1\qquad(\times\tfrac{\pi}{30})",
       paper=('sssec:ZamE8',),
       how=r"All triangles $e^{i\pi s/30}+m_be^{-i\pi(U-s)/30}=m_c$ with integer angles are enumerated. The same positions "
           r"appear algebraically as the reducible products in the explorer below. Numerical.")
def poles(ctx, out):
    m, _ = masses()
    st = math.pi / 30
    def channels(b):
        found = set()
        for S in range(1, 31):
            for s in range(0, S + 1):
                z = cmath.exp(1j * s * st) + m[b] * cmath.exp(-1j * (S - s) * st)
                for c in m:
                    if abs(z.imag) < 1e-9 and abs(z.real - m[c]) < 1e-9: found.add((S, c))
        return sorted(found)
    c11, c12 = channels(8), channels(1)
    out.check(r"$S_{11}$: $U=2,12,20$ into $m_3,m_2,m_1$", c11 == [(2, 7), (12, 1), (20, 8)])
    out.check(r"$S_{12}$: $U=8,14,18,24$ into $m_4,m_3,m_2,m_1$", c12 == [(8, 2), (14, 7), (18, 1), (24, 8)])

# ----------------------------------------------------------------------------------------------
# 6. frieze
# ----------------------------------------------------------------------------------------------
section("frieze", "Multiplicities of subleading defects",
    r"The multiplicities $t_k[n]$ of the defects that appear in the 32 sectors (§\ref{sec:E8_2}) form an $E_8$ frieze.")

TABLE_TK = {  # Table tab:solutionII, n = 0..15
    1: [1, 2, 3, 3, 5, 8, 13, 34, 58, 37, 39, 63, 102, 165, 166, 103],
    2: [1, 2, 3, 5, 13, 36, 60, 103, 167, 285, 474, 809, 811, 816, 1320, 2137],
    3: [1, 2, 5, 14, 23, 64, 271, 753, 1257, 2261, 2330, 3977, 10394, 16931, 16994, 17097],
    4: [1, 2, 9, 38, 179, 779, 3707, 10019, 29354, 79157, 230564, 384413, 660143, 1070519, 1743791, 2820839],
    5: [1, 2, 5, 23, 99, 288, 480, 1403, 3778, 10503, 27552, 47307, 48819, 83322, 134618, 134632],
    6: [1, 2, 5, 13, 37, 61, 109, 181, 502, 1315, 2155, 3499, 5971, 6139, 6433, 6425],
    7: [1, 2, 5, 8, 8, 14, 23, 39, 63, 103, 167, 272, 440, 461, 293, 307],
    8: [1, 2, 3, 3, 3, 3, 5, 8, 8, 8, 13, 21, 21, 21, 22, 14],
}

@claim("frieze", "frieze", "The table is an E8 frieze generated by a seed of 1's",
       r"t_k[n+1]\,t_k[n-1]=1+\prod_{l\sim k}t_l[n],\qquad t_k[-1]=t_k[0]=1,\qquad t_k[31-n]=t_k[n]",
       paper=('T-mult', 'tab:solutionII', 'sec:conclusions'),
       how=r"Exact integer arithmetic: the mesh rule holds in all 32 sectors, and the recursion from the seed is integral "
           r"at every step and reproduces the table.")
def frieze(ctx, out):
    full = {k: v + v[::-1] for k, v in TABLE_TK.items()}
    bad = sum(1 for k in range(1, 9) for n in range(32)
              if full[k][(n + 1) % 32] * full[k][(n - 1) % 32] != 1 + math.prod(full[l][n] for l in NBR[k]))
    out.check("mesh rule in all 32 sectors", bad == 0)
    t = {k: {-1: 1, 0: 1} for k in range(1, 9)}
    integral = True
    for n in range(0, 31):
        for k in range(1, 9):
            num = 1 + math.prod(t[l][n] for l in NBR[k])
            integral &= num % t[k][n - 1] == 0
            t[k][n + 1] = num // t[k][n - 1]
    out.check("the seed generates an integral frieze", integral)
    out.check("it is symmetric and reproduces the table",
              all([t[k][n] for n in range(16)] == TABLE_TK[k] for k in range(1, 9))
              and all(t[k][31 - n] == t[k][n] for k in range(1, 9) for n in range(16)))
    out.table(["$n$"] + [f"$t_{k}$" for k in range(1, 9)],
              [[str(n)] + [str(t[k][n]) for k in range(1, 9)] for n in range(16)])

# ----------------------------------------------------------------------------------------------
# 7. sub-leading towers in 3d
# ----------------------------------------------------------------------------------------------
section("towers", "Sub-leading towers in 3d",
    r"In sector $n$, $\frac{n\pi}{16}<\theta<\frac{(n+1)\pi}{16}$ with $\theta=\arg\lambda\in(0,2\pi)$ \eqref{Ising_sectors}, "
    r"the defect of node $k$ behaves as $\sum_iN^1_{ink}\,\mathcal D_1\,e^{-f\,b_1(i,n,k)\,\lambda^{8/15}}$ \eqref{Ising_sub_exp2}, "
    r"with $f=f_8<0$ as in \eqref{eq:E8-leading}. Write $b$ for an exponent $b_1(i,n,k)$ and $\mathcal B_k[n]$ for the exponents "
    r"of sector $n$, counted with their multiplicities $N^1_{ink}$, so that $|\mathcal B_k[n]|=t_k[n]$. "
    r"A step $u\to u+1$ moves one sector and multiplies $\lambda^{8/15}$ by $\omega=e^{i\pi/30}$, so for the exponents the T-system "
    r"reads $\omega\,\mathcal B_k[n+1]\oplus\omega^{-1}\mathcal B_k[n-1]=\{0\}\cup\bigoplus_{l\sim k}\mathcal B_l[n]$ ($\oplus$: sums, "
    r"with multiplicities), with the seed $\mathcal B_k[-1]=\mathcal B_k[0]=\{f_k/f\}$, $f_k/f=m_{i(k)}/m_1$ \eqref{eq:fa-masses}. "
    r"For $y_k[n]=\sum_{b\in\omega^n\mathcal B_k[n]}e^b$ this is $y_k[n+1]\,y_k[n-1]=1+\prod_{l\sim k}y_l[n]$ over "
    r"$\mathbb N[\mathbb C]$, which at $e^b\to1$ is the frieze \eqref{T-mult}. It is solved exactly as Laurent polynomials in "
    r"$u_l=y_l[-1]$, $v_l=y_l[0]$, specialised to $u_l=e^{\omega^{-1}f_l/f}$, $v_l=e^{f_l/f}$. "
    r"A tower is one exponent $b$ (the $b^{(k)}_s$ of the paper) followed through its window $\chi_{n,m}$, the sectors "
    r"$\frac{n\pi}{16}<\theta<\frac{m\pi}{16}$ where it is present. It is drawn as "
    r"$\theta\mapsto(\theta,\mathrm{Im}\,\mathcal E_b,\mathrm{Re}\,\mathcal E_b)$ with $\mathcal E_b(\theta)=\frac{f}{|f_k|}\,b\,e^{8i\theta/15}$, "
    r"the free energy density of the term in units of $|f_k|$ (Figure \ref{fig:complete_Sauron} for $k=8$): an arc of a helix "
    r"of radius $|b|\,f/f_k$. Since $|e^{-fb\lambda^{8/15}}|=e^{-|f_k|\,\mathrm{Re}\,\mathcal E_b\,|\lambda|^{8/15}}$, larger "
    r"$\mathrm{Re}\,\mathcal E_b$ means more suppressed.")

def _cfmt(z): return f"{z.real:.4f}{z.imag:+.4f}i"

@claim("towers", "towers", "The 170 towers of the fundamental defect",
       r"\textstyle\bigcup_{n=0}^{31}\mathcal B_8[n]\ \text{has 170 distinct exponents: } b=1\ (\chi_{0,31}),\ "
       r"b=\omega^{28}=e^{-16\pi i/15}\ (\chi_{1,32}),\ \text{and 168 sub-leading towers}",
       how=r"The part of the T-system that reaches $\mathcal B_8[14]$ and $\mathcal B_8[15]$ (94 entries) is computed exactly as "
           r"Laurent polynomials in the seed variables; sectors $16,\dots,31$ follow from the reflection "
           r"$\mathcal B_k[31-n]=\omega^{28}\,\overline{\mathcal B_k[n]}$ \eqref{bconj2}, proved in (march). Exponents are compared "
           r"exactly in $\mathbb Z[\omega]=\mathbb Z[x]/\Phi_{60}(x)$. A tower $b$ switching on or off at the ray $\theta=r\pi/16$ must "
           r"be phase-aligned with and subdominant to a tower $b'$ present on both sides, $\mathcal E_b-\mathcal E_{b'}\in\mathbb R_{>0}$ "
           r"there, i.e. $(b'-b)\,\omega^r\in\mathbb R_{>0}$: tested exactly. The eye inequalities are sampled at 7 interior points "
           r"of every sector of every window.",
       paper=('fig:complete_Sauron', 'sec:conclusions'))

def towers(ctx, out):
    from . import towers as TW
    out.check(r"$\sum_{l\sim k}f_l=2\cos\frac{\pi}{30}\,f_k$ \eqref{eq:PF2}, exactly in $\mathbb Z[\omega]$", TW.perron_frobenius_ok())
    y = TW.march(targets=[(8, 14), (8, 15)])
    ent = [(a, n) for a in y for n in y[a] if n >= 1]
    out.check(f"all {len(ent)} entries are Laurent polynomials (exact divisions) with positive coefficients",
              all(TW.is_positive(y[a][n]) for a, n in ent))
    C = TW.sectors(y, 8, full=False)
    full = TABLE_TK[8] + TABLE_TK[8][::-1]
    out.check(r"$|\mathcal B_8[n]|$, with multiplicities, is $t_8[n]$ of Table \ref{tab:solutionII}, $n=0,\dots,31$",
              [sum(C[n].values()) for n in range(32)] == full)
    T = TW.towers(C)
    blue, red = TW.MASS[8], TW.W
    sub = {c: v for c, v in T.items() if c not in (blue, red)}
    out.check(r"170 distinct exponents: $b=1$ on $\chi_{0,31}$, $b=\omega^{28}$ on $\chi_{1,32}$, and 168 sub-leading",
              len(T) == 170 and len(sub) == 168 and [n for n, _ in T[blue]] == list(range(31))
              and [n for n, _ in T[red]] == list(range(1, 32)))
    out.check("every tower is present on a contiguous range of sectors", TW.contiguous(T))
    multi = [c for c, v in T.items() if any(k > 1 for _, k in v)]
    c2 = multi[0] if len(multi) == 1 else None
    ok2 = (c2 is not None and [(n, k) for n, k in T[c2]] == [(15, 2), (16, 2)]
           and abs(TW.zval(c2) - complex(1, 1 / math.tan(math.pi / 30))) < 1e-12
           and TW.is_positive_real(TW.zmul(c2, TW.wpow(16 + 30)))
           and abs(TW.zval(TW.zmul(c2, TW.wpow(46))).real - 1 / math.sin(math.pi / 30)) < 1e-12)
    out.check(r"all multiplicities are $N=1$ except $b=1+i\cot\frac{\pi}{30}$ on $\chi_{15,17}$, with $N=2$: "
              r"$\mathcal E_b(\pi)=1/\sin\frac{\pi}{30}$ is real", ok2)
    num, bad = TW.switchings(C)
    out.check(f"each of the {num} changes at a ray is phase-aligned with and subdominant to a tower present on both sides",
              num == 338 and not bad)
    pts, badeye = TW.eye(T, 8)
    out.check(rf"inside the eye: $\mathrm{{Im}}\,\mathcal E_{{\rm blue}}<\mathrm{{Im}}\,\mathcal E_b<\mathrm{{Im}}\,\mathcal E_{{\rm red}}$ at all {pts} sample points",
              badeye == 0)
    lengths = {}
    for v in sub.values(): lengths[len(v)] = lengths.get(len(v), 0) + 1
    out.table([r"sectors in the window $\chi_{n,m}$, $m-n$"] + [str(k) for k in sorted(lengths)],
              [["sub-leading towers"] + [str(lengths[k]) for k in sorted(lengths)]])
    col = TW.least_suppressed(C, 8)
    out.text(f"{len(col)} sub-leading towers are, somewhere in their window, the least suppressed after blue and red "
             r"(smallest $\mathrm{Re}\,\mathcal E_b$). They are coloured in the plot, in this order:")
    out.table(["", "$b$", "window", r"$|b|$"],
              [[str(k + 1), _cfmt(TW.zval(c)), f"$\\chi_{{{T[c][0][0]},{T[c][-1][0] + 1}}}$", f"{abs(TW.zval(c)):.4f}"]
               for k, c in enumerate(col)])

@claim("march", "towers", "Exact exponents of all eight defects in all 32 sectors",
       r"y_k[n]\in\mathbb Z_{\ge0}[u^{\pm1},v^{\pm1}],\quad y_k[n+32]=y_k[n],\quad |\mathcal B_k[n]|=t_k[n],\quad "
       r"\mathcal B_k[31-n]=\omega^{28}\,\overline{\mathcal B_k[n]}",
       paper=('Ising_sub_exp2', 'bconj2', 'tab:solutionII', 'sec:conclusions'),
       how=r"The full march $n=1,\dots,32$ for all eight nodes, exactly (node 4 has 26908 monomials and multiplicity "
           r"2820839 in sector 15; about 2 minutes natively, too heavy for the browser). Periodicity "
           r"$y_k[31]=u_k$, $y_k[32]=v_k$ means $\mathcal B_k[31]=\mathcal B_k[32]=\{\omega^{28}f_k/f\}$: the march closes on the seed continued once "
           r"around $\lambda=0$. With the uniqueness of the deconvolution this gives the reflection used in (towers); it is "
           r"also checked directly. The tower properties of (towers) are checked for all eight defects: for the ray condition, "
           r"exponents with the same exact value of $\mathrm{Im}(b\,\omega^r)$ are compared.",
       live=False, cost="native")
def march(ctx, out):
    from . import towers as TW
    y = TW.march()
    out.check("all 256 entries are Laurent polynomials (exact divisions) with positive coefficients",
              all(TW.is_positive(y[a][n]) for a in range(1, 9) for n in range(1, 33)))
    out.check(r"periodicity: $y_k[31]=u_k$ and $y_k[32]=v_k$ for all $k$",
              all(y[a][31] == y[a][-1] and y[a][32] == y[a][0] for a in range(1, 9)))
    out.check(r"$|\mathcal B_k[n]|=t_k[n]$ (Table \ref{tab:solutionII}) for all $k$ and $n=0,\dots,31$",
              all([TW.size(y[a][n]) for n in range(32)] == TABLE_TK[a] + TABLE_TK[a][::-1] for a in range(1, 9)))
    C, inj = {}, True
    for a in range(1, 9):
        C[a] = {}
        for n in range(32):
            C[a][n], ok = TW.exponents(y[a][n], n); inj &= ok
    out.check("distinct monomials give distinct exponents, in every entry", inj)
    out.check(r"reflection $\mathcal B_k[31-n]=\omega^{28}\,\overline{\mathcal B_k[n]}$ \eqref{bconj2} for all $k$ and $n$",
              all(C[a][31 - n] == TW.reflect(C[a][n]) for a in range(1, 9) for n in range(32)))
    rows = []
    for a, expect in [(8, 170), (1, 886), (7, 1896), (2, 4590), (6, 11967), (3, 18794), (5, 51826), (4, 164524)]:
        T = TW.towers(C[a])
        num, bad = TW.switchings(C[a])
        pts, badeye = TW.eye(T, a)
        nmult = sum(1 for v in T.values() if any(k > 1 for _, k in v))
        njump = sum(1 for v in T.values() if len({k for _, k in v}) > 1)
        nmax = max(k for v in T.values() for _, k in v)
        out.check(f"node $k={a}$: {expect} towers, contiguous windows, every change at a ray (switching on or off, or a jump "
                  "of the multiplicity) phase-aligned and subdominant, inside the eye",
                  len(T) == expect and TW.contiguous(T) and not bad and badeye == 0)
        rows.append([str(a), f"${CONTENT_TEX[a]}$", str(len(T)), str(nmult), str(nmax), str(njump), str(num),
                     str(len(TW.least_suppressed(C[a], a)))])
    out.table(["node $k$", "defect", "towers", "IR defect $N\\mathcal D_1$, $N>1$", "largest $N$", "multiplicity jumps", "changes at rays",
               "least suppressed"], rows)

CONTENT_TEX = {8: r"\mathcal D_{1+\sigma}", 1: r"\mathcal D_{1+\sigma+\epsilon}", 7: r"\mathcal D_{1+2\sigma+\epsilon}",
               2: r"\mathcal D_{1+2\sigma+2\epsilon}", 6: r"\mathcal D_{2+3\sigma+3\epsilon}", 3: r"\mathcal D_{2+4\sigma+3\epsilon}",
               5: r"\mathcal D_{4+6\sigma+5\epsilon}", 4: r"\mathcal D_{8+12\sigma+8\epsilon}"}

# ----------------------------------------------------------------------------------------------
# 8. reducible products (explorer)
# ----------------------------------------------------------------------------------------------
section("explorer", "Reducible products and bound states",
    r"For a pair of nodes the code scans the relative rotation $\Delta\in\mathbb Z/32$ of "
    r"$T_a(\Delta)\,T_b(0)=\mathcal D_{X_a}(\zeta^{\Delta/2}\lambda)\mathcal D_{X_b}(\lambda)$. "
    r"Where the product is irreducible this is certified (the loops generate $\mathrm{End}(V_\sigma)$ and the arrows "
    r"at $\sigma$ are surjective/injective). Where it is reducible, the sub-defect or quotient is searched among "
    r"$\{\mathcal D_1,\mathcal D_\epsilon,T_c(s)\}$, the exact sequence is certified, and the other term is identified "
    r"by a certified isomorphism. The fusion relation is <em>generated</em> by the code, and so is its bound-state "
    r"reading: the term $T_c$ sits at fusing angle $U\in\{\Delta,32-\Delta\}$ (in units of $\pi/30$) with "
    r"$m_c^2=m_a^2+m_b^2+2m_am_b\cos\frac{U\pi}{30}$.")

def _scan_report(ctx, out, a, b, expected):
    from .explore import scan
    rows = scan(ctx, a, b)
    red = [r["delta"] for r in rows if not r["irreducible"]]
    out.check(rf"irreducible for all $\Delta$ except $\Delta\in\{{{','.join(map(str, expected))}\}}$ (certified)",
              red == expected and all(r["irreducible"] is True for r in rows if r["delta"] not in expected))
    for r in rows:
        if r["irreducible"]: continue
        rd = "; ".join(("vacuum" if t["mass"] == "0" else f"${t['mass']}$") + (f" at $U={t['U']}$" if t["U"] else " (no triangle)")
                       for t in r.get("reading", []) if t["mass"] is not None)
        out.check(rf"$\Delta={r['delta']}$: exact sequence certified and both terms identified",
                  r.get("found") and r.get("identified"))
        out.math(r.get("statement", r"\text{not identified}"), f"$\\Delta={r['delta']}$:  ${r.get('tstatement', '')}$;   bound states: {rd}")
    return rows

@claim("scan88", "explorer", "Reducible products of two fundamental defects",
       r"T_8(\Delta)\,T_8(0)\ \text{is reducible exactly for}\ \Delta\in\{2,12,20,30\}",
       paper=('Ising_rel_all', 'Ising_rel1', 'Ising_rel4b'),
       how=r"$\Delta=2,30$ give \eqref{eq:c7} and its mirror, with bound states $m_3$ at $U=2$ and the vacuum at $U=30$; "
           r"$\Delta=12,20$ give \eqref{eq:c1}/\eqref{Ising_rel4b} and \eqref{Ising_rel4}, with $m_2$ at $U=12$ and $m_1$ at $U=20$: "
           r"the three poles of $S_{11}$.")
def scan88(ctx, out):
    _scan_report(ctx, out, 8, 8, [2, 12, 20, 30])

@claim("scan81", "explorer", "Reducible products with the node-1 defect",
       r"T_8(\Delta)\,T_1(0)\ \text{is reducible exactly for}\ \Delta\in\{8,14,18,24\}",
       paper=('Ising_rel5', 'Ising_rel6', 'eq:T-rel5'),
       how=r"$\Delta=8,24$ give \eqref{eq:c2} and its mirror ($m_4$ at $U=8$, $m_1$ at $U=24$); $\Delta=14,18$ give "
           r"\eqref{Ising_rel5}, \eqref{Ising_rel6} ($m_3$ at $U=14$, $m_2$ at $U=18$): the four poles of $S_{12}$.")
def scan81(ctx, out):
    _scan_report(ctx, out, 8, 1, [8, 14, 18, 24])
