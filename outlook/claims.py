r"""
claims.py -- the computational statements of §\ref{sec:conclusions} outside E8 and E7, each with the code that checks it.

Every claim is a function f(ctx, out) registered with @claim(...); out is a Report.  We use rational, polynomial and cyclotomic arithmetic,
interval bounds for signs and numerical illustrations.
"""
from collections import OrderedDict
from fractions import Fraction as Fr
import flint

from . import deligne as DL
from . import cluster as K
from . import a22runs as A22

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

class Context:
    """nothing to precompute: every check is a few seconds at most"""
    pass

QS = (5, 7, 9, 11, 13, 15, 17, 19, 21)          # M(2,q), q odd

# ----------------------------------------------------------------------------------------------
# 1. the exceptional series
# ----------------------------------------------------------------------------------------------
section("deligne", "The exceptional series and the adjoint coset field",
    r"§\ref{sec:conclusions} explains why the fundamental defects of the $E_8$ and $E_7$ pages are $\mathcal D_{1+\sigma}$ and "
    r"$\mathcal D_{1+\epsilon}$: in the coset $(G)_1\times(G)_1/(G)_2$ the adjoint field has $h_{\rm adj}$ and $c$ as in "
    r"\eqref{eq:concl-coset}; asking for a null vector at level 2 gives \eqref{eq:cfixed}, hence \eqref{eq:concl-dimg}, which "
    r"singles out the exceptional series. Everything below is exact rational arithmetic.")

@claim("deligne", "deligne", "The level-2 null vector selects the exceptional series",
       r"c=\frac{2h_{\rm adj}(5-8h_{\rm adj})}{2h_{\rm adj}+1}\ \Longleftrightarrow\ "
       r"\dim\mathfrak g=\frac{2(h^\vee+1)(5h^\vee-6)}{h^\vee+6}\ \Longleftrightarrow\ "
       r"\mathfrak g\in\{A_1,A_2,G_2,D_4,F_4,E_6,E_7,E_8\}",
       paper=("eq:concl-coset", "eq:cfixed", "eq:concl-dimg"),
       how=r"With $h_{\rm adj}=2/(h^\vee+2)$ and $c=2\dim\mathfrak g/((h^\vee+1)(h^\vee+2))$ \eqref{eq:concl-coset}, "
           r"\eqref{eq:cfixed} is linear in $\dim\mathfrak g$; its solution is \eqref{eq:concl-dimg}. Factor the resulting polynomial for each classical family "
           r"at all ranks, then check the exceptional data and $E_{7+\frac12}$ ($h^\vee=24$, $\dim=190$).")
def deligne(ctx, out):
    rows, ok_eq = [], True
    for name, tex, h, dim, comarks, Z in DL.SERIES:
        ha, c = DL.h_adj(h), DL.c_coset(h, dim)
        good = DL.c_null(ha) == c and DL.dim_formula(h) == dim
        ok_eq &= good
        rows.append([f"${tex}$", str(h), str(dim), f"${DL.frac_tex(ha)}$", f"${DL.frac_tex(c)}$", str(h + 2), "✓" if good else "✗"])
    out.check(r"\eqref{eq:cfixed} and \eqref{eq:concl-dimg} hold for the eight algebras of the series", ok_eq)
    r = flint.fmpz_poly([0, 1])
    for name, h, dim, factor, tex in [
            ("A", r+1, r*(r+2), (r-1)*(r-2)*(r+2), "(r-1)(r-2)(r+2)"),
            ("B", 2*r-1, r*(2*r+1), r*(2*r-7)**2, "r(2r-7)^2"),
            ("C", r+1, r*(2*r+1), (r-1)*(r+4)*(2*r-1), "(r-1)(r+4)(2r-1)"),
            ("D", 2*r-2, r*(2*r-1), 2*(r-4)**2*(2*r-1), "2(r-4)^2(2r-1)")]:
        out.check(rf"${name}_r$, every rank $r$: $(h^\vee+6)\dim\mathfrak g-2(h^\vee+1)(5h^\vee-6)={tex}$",
                  (h+6)*dim - 2*(h+1)*(5*h-6) == factor)
    out.text(r"So \eqref{eq:concl-dimg} holds only at the zeros. The admissible integer zeros are $A_1,A_2,D_4$ (and $C_1=A_1$). "
             r"The five exceptional simple Lie algebras pass individually.")
    name, tex, h, dim = DL.INTERMEDIATE
    out.check(r"$E_{7+\frac12}$ ($h^\vee=24$, $\dim=190$) satisfies it as well", DL.dim_formula(h) == dim)
    out.table([r"$\mathfrak g$", r"$h^\vee$", r"$\dim\mathfrak g$", r"$h_{\rm adj}=\frac{2}{h^\vee+2}$", "$c$",
               r"period $h^\vee+2=2/h_{\rm adj}$", r"\eqref{eq:cfixed}, \eqref{eq:concl-dimg}"], rows)

@claim("fields", "deligne", "The adjoint field is $\\phi_{1,2}$ or $\\phi_{2,1}$ of a minimal model",
       r"\phi_{\rm adj}=\phi_{2,1}\ \text{in}\ M(3,4),M(5,6),M(9,10)\ (A_1,A_2,G_2),\quad "
       r"\phi_{1,2}\ \text{in}\ M(10,11),M(6,7),M(4,5),M(3,4)\ (F_4,E_6,E_7,E_8),\quad "
       r"\phi_{1,2}=\phi_{2,1}\ \text{at}\ c=1\ (D_4)",
       paper=("tab:Deligne", "sec:conclusions"),
       how=r"For each algebra, every minimal model $M(p,q)$ with $q<40$ and the central charge \eqref{eq:concl-coset} is "
           r"searched for a field $\phi_{1,2}$ or $\phi_{2,1}$ of weight $h_{\rm adj}$. For $D_4$, $c=1$ is not a minimal "
           r"model: there the Kac formula gives $h_{r,s}=\frac{(r-s)^2}4$, so $\phi_{1,2}$ and $\phi_{2,1}$ coincide, and the "
           r"model is the four-state Potts model, the $\mathbb Z_2$ orbifold of the compact boson at $r=\sqrt2$ (self-dual "
           r"radius $\frac1{\sqrt2}$), which is compared with the coset by its number of primaries. The page of $E_8$ ($\sigma$, $h=\frac1{16}$, "
           r"32 sectors) and of $E_7$ ($\epsilon$, $h=\frac1{10}$, 20 sectors) are the last two.")
def fields(ctx, out):
    expect = {"A1": [(3, 4, "2,1")], "A2": [(5, 6, "2,1")], "G2": [(9, 10, "2,1")], "D4": [], "F4": [(10, 11, "1,2")],
              "E6": [(6, 7, "1,2")], "E7": [(4, 5, "1,2")], "E8": [(3, 4, "1,2")]}
    rows, ok = [], True
    for name, tex, h, dim, comarks, Z in DL.SERIES:
        ha, c = DL.h_adj(h), DL.c_coset(h, dim)
        got = DL.identify(ha, c)
        ok &= got == expect[name]
        if name == "D4":                                   # c = 1: not a minimal model
            ok_c1 = c == 1 and ha == Fr(1, 4) == DL.h_c1(1, 2) == DL.h_c1(2, 1)
            orb = DL.orbifold_fields(4)
            ncos = Fr(DL.level_count(comarks, 1) ** 2 * DL.level_count(comarks, 2), Z * Z)
        rows.append([f"${tex}$", f"${DL.frac_tex(c)}$", f"${DL.frac_tex(ha)}$",
                     ", ".join(f"$\\phi_{{{f}}}$ in $M({p},{q})$" for p, q, f in got) or
                     r"$\phi_{1,2}=\phi_{2,1}$ in the four-state Potts model ($\mathbb Z_2$ orbifold of the compact boson at $r=\sqrt2$)"])
    out.check(r"the adjoint field of every member of the series with $c<1$, as listed in Table \ref{tab:Deligne}", ok)
    out.check(r"$D_4$: $c=1$ and $h_{\rm adj}=\frac14=h_{1,2}=h_{2,1}$ ($h_{r,s}=\frac{(r-s)^2}4$ at $c=1$)", ok_c1)
    out.check(r"$D_4$: the coset has $n_1^2n_2/|Z(G)|^2=11$ primaries, as many as the orbifold at $r=\sqrt2$, which has one "
              r"of weight $\frac14$", ncos == 11 == len(orb) and orb.count(Fr(1, 4)) == 1)
    out.check(r"$E_8$: $\sigma$ of the Ising model, $h=\frac1{16}$, period $2/h=32$; $E_7$: $\epsilon$ of tricritical Ising, "
              r"$h=\frac1{10}$, period $20$",
              DL.h_kac(3, 4, 1, 2) == Fr(1, 16) and DL.h_kac(4, 5, 1, 2) == Fr(1, 10)
              and 2 / DL.h_adj(30) == 32 and 2 / DL.h_adj(18) == 20)
    name, tex, h, dim = DL.INTERMEDIATE
    got = DL.identify(DL.h_adj(h), DL.c_coset(h, dim))
    out.check(r"$E_{7+\frac12}$: $\phi_{1,2}$ in $M(10,13)$ (footnote)", got == [(10, 13, "1,2")])
    rows.append([f"${tex}$", f"${DL.frac_tex(DL.c_coset(h, dim))}$", f"${DL.frac_tex(DL.h_adj(h))}$",
                 ", ".join(f"$\\phi_{{{f}}}$ in $M({p},{q})$" for p, q, f in got)])
    out.table([r"$\mathfrak g$", "$c$", r"$h_{\rm adj}$", "field"], rows)
    out.text(r"That the other intermediate algebras give no level-2 null vector (the same footnote) is checked in "
             r"(intermediate) below.")

@claim("dseries", "deligne", "The $D$-series members of the series",
       r"h_J=\tfrac{(m-2)(m-1)}4=3,14,5,18,\qquad \frac{n_1^2\,n_2}{|Z(G)|^2}=6,16,9,20=\#\{\text{primaries of }M(m,m+1)_D\}"
       r"\quad (A_2,G_2,E_6,F_4)",
       paper=("tab:Deligne", "sec:conclusions"),
       how=r"Two independent counts. Coset side: $n_k$ is the number of integrable highest weights of $(G)_k$, the solutions of "
           r"$\sum_i a_i^\vee\lambda_i=k$, $\lambda_i\ge0$, with the dual Kac labels $a_i^\vee$ (affine node included). Minimal "
           r"model side: the $D$-series invariant along the label $N\equiv2$ mod 4 is "
           r"$Z=\frac12\sum_{r,\ s\ \rm odd}|\chi_{r,s}+\chi_{r,N-s}|^2$; its extended primaries are its blocks, the fixed point "
           r"$s=N/2$ counting twice. $h_J$ is read off from the vacuum block, $(1,N-1)$, with the Kac formula, and every block "
           r"must be $T$-invariant. The $A$-series of $M(m,m+1)$ has $m(m-1)/2$ primaries.")
def dseries(ctx, out):
    order = ["A2", "G2", "E6", "F4"]                       # the paper's order
    rows, ok_rule, ok_T, ok_h, ok_n = [], True, True, True, True
    data = {}
    for name, tex, h, dim, comarks, Z in DL.SERIES:
        got = DL.identify(DL.h_adj(h), DL.c_coset(h, dim))
        if not got: continue
        p, q, f = got[0]
        dmod = (p if f == "1,2" else q) % 4 == 2
        ok_rule &= dmod == (name in order)
        if dmod: data[name] = (tex, p, q, comarks, Z)
    for name in order:
        tex, p, q, comarks, Z = data[name]
        m = p
        hJ = Fr((m - 2) * (m - 1), 4)
        n1, n2 = DL.level_count(comarks, 1), DL.level_count(comarks, 2)
        cnt = Fr(n1 * n1 * n2, Z * Z)
        nd = DL.dseries_primaries(p, q)
        ok_T &= DL.dseries_integral(p, q)
        ok_h &= DL.dseries_hJ(p, q) == hJ and hJ.denominator == 1
        ok_n &= cnt == nd
        rows.append([f"${tex}$", f"$M({p},{q})$", str(hJ), str(DL.dseries_hJ(p, q)), str(n1), str(n2), str(Z), str(cnt),
                     str(nd), str(m * (m - 1) // 2)])
    out.check(r"$p\equiv2$ mod 4 (for $\phi_{1,2}$) or $q\equiv2$ mod 4 (for $\phi_{2,1}$) exactly for $A_2,G_2,E_6,F_4$", ok_rule)
    out.check(r"every block of the $D$-series invariant is $T$-invariant", ok_T)
    out.check(r"$h_J=\frac{(m-2)(m-1)}4=3,14,5,18$, the weight of $(1,N-1)$ in the vacuum block", ok_h)
    out.check(r"coset primaries $n_1^2n_2/|Z(G)|^2=6,16,9,20$ = primaries of the $D$-series invariant", ok_n)
    out.table([r"$\mathfrak g$", "model", r"$h_J=\frac{(m-2)(m-1)}4$", r"$h_{1,N-1}$", "$n_1$", "$n_2$", "$|Z(G)|$",
               r"$n_1^2n_2/|Z|^2$", r"$M(p,q)_D$ primaries", "$A$-series"], rows)
    N, M, blocks = DL.dseries_blocks(5, 6)
    terms = sorted(blocks.items(), key=lambda kv: sorted(kv[0]))
    out.math("Z_{M(5,6)_D}=" + "+".join(("2" if mult == 2 else "") + "|" + "+".join(f"\\chi_{{({r},{s})}}" for r, s in sorted(b)) + "|^2"
                                    for b, mult in terms),
             r"Example: the three-state Potts model, $M(5,6)_D$, in Kac labels $(r,s)$, $1\le r\le4$, $1\le s\le5$; "
             r"two blocks plus two fixed points counted twice: $2+2\cdot2=6$ extended primaries.")

@claim("intermediate", "deligne", r"Of the intermediate algebras only $E_{7+\frac12}$ has the level-2 null vector",
       r"\dim\mathfrak g(\mathbb S,B)-\frac{2(h^\vee+1)(5h^\vee-6)}{h^\vee+6}\Big|_{h^\vee=h^\vee(\mathbb S,B)}=\frac{(b+2)(8-b)}{b+4}",
       paper=("sec:conclusions", "eq:concl-dimg"),
       how=r"Landsberg and Manivel's intermediate algebras form the sextonionic row $\mathfrak g(\mathbb S,B)$, $a=\dim\mathbb S=6$, "
           r"of their magic chart (J. M. Landsberg, L. Manivel, <em>The sextonions and $E_{7\frac12}$</em>, Adv. Math. 201 (2006) 143, eq. (14) and §4): $C_{3+\frac12}=\mathfrak g(\mathbb S,\mathbb R)$, "
           r"$A_{5+\frac12}=\mathfrak g(\mathbb S,\mathbb C)$, $D_{6+\frac12}=\mathfrak g(\mathbb S,\mathbb H)$, "
           r"$E_{7+\frac12}=\mathfrak g(\mathbb S,\mathbb O)$, and below them $b<1$. Their eq. (14) gives "
           r"$\dim\mathfrak g(A,B)=\frac{3(4a+ab+4b-4)(2a+ab+2b)}{(a+4)(b+4)}$; the dual Coxeter number on the chart is "
           r"$h^\vee=\frac{(a+4)(b+4)}4-6$, which reproduces every simple algebra of the chart with $a,b\ge2$ "
           r"and $C_3$, $F_4$ (it is not stated in the paper for the intermediate ones; it gives $24$ for $E_{7+\frac12}$, "
           r"Vogel's $t=-2+10+16$). Since \eqref{eq:cfixed} is equivalent to \eqref{eq:concl-dimg}, the null vector exists iff "
           r"the difference above vanishes. Both sides times $b+4$ are polynomials of degree 2 in $b$, so agreement at more "
           r"than 2 values of $b$ proves the identity for all $b$; it is checked at 13.")
def intermediate(ctx, out):
    ok = all(DL.lm_dim(a, b) == d and DL.lm_hvee(a, b) == h for (a, b), (n, h, d) in DL.MAGIC.items())
    out.check(r"eq. (14) of Landsberg–Manivel and $h^\vee=\frac{(a+4)(b+4)}4-6$ reproduce " +
              ", ".join(f"${n}$" for n, h, d in DL.MAGIC.values()), ok)
    bs = [Fr(k, 3) for k in range(-6, 31, 3)] + [Fr(-2, 3)]
    out.check(r"the column $b=8$ (the exceptional series) satisfies \eqref{eq:concl-dimg} identically in $a$",
              all(DL.lm_dim(a, 8) == DL.dim_formula(DL.lm_hvee(a, 8)) for a in bs))
    diff = lambda b: DL.lm_dim(6, b) - DL.dim_formula(DL.lm_hvee(6, b))
    out.check(r"on the sextonionic row: $\dim-\frac{2(h^\vee+1)(5h^\vee-6)}{h^\vee+6}=\frac{(b+2)(8-b)}{b+4}$ identically",
              all(diff(b) == (b + 2) * (8 - b) / (b + 4) for b in bs))
    out.check(r"so the null vector exists only for $b=8$, $E_{7+\frac12}$ ($\dim=190$, $h^\vee=24$), and for the trivial $b=-2$",
              DL.lm_dim(6, 8) == 190 and DL.lm_hvee(6, 8) == 24 and DL.lm_dim(6, -2) == 0)
    names = {Fr(-2, 3): "", 0: r"$(3A_1).H_8$", 1: r"$C_{3+\frac12}=C_3.H_{14}$", 2: r"$A_{5+\frac12}=A_5.H_{20}$",
             4: r"$D_{6+\frac12}=D_6.H_{32}$", 6: r"$D_6.H_{32}.H_{44}$", 8: r"$E_{7+\frac12}=E_7.H_{56}$"}
    rows = []
    for b in [Fr(-2, 3), 0, 1, 2, 4, 6, 8]:
        b = Fr(b); h = DL.lm_hvee(6, b); dim = DL.lm_dim(6, b)
        ha, c = DL.h_adj(h), DL.c_coset(h, dim)
        rows.append([f"${DL.frac_tex(b)}$", names[b], f"${DL.frac_tex(dim)}$", f"${DL.frac_tex(h)}$", f"${DL.frac_tex(ha)}$",
                     f"${DL.frac_tex(c)}$", f"${DL.frac_tex(DL.c_null(ha))}$", "yes" if c == DL.c_null(ha) else "no"])
    out.table(["$b$", r"$\mathfrak g(\mathbb S,B)$", r"$\dim$", r"$h^\vee$", r"$h_{\rm adj}$", r"$c$ \eqref{eq:concl-coset}",
               r"$c$ \eqref{eq:cfixed}",
               "null vector"], rows, r"The sextonionic row. $G.H_{2n}$ is Landsberg–Manivel's notation: the dot is a semidirect "
               r"product, of $G$ with the Heisenberg algebra $H_{2n}$ built on a $2n$-dimensional representation of $G$ with an "
               r"invariant symplectic form and a one-dimensional centre. So $E_7.H_{56}$ has dimension $133+56+1=190$.")
    out.text(r"Which values $b<1$ the footnote's $UA_{1+\frac12}$, $AG_{1+\frac12}$, $AD_{3+\frac12}$ stand for is not taken "
             r"from Landsberg–Manivel (the names are not theirs); since the identity holds for every $b$, they fail as long "
             r"as they lie on the sextonionic row with $b\ne8$.")

# ----------------------------------------------------------------------------------------------
# 2. phi_{1,3} in M(2,q)
# ----------------------------------------------------------------------------------------------
section("mtwo", "φ₁,₃ in M(2,q): friezes, triangulations and F-polynomials",
    r"For $\phi_{1,3}$ in $M(2,q)$ a unit step of the Hirota relation \eqref{eq:concl-A1} (proved in the mathematical companion paper cited there) moves "
    r"$\lambda$ by one sector, $\frac{2\pi n}{q}<\arg\lambda<\frac{2\pi(n+1)}{q}$, exactly as for $E_8$ and $E_7$. Write "
    r"$T_s(n)$ for $\mathcal D_{(1,s+1)}$ in sector $n$, $s=1,\dots,q-3$: then $T_s(n+1)T_s(n-1)=1+T_{s-1}(n)T_{s+1}(n)$ is the "
    r"$A_{q-3}$ T-system. With one exponential next to $\lambda>0$, $T_s(-1)=e^{\zeta^{-1}a_s}$, $T_s(0)=e^{a_s}$, "
    r"$\zeta=e^{i\pi/(q-2)}$ and $a_s=\sin\frac{s\pi}{q-2}\big/\sin\frac{\pi}{q-2}$ (the $A_{q-3}$ masses), every "
    r"$T_s(n)$ is a Laurent polynomial in the seed, as on the other pages. Setting every exponential to 1 gives the "
    r"multiplicities; the T-system splits by the parity of $s+n$ into two cluster algebras of type $A_{q-3}$, and the "
    r"exponents are read off from $F$-polynomials. Each card states the range of $q$ it covers.")

@claim("mfrieze", "mtwo", "The multiplicities: a frieze of type $A_{q-3}$ and the Fibonacci formula",
       r"M_s(n)=F_{\min(2r,2m+1)},\quad r=\min(s,q-s),\quad m=\min(n,q-1-n)",
       paper=("eq:concl-Fib",),
       how=r"Exact recursion from two columns of ones, for every defect and sector at odd $5\le q\le101$. "
           r"The Fibonacci numbers count terms with multiplicity for this seed.")
def mfrieze(ctx, out):
    ok_int = ok_per = ok_all = ok_sym = True
    for q in range(5, 102, 2):
        t, exact = K.frieze(q, q)
        ok_int &= exact and all(x > 0 for row in t.values() for x in row.values())
        ok_per &= all(t[s][q - 1] == 1 and t[s][q] == 1 for s in t)
        ok_all &= all(t[s - 1][n] == K.count_formula(s, n, q) for s in range(2, q-1) for n in range(q))
        ok_sym &= all(t[s - 1][n] == t[q - s - 1][n] for s in range(2, q-1) for n in range(q))
    out.check(r"Positive integers and exact division, odd $5\le q\le101$", ok_int)
    out.check(r"period $q=h+2$: the number of sectors", ok_per)
    t5, _ = K.frieze(5)
    out.check(r"Lee–Yang, $M(2,5)$: multiplicities $1,2,3,2,1$", [t5[1][n] for n in range(5)] == [1, 2, 3, 2, 1])
    out.check(r"\eqref{eq:concl-Fib} for all $2\le s\le q-2$ and every sector", ok_all)
    out.check(r"$M_s(n)=M_{q-s}(n)$", ok_sym)
    out.check(r"every diamond $\begin{smallmatrix}&b&\\a&&d\\&c&\end{smallmatrix}$ has $ad-bc=1$, rows of 0 and 1 "
              r"included, $q=5,\dots,21$", all(K.diamonds_ok(q) for q in QS))
    for q in (5, 7, 9):
        out.html(K.cc_frieze_html(q),
                 rf"$M(2,{q})$: the frieze. Row $\mathcal D_{{(1,s)}}$, column = sector $n$ mod {q}; the entry is the number "
                 r"of exponentials $M_s(n)$. Hover over an entry for $ad-bc$ of its diamond. The shaded row "
                 r"($\mathcal D_{(1,2)}$) is the quiddity sequence of the triangulation below." +
                 (r" Lee–Yang: $1,2,3,2,1$ along the rows." if q == 5 else ""))

@claim("triang", "mtwo", "The frieze is the Conway–Coxeter frieze of a triangulation of the $q$-gon",
       r"a_k=M_2(2k+1),\quad \sum_ka_k=3(q-2),\qquad T_s(n)=m_{\frac{n-s}2-1,\,\frac{n+s}2}\ \ (\text{indices mod }q)",
       paper=("sec:conclusions",),
       how=r"The row of $\mathcal D_{(1,2)}$ read at odd $n$ is a quiddity sequence $a_0,\dots,a_{q-1}$. Ear clipping "
           r"(cut a vertex with $a_k=1$) must triangulate the $q$-gon, with $a_k$ triangles at vertex $k$. The Conway–Coxeter "
           r"frieze $m_{i,i}=0$, $m_{i,i+1}=1$, $m_{i,j+1}=a_jm_{i,j}-m_{i,j-1}$ must then reproduce every multiplicity, with "
           r"the halving taken mod $q$.")
def triang(ctx, out):
    ok_sum = ok_tri = ok_deg = ok_map = True
    figs = []
    for q in QS:
        t, _ = K.frieze(q)
        a = K.quiddity(q, t)
        ok_sum &= sum(a) == 3 * (q - 2)
        diags, ok = K.triangulate(a)
        ok_tri &= ok and len(diags) == q - 3
        ok_deg &= K.triangles_at(q, diags) == a
        m = K.conway_coxeter(a)
        ok_map &= all(t[s][n] == K.cc_entry(m, K.half(n - s, q) - 1, K.half(n + s, q), q)
                      for s in range(1, q - 2) for n in range(q))
        if q in (5, 7, 9, 11): figs.append((q, K.polygon_svg(q, diags, a, size=200)))
    out.check(r"$\sum_ka_k=3(q-2)$ for $q=5,\dots,21$", ok_sum)
    out.check(r"ear clipping triangulates the $q$-gon ($q-3$ diagonals)", ok_tri)
    out.check(r"$a_k$ = number of triangles at vertex $k$", ok_deg)
    out.check(r"the Conway–Coxeter frieze of the triangulation is the frieze of multiplicities", ok_map)
    html = '<div class="polys">' + "".join(f'<figure>{svg}<figcaption>M(2,{q})</figcaption></figure>' for q, svg in figs) + "</div>"
    out.html(html, r"The triangulations; vertex $k$ is labelled by $a_k$, the multiplicity of $\mathcal D_{(1,2)}$ in sector "
                   r"$2k+1$ mod $q$.")

@claim("fpoly", "mtwo", "The exponents are given by $F$-polynomials of type $A_{q-3}$",
       r"\begin{gathered}T_s(n)=x^{\mathbf g}\,F_{s,n}(\hat y),\quad \hat y_j=\prod_ix_i^{b_{ij}},\\ "
       r"F_{s,n}\in\mathbb Z_{\ge0}[y]\ \text{with all coefficients }1,\qquad F_{s,n}(1,\dots,1)=M_{s+1}(n)\end{gathered}",
       paper=("sec:conclusions", "eq:concl-Fib"),
       how=r"In each parity class the initial cluster is $x_s=T_s(n_s)$, $n_s\in\{-1,0\}$, and the exchange matrix is "
           r"bipartite. Mutating alternately the two halves with principal coefficients (tropical $c$-vectors) produces every "
           r"$T_s(n)$ as a Laurent polynomial in $x$ and $y$. Its $F$-polynomial (set $x=1$) and $g$-vector (its $y^0$ term) must "
           r"satisfy the separation formula exactly; at $y=1$ it must equal the coefficient-free solution in the $2(q-3)$ seed "
           r"variables. A monomial $y^{\mathbf m}$ then contributes the exponential $e^{c}$, "
           r"$\zeta^nc=(\mathbf g+B\mathbf m)\cdot\log x$.")
def fpoly(ctx, out):
    ok_sep = ok_cf = ok_one = ok_cnt = True; nvar = 0
    for q in QS[:5]:
        N = q - 3
        L2, T = K.march(q, nmax=q)
        for cls in (0, 1):
            L, B0, nseed, X, D = K.sector_data(q, cls)
            for (s, n), (F, g, sep, mons) in D.items():
                nvar += 1
                ok_sep &= sep
                ok_one &= all(c == 1 for c in F.values())
                ok_cnt &= sum(F.values()) == K.count_formula(s + 1, n, q)
                cf = {}
                for e, c in L.terms(X[(s, n)]).items():
                    ex = [0] * (2 * N)
                    for i in range(N): ex[i + (0 if nseed[i + 1] == -1 else N)] += e[i]
                    cf[tuple(ex)] = cf.get(tuple(ex), 0) + c
                ok_cf &= cf == L2.terms(T[s][n])
    out.check(f"separation formula $x=x^{{\\mathbf g}}F(\\hat y)$ for all {nvar} cluster variables in the sectors, $q=5,\\dots,13$", ok_sep)
    out.check(r"at $y=1$: the coefficient-free T-system solution", ok_cf)
    out.check(r"every coefficient of every $F$-polynomial is 1", ok_one)
    out.check(r"$F_{s,n}(1,\dots,1)$ is the multiplicity \eqref{eq:concl-Fib}", ok_cnt)
    q = 7
    L, B0, nseed, X, D = K.sector_data(q, 0)
    rows = []
    for (s, n) in sorted(D, key=lambda k: (k[1], k[0])):
        F, g, sep, mons = D[(s, n)]
        if n > 3: continue
        rows.append([f"$\\mathcal D_{{(1,{s + 1})}}$", str(n), "$(" + ",".join(map(str, g)) + ")$", f"${K.fpoly_latex(F, q - 3)}$", str(len(F))])
    out.table(["defect", "$n$", r"$\mathbf g$", "$F$", "terms"], rows,
              r"$M(2,7)$, parity class with $x=(T_1(-1),T_2(0),T_3(-1),T_4(0))$: the sectors $n\le3$ (the others follow by "
              r"reflection)")

@claim("ffrieze", "mtwo", "Which exponentials: the $F$-polynomials, worked out for Lee–Yang",
       r"T_s(n)=x^{\mathbf g_{s,n}}\,F_{s,n}(\hat y),\qquad \#\{\text{exponentials}\}=F_{s,n}(1,\dots,1)=M_{s+1}(n)",
       paper=("sec:conclusions", "eq:concl-Fib"),
       how=r"The integer frieze counts the exponentials; the $F$-polynomials list them. Start next to $\arg\lambda=0$ with "
           r"one exponential per defect, $x_s=e^{u_s}$ (the seed). Every step of the T-system multiplies and divides "
           r"these, so each $T_s(n)$ comes out as a Laurent polynomial in the $x_s$ (the Laurent phenomenon), and each "
           r"of its monomials is one exponential: $x_1^{k_1}x_2^{k_2}\cdots=e^{k_1u_1+k_2u_2+\cdots}$. Setting every "
           r"$x_s=1$ counts them, which is the integer frieze. The $F$-polynomial is the same Laurent polynomial with "
           r"one monomial $x^{\mathbf g}$ factored out, written in the ratios $\hat y_j=\prod_ix_i^{b_{ij}}$: a polynomial "
           r"with constant term 1. Here every coefficient is 1, so each exponential comes with $\mathcal D_1$ once. "
           r"Below: Lee–Yang by hand, then the friezes of $F$-polynomials.")
def ffrieze(ctx, out):
    q = 5
    L, B0, nseed, X = K.belt(q, 1, nmax=q)
    # the seed of the class s + n odd: x_1 = T_1(0), x_2 = T_2(-1); coefficient-free values (y = 1)
    cf = lambda A: {e[:2]: c for e, c in _collapse(L.terms(A)).items()}
    out.text(r"<b>Lee–Yang, $M(2,5)$.</b> Two defects, $\mathcal D_{(1,2)}$ ($s=1$) and $\mathcal D_{(1,3)}=\mathcal D_{(1,2)}$ "
             r"($s=2$); the T-system is $T_s(n+1)\,T_s(n-1)=1+T_{s-1}(n)\,T_{s+1}(n)$ with $T_0=T_3=1$. Seed: "
             r"$x_1=T_1(0)$ and $x_2=T_2(-1)$, one exponential each.")
    T12 = cf(X[(1, 2)]); T21 = cf(X[(2, 1)]); T23 = cf(X[(2, 3)])
    out.math(r"\begin{aligned}T_2(1)&=\frac{1+x_1}{x_2}=e^{-u_2}+e^{u_1-u_2}&&2\text{ exponentials}\\"
             r"T_1(2)&=\frac{1+T_2(1)}{x_1}=\frac{1+x_1+x_2}{x_1x_2}=e^{-u_1}+e^{-u_2}+e^{-u_1-u_2}&&3\text{ exponentials}\\"
             r"T_2(3)&=\frac{1+T_1(2)}{T_2(1)}=\frac{1+x_2}{x_1}=e^{-u_1}+e^{u_2-u_1}&&2\text{ exponentials}\\"
             r"T_1(4)&=\frac{1+T_2(3)}{T_1(2)}=x_2&&1\text{ exponential}\end{aligned}",
             r"The steps (each division is exact):")
    want21 = {(0, -1): 1, (1, -1): 1}; want12 = {(-1, 0): 1, (0, -1): 1, (-1, -1): 1}; want23 = {(-1, 0): 1, (-1, 1): 1}
    out.check(r"these are the Laurent polynomials the code finds", T21 == want21 and T12 == want12 and T23 == want23
              and cf(X[(1, 4)]) == {(0, 1): 1})
    out.text(r"Reading $T_1$ in sectors $0,2,4$ and $T_2=T_1$ in sectors $1,3$ gives $1,2,3,2,1$ exponentials: the "
             r"Lee–Yang row of the frieze. The $F$-polynomial of $T_1(2)$ factors out $x_1^{-1}$, i.e. $\mathbf g=(-1,0)$:")
    F, g, sep = K.separate(L, K.belt(q, 1, nmax=q)[1], X[(1, 2)], 2)
    out.math(r"T_1(2)=x_1^{-1}\big(1+\hat y_1+\hat y_1\hat y_2\big),\qquad \hat y_1=x_2^{-1},\ \ \hat y_2=x_1,"
             r"\qquad F_{1,2}=1+y_1+y_1y_2,\quad F_{1,2}(1,1)=3")
    out.check(r"$\mathbf g=(-1,0)$ and $F_{1,2}=1+y_1+y_1y_2$", tuple(g) == (-1, 0) and F == {(0, 0): 1, (1, 0): 1, (1, 1): 1})
    ok = True
    for q in (5, 6, 7, 8, 9):
        t, _ = K.frieze(q, nmax=q)
        for cls in (0, 1):
            Fs, ns_ = K.fpoly_frieze(q, cls)
            ok &= all(sum(F.values()) == t[s][n] for (s, n), F in Fs.items())
            ok &= all(Fs[(s, n)] == {(0,) * (q - 3): 1} for (s, n) in Fs if n == ns_[s])
    out.check(r"in general, $F_{s,n}(1,\dots,1)$ is the integer frieze entry by entry ($q=5,\dots,9$); the seed has $F=1$", ok)
    out.text(r"The friezes of $F$-polynomials: each parity class $s+n$ of the T-system separately, with its own seed "
             r"(shaded); under each entry, in orange, its value at $y=1$, the integer frieze.")
    for q in (5, 7):
        for cls in (0, 1):
            Fs, nseed = K.fpoly_frieze(q, cls)
            seed = ", ".join(f"$x_{{{s}}}=T_{{{s}}}({nseed[s]})$" for s in sorted(nseed))
            out.html(K.frieze_html(q, cls), rf"$M(2,{q})$, parity $s+n\equiv{cls}$ mod 2; seed {seed}")

def _collapse(terms):
    """Laurent terms in (x, y) -> coefficient-free: set every y = 1"""
    out = {}
    for e, c in terms.items():
        n = len(e) // 2
        k = tuple(e[:n]) + (0,) * n
        out[k] = out.get(k, 0) + c
    return out

@claim("rates", "mtwo", "Leading and sub-leading exponentials: examples",
       r"\mathcal D_{(1,s)}(\lambda)\sim\sum_{b}e^{\,b\,\kappa\lambda^{\alpha}}\,\mathcal D_1,\qquad "
       r"\big|e^{\,b\kappa\lambda^\alpha}\big|=e^{\kappa|\lambda|^\alpha\,\mathrm{Re}(b\,e^{i\alpha\theta})},\quad "
       r"\alpha=\tfrac{q}{2(q-2)}",
       paper=("sec:conclusions", "eq:concl-Fib"),
       how=r"Group terms by exact cyclotomic keys. For $5\le q\le13$ in the formal recurrence "
           r"compare every competing rate with $a_s$ rotated from the nearer positive ray. "
           r"Use algebraic conjugation for equality and 192-bit Arb intervals for strict signs at "
           r"both ends, splitting at $\pi$. Sine interpolation gives the sign throughout each interval "
           r"because its length in $\alpha\theta$ is below $\pi$. The even values of $q$ are formal examples. "
           r"The plots are numerical illustrations.")
def rates(ctx, out):
    with flint.ctx.workprec(192):
        for q in range(5, 14):
            count = K.dominance(q)
            out.check(f"$q={q}$: the leading rate is the stated one in every sector, {count} comparisons", count > 0)
    out.text(r"The branches meet at $\theta=\pi$. For odd $q$ the two leading terms tie inside "
             r"the middle sector. For even $q$ the ray separates two sectors.")
    figs = [(5, 1), (7, 1), (7, 2), (9, 1), (9, 2), (9, 3)]
    out.html('<div class="polys">' + "".join(f"<figure>{K.rates_svg(q, s)}</figure>" for q, s in figs) + "</div>",
             r"Rates of all exponentials of $\mathcal D_{(1,2)}$ in $M(2,5)$; $\mathcal D_{(1,2)},\mathcal D_{(1,3)}$ in $M(2,7)$; "
             r"$\mathcal D_{(1,2)},\mathcal D_{(1,3)},\mathcal D_{(1,4)}$ in $M(2,9)$, coloured as the towers: blue $b=a_s$, "
             r"red $b=e^{-2\pi i\alpha}a_s$, coloured the least suppressed sub-leading ones, grey the others. The counts "
             r"below are \eqref{eq:concl-Fib}. The same exponentials in 3d, for $q\le13$, follow.")

@claim("distinct", "mtwo", "When are the exponentials distinct?",
       r"\text{the }M_{s}(n)\text{ exponents of every sector are distinct for }q\le21\text{ except }q=11,17",
       paper=("sec:conclusions",),
       how=r"Each exponent is $\zeta^{-n}(\zeta-\zeta^{-1})^{-1}\sum_te_t\,\zeta^{n_t}(\zeta^t-\zeta^{-t})$, compared exactly in "
           r"$\mathbb Z[x]/\Phi_{2(q-2)}(x)$. Where two monomials of $F$ give the same exponential, the coefficient of that "
           r"exponential is $2\mathcal D_1$, not $\mathcal D_1$: the multiplicities \eqref{eq:concl-Fib} count exponentials "
           r"with multiplicity.",
       cost="slow")
def distinct(ctx, out):
    rows, ok = [], True
    for q in QS:
        coll, where, total = 0, [], 0
        for cls in (0, 1):
            L, B0, nseed, X, D = K.sector_data(q, cls)
            for (s, n), (F, g, sep, mons) in D.items():
                count, keys = K.rate_counts(q, nseed, mons)
                ok &= count == K.count_formula(s+1, n, q)
                if (s+1, n, q) == (5, 4, 11):
                    out.check(r"$M(2,11)$, $\mathcal D_{(1,5)}$, sector $n=4$: 34 terms, 32 distinct exponents, two of them double",
                              count == 34 and sorted(keys.values()) == [1]*30 + [2]*2)
                total += count
                extra = sum(v - 1 for v in keys.values() if v > 1)
                if extra: coll += extra; where.append(f"$\\mathcal D_{{(1,{s + 1})}}$, $n={n}$")
        ok &= (coll > 0) == (q in (11, 17))
        rows.append([f"$M(2,{q})$", str(total), str(total-coll), str(coll), ", ".join(where[:4]) + (" …" if len(where) > 4 else "")])
    out.check(r"coincident exponentials occur exactly for $q=11,17$ among $q\le21$", ok)
    out.table(["model", "terms", "distinct per sector, summed", "coincidences", "where"], rows)
    out.text(r"So the statement that all coefficients are $\mathcal D_1$ holds term by term in the $F$-polynomials; for "
             r"$q=11,17$ some exponentials appear more than once, with coefficient $k\,\mathcal D_1$, $k\ge2$.")

# ----------------------------------------------------------------------------------------------
# 3. A2(2)
# ----------------------------------------------------------------------------------------------
section("a22", "The A₂⁽²⁾ chain in M(p,q): the general story",
    r"<b>The chain.</b> For $\phi_{1,2}$ the fundamental defect is $X=\mathcal D_{(1,1)+(1,2)}$. Fusing it with itself builds "
    r"$T^{(1)}=X,T^{(2)},T^{(3)},\dots$, where for $m\le q-2$ $T^{(m)}$ contains each of $(1,1),\dots,(1,m+1)$ once, and the last one, $T^{(q-1)}$, is found by fusion. Write $(C)_m$ for the "
    r"$m$-th relation of \eqref{eq:concl-A22}, $T^{(m)}(A\lambda)T^{(m)}(A^{-1}\lambda)=T^{(m)}(-\lambda)+T^{(m+1)}(\lambda)T^{(m-1)}(\lambda)$, "
    r"$A=e^{i\pi p/2q}$."
    r"<br><br><b>The first relations, in every model.</b> The $F$- and $R$-matrices of the $(1,s)$ row are rational functions of "
    r"$A$, so one exact computation over $\mathbb Q(A)$ holds in every model at once, except where a denominator vanishes. "
    r"This proves $(C)_1,\dots,(C)_4$ in every $M(p,q)$ with $q\ge9$ ($q\ge11$ for $p\equiv2$ mod 4)."
    r"<br><br><b>All relations, model by model.</b> Two exact sequences at each step give a recursion for $T^{(m+1)}$ without any "
    r"division, and the relations $(C)_1,\dots,(C)_{q-2}$ follow from it by a determinant identity. This is checked in each model of the next section."
    r"<br><br><b>How the chain ends.</b> It depends on $p$ mod 4."
    r"<ul><li>$p$ odd: $T^{(q-1)}(\lambda)=T^{(q-2)}(\lambda)$.</li>"
    r"<li>$p\equiv0$ mod 4: $T^{(q-1)}(\lambda)=J\,T^{(q-2)}(-\lambda)$.</li>"
    r"<li>$p\equiv2$ mod 4: from $m_0+1$ on, $m_0=\frac{q-3}2$, the defects $T^{(m)}$ with $m\lt q-2$ are reducible. The chain still continues to "
    r"$T^{(q-1)}$, which is neither $T^{(q-2)}$ nor $J\,T^{(q-2)}$ at any rescaled coupling (checked in 6 models).</li></ul>"
    r"In the first two cases the end of the chain is one closed relation of degree $q-1$ on $X$ alone (closed): the cubic "
    r"\eqref{Ising_rel_cubic} for Ising, the quartic \eqref{eq:TIMq2} for tricritical Ising. It is checked in 17 models and conjectured in general.")

section("a22ex", "The A₂⁽²⁾ chain in M(p,q): examples",
    r"<b>Closed chains</b> ($p$ odd or $p\equiv0$ mod 4, 15 models with $q\le11$). Each card shows the closed relation in full, then "
    r"every $(C)_m$ and the end of the chain. Ising and tricritical Ising are on their own pages: "
    r"<a href='../e8/index.html#claim-a22'>(a22)</a> and <a href='../e7/index.html#claim-quartic'>(quartic)</a>."
    r"<br><br><b>Reducible chains</b> ($p\equiv2$ mod 4, 6 models). Each card builds the chain to $T^{(q-1)}$, finds the first reducible "
    r"$T^{(m_0+1)}$, and shows that $(C)_{m_0+1}$, although true for the operators, does not come from a single exact sequence of the "
    r"representations built here."
    r"<br><br><b>Reducible products</b> (11 models). The ratios $\mu/\lambda$ at which $X(\mu)X(\lambda)$ is reducible."
    r"<br><br>Lists such as $(1,2,1)$ are dimension vectors: the multiplicities of $(1,1),(1,2),(1,3),\dots$ in the topological defect."
    r"<br><br>All of these are calculations in the diagonal $(1,s)$ row. For $p=2$ the labels are unfolded, before the Kac "
    r"identification; the $D$-series models are not tested.")

DIMVEC = (r"A list such as $(1,2,1)$ is a dimension vector: the multiplicities of $(1,1),(1,2),(1,3),\dots$ in the underlying "
          r"topological defect, here $(1,1)+2\,(1,2)+(1,3)$. ")

@claim("gen5", "a22", r"$(C)_1,\dots,(C)_4$ in every model with $q\ge9$ ($q\ge11$ for $p\equiv2$ mod 4)",
       r"(C)_m\ \text{for}\ m=1,\dots,4\quad\text{over}\ \mathbb Q(A)",
       paper=("eq:concl-A22",),
       how=DIMVEC + r"Maps found modulo primes at random $A$, rebuilt as rational functions of $A$, then every identity checked exactly. "
           r"The last check lists the orders $n$ of the roots of unity $A$ where a denominator vanishes; for $M(p,q)$, $A$ has "
           r"order $4q$, $q$ or $2q$ ($p$ odd, $p\equiv0$, $p\equiv2$ mod 4), hence the range $q\ge9$ ($q\ge11$).", live=False)
def gen5(ctx, out):
    A22.generic(5, out)

@claim("gen4", "a22", r"The same for $(C)_1,\dots,(C)_3$, in the browser",
       r"(C)_m\ \text{for}\ m=1,\dots,3\quad\text{over}\ \mathbb Q(A)",
       paper=("eq:concl-A22",), how=DIMVEC + r"As above, one step less (about 4 s natively).")
def gen4(ctx, out):
    A22.generic(4, out)

@claim("closed", "a22", r"The closed relation of degree $q-1$",
       r"T^{(q-1)}\big[X\big]=T^{(q-2)}\big[X\big](\lambda)\ \ (p\ \text{odd}),\qquad "
       r"T^{(q-1)}\big[X\big]=J\,T^{(q-2)}\big[X\big](-\lambda)\ \ (p\equiv0\ \text{mod}\ 4)",
       paper=("eq:concl-A22", "Ising_rel_cubic", "eq:TIMq2"),
       how=r"Two exact sequences give $T_{m+1}=T_m(A\lambda)X(A^{-m}\lambda)"
           r"-T_{m-1}(A^2\lambda)X(-A^{1-m}\lambda)+T_{m-2}(A^3\lambda)$. "
           r"Check the top isomorphism with $J$ on the left, every quadratic identity and all coefficients "
           r"against formal polynomial division. Generic commutativity uses ten exact maps for a "
           r"nine-column affine Hom system. No operator is cancelled. The all-model extension is conjectural.",
       live=False)
def closed(ctx, out):
    rel, ex = A22.closed_relation(3, 4); P = A22.paper_cubic()
    out.check(r"$M(3,4)$: the closed relation is the cubic \eqref{Ising_rel_cubic}, term by term ($X_k=\mathcal D_{1+\sigma}(\zeta^k\lambda)$)",
              ex and rel in (P, {k: -v for k, v in P.items()}))
    rel, ex = A22.closed_relation(4, 5); P = A22.paper_quartic()
    out.check(r"$M(4,5)$: the closed relation is the quartic \eqref{eq:TIMq2}, term by term ($X_{2j}=d_j$)",
              ex and rel in (P, {k: -v for k, v in P.items()}))
    rows, counts, ok = [], {}, True
    for p, q in [(3, 4), (4, 5)] + CHAIN:
        A22.closure(p, q)
        rel, ex = A22.closed_relation(p, q)
        deg = max(sum(e[:4 * q]) for e in rel)
        ok &= ex and deg == q - 1
        counts.setdefault(q, set()).add(len(rel))
        rows.append([f"$M({p},{q})$", str(deg), str(len(rel)), "yes" if ex else "no",
                     "\\eqref{Ising_rel_cubic}" if (p, q) == (3, 4) else "\\eqref{eq:TIMq2}" if (p, q) == (4, 5) else ""])
    out.check(r"183 sequences and 17 top isomorphisms verified. Both polynomials agree at degree $q-1$", ok)
    N = {q: min(v) for q, v in counts.items()}
    out.check(r"the number of terms depends only on $q$: " + ", ".join(f"{N[q]}" for q in sorted(N)) +
              r" for $q=4,\dots,11$, each the sum of the previous three", all(len(v) == 1 for v in counts.values())
              and all(N[q] == N[q - 1] + N[q - 2] + N[q - 3] for q in N if q - 3 in N))
    out.table(["model", "degree", "terms", "exact", "paper"], rows)
    rel, _ = A22.closed_relation(3, 5)
    out.math(A22.relation_latex(rel, 5), r"Example: $M(3,5)$, degree 4, $X_k=X(e^{i\pi k/10}\lambda)$")

CHAIN = [(3, 5), (5, 6), (3, 7), (5, 7), (4, 7), (3, 8), (5, 8), (7, 8), (4, 9), (8, 9), (5, 9), (3, 10), (7, 10), (4, 11), (3, 11)]
BREAK = [(2, 5), (2, 7), (2, 9), (6, 7), (6, 11), (10, 11)]
LIVE_Q = 9                     # models up to this q run in the browser

def _chain_claim(p, q):
    def chain_model(ctx, out, p=p, q=q):
        A22.closed_block(p, q, out)                 # the closed relation first, then the chain it rests on
        A22.chain(p, q, out)
    t = rf"T^{{({q - 2})}}(\lambda)" if p % 2 else rf"J\,T^{{({q - 2})}}(-\lambda)"
    claim(f"m{p}_{q}", "a22ex", f"$M({p},{q})$", rf"(C)_1,\dots,(C)_{{{q - 2}}},\qquad T^{{({q - 1})}}={t},"
          rf"\qquad\text{{closed relation of degree {q - 1} in }}X",
          paper=("eq:concl-A22",), live=q <= LIVE_Q, params={"p": p, "q": q})(chain_model)

def _break_claim(p, q):
    def break_model(ctx, out, p=p, q=q):
        A22.breaks(p, q, out)
    m0 = (q - 3) // 2
    claim(f"b{p}_{q}", "a22ex", f"$M({p},{q})$: a reducible $T^{{({m0 + 1})}}$, and the chain continues",
          rf"m_0={m0},\quad T^{{({m0+1})}}\ \text{{reducible}},\quad (C)_m\ \text{{is an exact sequence for }}m\le m_0",
          how=r"The two exact sequences of each step continue to $T^{(q-1)}$. In an exact sequence of representations the "
              r"ranks of the arrows are constrained. At $m=m_0+1$ the exact ranks violate this for both orders of the product, so "
              r"$(C)_{m_0+1}$ is not one exact sequence of these representations. It still holds for the operators, "
              r"because they are additive on exact sequences and the recursion implies it. At the top, the ratio of two loops "
              r"does not change when the coupling is rescaled, and it differs from that of $T^{(q-2)}$ and of $J\,T^{(q-2)}$.",
          paper=("eq:concl-A22",), live=q <= LIVE_Q, params={"p": p, "q": q})(break_model)

for _p, _q in CHAIN: _chain_claim(_p, _q)
for _p, _q in BREAK: _break_claim(_p, _q)

SCAN_MODELS = ((3, 4), (4, 5), (3, 5), (5, 6), (3, 7), (4, 7),
               (6, 7), (5, 8), (4, 9), (3, 10), (6, 11))

@claim("scan", "a22ex", rf"Where $X(\mu)X(\lambda)$ is reducible ({len(SCAN_MODELS)} models)",
       r"X(t\lambda)X(\lambda)\ \text{reducible}\iff t\in\{-A^{\pm3},\,A^{\pm2}\},\qquad t,\lambda\ne0",
       paper=("eq:concl-A22",),
       how=r"For the dimension vector $(2,2,1)$, reducibility is detected by a singular square arrow or a common "
           r"invariant line of the middle loops $L=h_{10}h_{01}$ and $M=h_{12}h_{21}$. We check that "
           r"$\det h_{10}\det h_{01}\det(LM-ML)$ is a nonzero constant times "
           r"$t(t+A^3)(t+A^{-3})(t-A^2)(t-A^{-2})$. Each arrow is affine in $t$, so the determinant product "
           r"has degree at most 12. Agreement at $4q>12$ distinct points proves the identity for all complex $t$.")
def scan(ctx, out):
    for p, q in SCAN_MODELS:
        out.text(f"$M({p},{q})$")
        A22.scan(p, q, out)
