# Infrared fixed points of defect flows from fusion relations: interactive companion

Interactive companion to

> F. Ambrosino, A. Konechny, I. Runkel, G. M. T. Watts,
> *Infrared fixed points of defect flows from fusion relations*.

The code constructs defects at proposed coupling rotations and verifies the resulting node identities.
The diagram can also be recovered from the constructed contents assuming a simple undirected graph and the stated constant terms.
This does not establish uniqueness of the rotations or of the physical asymptotic seed.
See [Mathematical checks and their scope](docs/certificates.md) for the derivations, hypotheses and limitations.

The website has a landing page and the following pages.

| page | model | part of the paper | package |
|---|---|---|---|
| `site/e8/index.html` | Ising, $(1,2)$ perturbation: the $E_8$ T-system | *The E8 T-system from perturbed defects* and *Subleading asymptotic defects* (labels `sec:E8_1`, `sec:E8_2`) | `e8defects/` |
| `site/e7/index.html` | tricritical Ising, $(1,2)$ perturbation: the twisted $E_7$ T-system | *The $E_7$ T-system* (`sec:E7`) | `e7defects/` |
| `site/outlook-series/index.html` | §8: the exceptional series and the adjoint coset field | *Discussion and Outlook* (`sec:conclusions`) | `outlook/` |
| `site/outlook-m2q/index.html` | §8: $\phi_{1,3}$ in $M(2,q)$: friezes, triangulations, $F$-polynomials, rates and towers | *Discussion and Outlook* (`sec:conclusions`) | `outlook/` |
| `site/outlook-a22/index.html` | §8: the $A_2^{(2)}$ chain of $\phi_{1,2}$ in $M(p,q)$ | *Discussion and Outlook* (`sec:conclusions`) | `outlook/` |
| `site/paper/index.html` | paper → code | every equation, table and figure of those sections, with links to calculations and their scope | `paper/` |

Each page lists every computational statement of its part of the paper. Each statement comes with the
Python code that checks it and the output of that code, and can be re-run in the browser. The E8 page
also has a guide to the code and an explorer that generates new fusion relations on demand. Both model pages
end with the sub-leading asymptotics: the frieze of multiplicities and an interactive 3d plot of the
asymptotic towers.

## Quick start

**View the pages.** Open `site/index.html` in a browser. KaTeX, plotly.js and the Python engine load
from a CDN, so an internet connection is needed. The pages show the recorded outputs straight away.
**Run** on a card re-executes that check in the browser. **Start Python engine** downloads about 25 MB
on first use (Pyodide, numpy, python-flint); the browser caches it.

Opened from disk, a page starts the engine in a `data:` worker; this has been tested in Chromium.
If a browser refuses it, serve the folder instead:

```
cd site && python3 -m http.server     # then open http://localhost:8000
```

**Run the checks natively.**

```
pip install -r requirements.txt pytest        # numpy, python-flint >= 0.9; pytest for the tests
python run_all.py                             # all models except E8 node 4
python run_all.py --model e7                  # choose e8, e7 or outlook
python run_all.py --node4                     # including the 928-dimensional E8 node-4 fusion (about 8 min more)
python run_all.py --model e8 --only c7,t5     # selected checks
STRICT_COVERAGE=1 python -m pytest -q tests  # includes negative controls, tensor and diagram tests
```

**Rebuild the site.**

```
python run_all.py --node4 --record
python build_site.py --release
```

Each result records its own UTC timestamp, environment, parameters and SHA-256 of the model's Python sources and
`run_all.py`. A Git revision and working tree status are included when available. A partial recording preserves earlier
entries with their original metadata. The release build checks every model for a complete passing run on the current
source, with node 4 included, and rejects mixed or partial recordings. The digest covers calculation code.
The paper snapshot has its own SHA-256. Auxiliary explorer and plot files are separate.

| option | effect |
|---|---|
| `--model` | build selected pages for local preview |
| `--scans` | recomputes the recorded E8 explorer scans in `recorded/e8/explorer.json` (about 2 min) |
| `--towers` | recomputes the E8 tower data in `recorded/e8/towers.json` (about 2 min); the E7 data take 0.3 s and are computed at every build |

## The E8 page

| section | content |
|---|---|
| 1. Quiver representations and fusion | the fundamental defect; rotations $\lambda\to\zeta^{u/2}\lambda$; homogeneity; the fusion of two fundamental defects; commutativity |
| 2. Eight defects from seven fusion relations | relations (c7)–(c2), each a certified short exact sequence. Each card shows the embedding, the basis that the new defect inherits from the fused space, its coupling matrices, and its loop traces. Also: End = C for all eight; the paper's coupling data, including the closed form at node 2; the loop spectra |
| 3. The E8 T-system by direct fusion | all eight nodes. Node 5 takes about a minute in the browser. Node 4 runs natively only |
| 4. The algebraic route | Gröbner basis of the cubic relation; $n_2,n_3\in I$; $g\,n_4\in I$; the invertibility of $g$; exceptional points; UV contents; generic T-system solutions |
| 5. Masses and fusing angles | Perron–Frobenius masses and the wedge; both channels of every constructing relation; the eight Coxeter orbits of the roots, with a picture of the Coxeter plane and the two sums of roots behind each relation; the poles of $S_{11}$ and $S_{12}$ |
| 6. Frieze | the table of subleading multiplicities: the mesh rule, and its regeneration from a seed of 1's |
| 7. Sub-leading towers in 3d | the exponents $b=b_1(i,n,k)$ of the sub-leading expansion (`Ising_sub_exp2` in `sec:E8_2`), i.e. the asymptotic towers in the 32 sectors, computed exactly as Laurent polynomials in the seed; the 170 towers of $\mathcal D_{1+\sigma}$ (blue, red and 168 sub-leading), their windows and the Stokes rule at every switching; an interactive 3d plot of $\theta\mapsto(\theta,\mathrm{Im}\,\mathcal E_b,\mathrm{Re}\,\mathcal E_b)$, $\mathcal E_b=\frac{f}{|f_k|}b\,e^{8i\theta/15}$ the free energy density of the term in units of $|f_k|$, for all eight defects (170 towers at node 8, 164,524 at node 4; the large sets are in `site/e8/towers/`, loaded when selected), with the projections onto the eye $(\theta,\mathrm{Im}\,\mathcal E)$, the suppression $(\theta,\mathrm{Re}\,\mathcal E)$ and the view along $\theta$ |
| 8. Reducible products and the explorer | for a pair of nodes, the code scans $T_a(\Delta)T_b(0)$ over $\Delta\in\mathbb Z/32$ (details below) |
| Guide: using the code | a tutorial in nine steps with editable cells that run in the browser: defects and $\mathbb Q(w)$, fusion, exact sequences ((c7) and (c4) step by step), isomorphisms, certification, upper bounds and irreducibility, the explorer, the Gröbner route, working with the repository. The cells live in `guide/guide.md` and are run by the tests |

The explorer in section 8 works as follows:

- where the product is irreducible, it certifies this;
- where it is reducible, it finds and certifies the constituents and prints the resulting fusion relation;
- it reads each two-term relation as bound states at fusing angles $U\in\{\Delta,32-\Delta\}$.

For example, the scans of $(8,8)$ and $(8,1)$ reproduce (c7), (c1), (c2), (Ising_rel4), (Ising_rel5)
and (Ising_rel6) together with the poles of $S_{11}$ and $S_{12}$. Recorded scans for 16 pairs are
included, and any pair can be decomposed live.

## The E7 page

| section | content |
|---|---|
| 1. Tricritical Ising, its quiver, and the fundamental defect | the braided fusion category (Ising$_7\times$Fib in a cyclotomic gauge over $\mathbb Q(\zeta_{40})$); the quiver and $\mathcal D_\sigma(\lambda)$; the charge $J$ and generic commutativity by degree bounds |
| 2. Constructing the seven defects | relations (c6), (c1), (c5), (c4), (c3), (c2), each a certified exact sequence |
| 3. The twisted E7 T-system | $T_a(u+1)T_a(u-1)=J^{n_a}+\prod_bT_b(u)^{I_{ab}}$ at all seven nodes, $n_a=1$ at nodes 2, 5, 7; periodicity $T_a(u+20)\cong J^{n_a}T_a(u)$ |
| 4. The tricritical Ising relations inside the T-system | `TIMrel3`, `TIMrel5` (= `eq:E7-TIMrel5`), the $A_2^{(2)}$ chain and the quartic `eq:TIMq2` (`quartic`), and the primary-gauge constants and the $3/7$ factor (numerical) |
| 5. Masses, bound states and coupling data | Perron–Frobenius masses and quantum dimensions; fusing angles; the seven Coxeter orbits of the roots, with a picture of the Coxeter plane and the two sums of roots behind each relation; the poles of $S_{11}$ and $S_{12}$; gauge-invariant coupling data |
| 6. Multiplicities of sub-leading defects | the IR defects of the towers lie in $\mathbb N[\mathbb Z_2]=\{A\,\mathcal D_1+B\,J\}$; their totals $T_a[n]$ form a twisted $E_7$ frieze over $\mathbb Z[\mathbb Z_2]$, which on $J=+1$ states is the $E_7$ frieze with two columns of 1's |
| 7. Sub-leading towers in 3d | the exact solution of the twisted T-system for the exponents, in both sectors $J=\pm1$; the 49 towers of $\mathcal D_\sigma$ on $\theta\in(0,\pi)$ and their IR defects; the Stokes rule for every change at a ray; a 3d plot for all seven defects in each sector |

## The outlook pages

One package, `outlook/`, recorded once (`python run_all.py --model outlook`), shown as three pages, listed
below. `site/outlook/index.html` lists them and forwards old links (`#claim-…`) to the right page.

| page | content |
|---|---|
| `outlook-series`: the exceptional series and the adjoint coset field | `eq:concl-coset`, `eq:cfixed` and `eq:concl-dimg` by polynomial factorisation at all classical ranks, plus the exceptional data and $E_{7+\frac12}$; the adjoint field as $\phi_{1,2}$ or $\phi_{2,1}$ of a minimal model; the $D$-series members, with $h_J$ and the number of primaries counted both from the coset and from the $D$-series modular invariant; the intermediate algebras of Landsberg–Manivel: on the sextonionic row only $E_{7+\frac12}$ has the level-2 null vector |
| `outlook-m2q`: $\phi_{1,3}$ in $M(2,q)$ | the reflected Fibonacci multiplicities for every label through odd $q=101$, with distinct rates counted separately through odd $q=21$; the Conway–Coxeter triangulation of the $q$-gon; $F$-polynomials and $g$-vectors (separation formula with principal coefficients), and the frieze of $F$-polynomials; the leading and sub-leading rates of every exponential (plots for $q=5,7,9$ and 3d towers for $q\le13$, coloured as on the $E_8$/$E_7$ pages); exact comparison of the exponents in $\mathbb Z[x]/\Phi_{2(q-2)}$ |
| `outlook-a22`: the $A_2^{(2)}$ chain in $M(p,q)$ | two sections. *The general story*: the relations through $m=4$ over $\mathbb Q(A)$ in every model with $q\ge9$ ($q\ge11$ for $p\equiv2$ mod 4), how the chain ends for each $p$ mod 4, and the closed relation of degree $q-1$ (checked in 17 models, conjectured in general). *Examples*: 15 closed chains, 6 chains with $p\equiv2$ mod 4 that continue through reducible defects, and the ratios at which $X(\mu)X(\lambda)$ is reducible in 11 models. |

The conjectured closure in general and the proposed non-diagonal extensions remain open. Even $q$ in the formal frieze computations do not represent coprime $M(2,q)$ models.

## Following the paper

The code never writes an equation number. Each check cites LaTeX labels of the paper (`paper=` in `@claim`), and texts
write `\eqref{label}` or `\ref{label}`. The pages show these as the paper's numbers, linked to `site/paper/index.html`,
and each card also shows its first cited equation as printed in the paper. The paper → code page goes the other way:
for each item in scope it lists the cards that cite it or gives a separate classification (`paper/coverage.json`).

When the paper changes:

```
python -m paper.codechecks --out .../codechecks.tex --tex .../p1-phys-flows-v3.tex
latexmk -pdf -outdir=/tmp/paperbuild p1-phys-flows-v3.tex                    # in the Overleaf clone
python paper/extract_labels.py --tex .../p1-phys-flows-v3.tex --aux /tmp/paperbuild/p1-phys-flows-v3.aux
python -m paper.coverage                                                    # what is stale, new, or open
python -m pytest -q tests/test_paper.py                                     # STRICT_COVERAGE=1: also fail on open items
python build_site.py
```

`paper/labels.json` records the hash of the main TeX file and Git information when available. A link indicates a citation. Read the evidence label to determine what was tested. `tests/test_paper.py` fails if a check cites a
label that is gone, or if an equation, table or figure in scope is neither cited by a check nor classified in
`paper/coverage.json` (statuses: definition, argument, literature, numerics, todo).

## How the checks work

The matrices of the couplings have entries in $K=\mathbb Q(w)$, $w=\zeta^{1/2}=e^{i\pi/16}$, and are stored
exactly. Run all checks with Python assertions enabled. The E8 construction verifies each returned
exact sequence and the expected quotient dimensions before caching a defect. At each T-system node the
claim checks the returned sequence and the isomorphism to the neighbour product, including vertex
dimensions, arrow equations and full rank at each vertex.

- **Search.** Morphisms (embeddings, quotients, isomorphisms) are found by linear algebra modulo
  primes $p\equiv1$ mod 32, at the 16 roots of $x^{16}+1$. They are lifted to $K$ by interpolation,
  Chinese remaindering and rational reconstruction.
- **Certification.** Denominators are cleared and the coefficients bounded by an explicit $B$. Vanishing
  is then checked modulo independent primes until their product exceeds $2B$.
- **Upper bounds.** A Hom dimension computed modulo $p$ is a rigorous upper bound on the exact one. This is
  how uniqueness of embeddings, $\mathrm{End}=\mathbb C$ and irreducibility are proved.
- **Prime size.** Natively the primes have 62 bits. In WebAssembly python-flint only accepts moduli below
  $2^{32}$, so the browser uses 31-bit primes. The proofs are the same; only the number of primes changes.

`docs/code-walkthrough.pdf` describes these algorithms in detail, with proofs.

The outlook scan of $X(t\lambda)X(\lambda)$ uses the two middle loops $L=h_{10}h_{01}$ and
$M=h_{12}h_{21}$ of the $(2,2,1)$ product. Over $\mathbb C$ reducibility is equivalent to
$\det h_{10}\det h_{01}\det(LM-ML)=0$. The code checks the degree-bounded polynomial identity over
the cyclotomic field. Each arrow is affine in $t$, so the degree is at most 12. Agreement at
$4q>12$ distinct points proves the factorisation for all complex ratios in each of the 11 models.

Run `python -m pytest -q tests/test_certificates.py` for the separate software checks. These compare
two modular reductions with the exact classification at every grid point and exercise the swap
isomorphism at one ratio per model. An inconclusive answer or a disagreement fails the diagnostic.
The public reducibility calculation uses only the exact polynomial.

The E7 page uses the E8 certification method over $\mathbb Q(e^{i\pi/20})$, with primes $p\equiv1$ mod 40 and the
16 roots of $\Phi_{40}$.

## Layout

```
e8defects/           the E8 library
  arith.py           Q(w), exact matrices, primes, interpolation, rational reconstruction
  quiver.py          Ising F and R, representations, shifts, fusion, basis labels
  morphisms.py       Hom spaces mod p, certified exact sequences and isomorphisms,
                     cyclic-vector method, irreducibility certificate
  pretty.py          LaTeX for elements and matrices of Q(w)
  e8.py              E8 data: Dynkin diagram, UV contents, masses
  claims.py          the statements of the paper, each with the function that checks it
  explore.py         decomposition of T_a(Delta) T_b(0): fusion relations generated on demand
  towers.py          exact exponents of the asymptotic towers in the 32 sectors (Z[e^{i pi/30}], Laurent march)
  coxeter.py         the picture of the 240 roots in the Coxeter plane, on the card (orbits)
  guidefile.py, report.py, runner.py   guide parser, structured output, entry points for the CLI and the browser
e7defects/           the E7 library
  cyclo.py           exact matrices over Q(zeta_40) (flint planes), multimodular reconstruction
  gquiver.py         quiver representations, rotations, fusion (label `fusion_couplings`) for a braided fusion category
  tim.py             tricritical Ising = Ising_7 x Fib in a cyclotomic gauge; D_sigma, D_{1+eps}, J
  gmorph.py          Hom spaces mod p, certified exact sequences, dense and cyclic-vector isomorphisms
  e7.py              E7 Dynkin data, UV contents, twists, masses
  towers.py          the twisted T-system for the exponents and IR defects in the 20 sectors (Z[e^{i pi/18}], both sectors J = +-1)
  coxeter.py         the picture of the 126 roots in the Coxeter plane, on the card (orbits)
  claims.py, pretty.py, report.py, runner.py
outlook/             the three outlook pages: deligne.py (exceptional series, D-series invariants, magic chart), cluster.py
                     (friezes, triangulations, cluster algebras with principal coefficients, F-polynomials), claims.py,
                     a22runs.py (the A2(2) checks) and a22/ (the (1,s) row of M(p,q) at A, quiver fusion, certified
                     exact sequences, MeatAxe, generic-A rational reconstruction)
paper/               the link to the paper: labels.json (from the paper's .tex and .aux), extract_labels.py,
                     refs.py (\eqref/\ref resolution), coverage.py and coverage.json (paper -> code),
                     codechecks.py (the links from the paper to the website)
run_all.py           command-line runner for the three packages
build_site.py        builds site/ from the claims, recorded/, paper/labels.json and web/
guide/guide.md       the E8 guide: text and runnable cells (parsed by e8defects/guidefile.py)
web/                 shared page template, style, app script, Pyodide worker; landing page and cards of the outlook pages
recorded/e8/         E8 recorded outputs (results.json), explorer scans (explorer.json), tower data (towers.json)
recorded/e7/         E7 recorded outputs (results.json)
recorded/outlook/    outlook recorded outputs (results.json)
recorded/pages.json  claim counts shown on the landing page
data/e8/, data/e7/   coupling matrices of the defects at lambda = 1 (JSON; E8 also Wolfram Language)
site/                the built website: one folder per page; e8/ and e7/ also hold copies of data/ and the large tower plots,
                     e8/ also the walkthrough. Generated by build_site.py, do not edit by hand
docs/                certificates.md (derivations, scope and limitations), code-walkthrough (the E8 algorithms, PDF and LaTeX)
tests/               the fast checks of all packages, the guide and the explorer; independent tests of the fusion rules,
                     the Laurent identities and the certificates; references to the paper
.github/workflows/   CI: checks on every push; site deployment to GitHub Pages
```

The three packages are independent, because each page loads only its own package into the browser. `report.py`,
`runner.py` and the morphism search are therefore similar in each of them, and `gquiver.py` is the same file in
`e7defects/` and `outlook/a22/`.

## Adding a statement

```python
@claim("myid", "construction", "Title shown on the card",
       r"\mathcal D_{1+\sigma}(\zeta\lambda)\,\dots",          # statement (LaTeX)
       paper=("eq:label", "eq:other-label"), how=r"why the computation proves it; cite with \eqref{eq:label}")
def myid(ctx, out):
    Z = fuse(ctx.X.shift(+2), ctx.T[7].shift(-1))
    ses = find_ses(ctx.X.shift(-2), Z, "myid")             # search, lift, certify
    out.check("the quotient has dimension vector (2,3,3)", ses.Q.dims == (2, 3, 3))
```

The page picks the new card up at the next `build_site.py`, with its statement, code and recorded output.

The same works in `e7defects/claims.py` and `outlook/claims.py`.

## Publishing

The website is <https://federicoambrosino.github.io/defect-flows/>. On every push to `main`,
`.github/workflows/pages.yml` builds `site/` from the recorded outputs and publishes it, and `checks.yml` runs the
fast checks. The E8 node-4 check runs on demand (*Run workflow*) or weekly.

## Citing

See [CITATION.cff](CITATION.cff): please cite the paper, and the repository if you use the code or data.

Version 1.0.0, the one cited in the paper, is archived on Zenodo: [doi:10.5281/zenodo.25397676](https://doi.org/10.5281/zenodo.25397676).

## Licence

The code is under the [MIT licence](LICENSE). The texts, figures and data are under
[CC BY 4.0](LICENSE-CC-BY-4.0.md), which also lists what it covers. Equations quoted from the paper
(`paper/labels.json`) remain under the terms of the paper.
