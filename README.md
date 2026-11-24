# ising-e8-defects

Interactive companion to Section 6.2, *The E8 T-system from perturbed defects*, and to the appendix
*Details of the E8 construction* of

> F. Ambrosino, A. Konechny, I. Runkel, G. M. T. Watts,
> *Infrared fixed points of defect flows from fusing relations*.

This repository lists every computational statement of that section and appendix. Each statement
comes with the Python code that checks it and the output of that code. The page `site/index.html`
shows all of this. It can re-run each check in the browser, and its explorer generates new fusing
relations on demand.

## Quick start

**View the page.** Open `site/index.html` in a browser. KaTeX and the Python engine load from a CDN,
so an internet connection is needed; plotly.js (for the 3d plot) is loaded the same way. The page shows the recorded outputs straight away. **Run** on a
card re-executes that check in the browser. **Start Python engine** downloads about 25 MB on first
use (Pyodide, numpy, python-flint); the browser caches it.

Opened from disk, the page starts the engine in a `data:` worker; this has been tested in Chromium.
If a browser refuses it, serve the folder instead:

```
cd site && python3 -m http.server     # then open http://localhost:8000
```

**Run the checks natively.**

```
pip install -r requirements.txt          # numpy, python-flint >= 0.9
python run_all.py                        # all checks except node 4 (about 2.5 min; the exact march takes 1.5 min)
python run_all.py --node4                # including the 928-dimensional node-4 fusion (about 8 min)
python run_all.py --only c7,t5,groebner  # selected checks
```

**Rebuild the page.**

```
python run_all.py --record recorded/results.json [--node4]   # record the outputs
python build_site.py [--scans] [--towers] [--aux paper.aux]  # write site/index.html
```

| option | effect |
|---|---|
| `--scans` | recomputes the recorded explorer scans in `recorded/explorer.json` (about 2 min) |
| `--towers` | recomputes the data of the 3d plot in `recorded/towers.json` (about 1.5 min) |
| `--aux` | reads the paper's `.aux` file, so the cards show the paper's equation numbers instead of LaTeX labels |

## What is on the page

| section | content |
|---|---|
| 1. Quiver representations and fusion | the fundamental defect; rotations $\lambda\to\zeta^{u/2}\lambda$; homogeneity; the fusion of two fundamental defects; commutativity |
| 2. Eight defects from seven fusing relations | relations (c7)–(c2), each a certified short exact sequence. Each card shows the embedding, the basis that the new defect inherits from the fused space, its coupling matrices, and its loop traces. Also: End = C for all eight; the paper's coupling data, including the closed form at node 2; the loop spectra |
| 3. The E8 T-system by direct fusion | all eight nodes. Node 5 takes about a minute in the browser. Node 4 runs natively only |
| 4. The algebraic route | Gröbner basis of the cubic relation; $n_2,n_3\in I$; $g\,n_4\in I$; the invertibility of $g$; exceptional points; UV contents; generic T-system solutions |
| 5. Masses and fusing angles | Perron–Frobenius masses and the wedge; both channels of every constructing relation; the poles of $S_{11}$ and $S_{12}$ |
| 6. Frieze | the table of subleading multiplicities: the mesh rule, and its regeneration from a seed of 1's |
| Guide: using the code | a tutorial in nine steps with editable cells that run in the browser: defects and $\mathbb Q(w)$, fusion, exact sequences ((c7) and (c4) step by step), isomorphisms, certification, upper bounds and irreducibility, the explorer, the Gröbner route, working with the repository. The cells live in `guide/guide.md` and are run by the tests |
| 7. Sub-leading towers in 3d | the exponents $C_a(n)$ of the asymptotic towers in the 32 sectors, computed exactly as Laurent polynomials in the seed; the 170 towers of $\mathcal D_{1+\sigma}$ (blue, red and 168 sub-leading), their windows and the Stokes rule at every switching; an interactive 3d plot of $\theta\mapsto(\theta,\mathrm{Im}\,f_c,\mathrm{Re}\,f_c)$ for $\mathcal D_{1+\sigma}$, $\mathcal D_{1+\sigma+\epsilon}$, $\mathcal D_{1+2\sigma+\epsilon}$, with the projections onto the eye $(\theta,\mathrm{Im}\,f)$, the suppression $(\theta,\mathrm{Re}\,f)$ and the view along $\theta$ |
| 8. Reducible products and the explorer | for a pair of nodes, the code scans $T_a(\Delta)T_b(0)$ over $\Delta\in\mathbb Z/32$ (details below) |

The explorer in section 8 works as follows:

- where the product is irreducible, it certifies this;
- where it is reducible, it finds and certifies the constituents and prints the resulting fusing relation;
- it reads each two-term relation as bound states at fusing angles $U\in\{\Delta,32-\Delta\}$.

For example, the scans of $(8,8)$ and $(8,1)$ reproduce (c7), (c1), (c2), (Ising_rel4), (Ising_rel5)
and (Ising_rel6) together with the poles of $S_{11}$ and $S_{12}$. Recorded scans for 16 pairs are
included, and any pair can be decomposed live.

## How the checks work

The matrices of the couplings have entries in $K=\mathbb Q(w)$, $w=\zeta^{1/2}=e^{i\pi/16}$, and are stored
exactly. Every exact identity a statement rests on is proved independently, so a wrong lift can only
cause a retry, never a false PASS.

- **Search.** Morphisms (embeddings, quotients, isomorphisms) are found by linear algebra modulo
  primes $p\equiv1$ mod 32, at the 16 roots of $x^{16}+1$. They are lifted to $K$ by interpolation,
  Chinese remaindering and rational reconstruction.
- **Certification.** Denominators are cleared and the coefficients bounded by an explicit $B$. Vanishing
  is then checked modulo independent primes until their product exceeds $2B$.
- **Upper bounds.** A Hom dimension computed modulo $p$ is a rigorous upper bound on the exact one. This is
  how uniqueness of embeddings, $\mathrm{End}=\mathbb C$ and irreducibility are proved.
- **Prime size.** Natively the primes have 62 bits. In WebAssembly python-flint only accepts moduli below
  $2^{32}$, so the browser uses 31-bit primes. The proofs are the same; only the number of primes changes.

`docs/code-walkthrough.pdf` describes the algorithms in detail. It was written for the earlier
ancillary scripts, which map onto this package as follows:

| earlier script | this package |
|---|---|
| `e8core.py` | `arith.py` |
| `e8quiver.py` | `quiver.py` |
| `e8modular.py` | `morphisms.py` |
| `ising_e8.py` [A]–[L] | `claims.py` |

## Layout

```
e8defects/           the library
  arith.py           Q(w), exact matrices, primes, interpolation, rational reconstruction
  quiver.py          Ising F and R, representations, shifts, fusion, basis labels
  morphisms.py       Hom spaces mod p, certified exact sequences and isomorphisms,
                     cyclic-vector method, irreducibility certificate
  pretty.py          LaTeX for elements and matrices of Q(w)
  e8.py              E8 data: Dynkin diagram, UV contents, masses
  claims.py          the statements of the paper, each with the function that checks it
  explore.py         decomposition of T_a(Delta) T_b(0): fusing relations generated on demand
  towers.py          exact exponents of the asymptotic towers in the 32 sectors (Z[e^{i pi/30}], Laurent march)
  report.py, runner.py   structured output; entry points for the CLI and the browser
run_all.py           command-line runner
build_site.py        builds site/index.html from claims + recorded/ + web/
guide/guide.md       the guide: text and runnable cells (parsed by e8defects/guidefile.py)
web/                 page template, style, app script, Pyodide worker
recorded/            recorded outputs (results.json), explorer scans (explorer.json), tower data (towers.json)
data/                coupling matrices of the eight defects at lambda = 1, paper gauge (JSON, Wolfram Language)
site/                the built page (+ docs/)
docs/                code walkthrough (PDF and LaTeX)
tests/               pytest wrapper around the fast checks
.github/workflows/   CI: checks on every push; page deployment to GitHub Pages
```

## Adding a statement

```python
@claim("myid", "construction", "Title shown on the card",
       r"\mathcal D_{1+\sigma}(\zeta\lambda)\,\dots",          # statement (LaTeX)
       paper="eq:label", how=r"why the computation proves it, with $\LaTeX$")
def myid(ctx, out):
    Z = fuse(ctx.X.shift(+2), ctx.T[7].shift(-1))
    ses = find_ses(ctx.X.shift(-2), Z, "myid")             # search, lift, certify
    out.check("the quotient has dimension vector (2,3,3)", ses.Q.dims == (2, 3, 3))
```

The page picks the new card up at the next `build_site.py`, with its statement, code and recorded output.

## Publishing

1. Create the repository (`git init`, commit, push).
2. Enable GitHub Pages with *GitHub Actions* as the source.
3. On every push, `.github/workflows/pages.yml` builds `site/` and deploys it, and `checks.yml` runs the fast checks.
4. The node-4 check runs on demand (*Run workflow*) or weekly.

Licence: to be agreed by the authors.
