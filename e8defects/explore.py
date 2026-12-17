"""
explore.py -- decompose a fused defect T_a(Delta) T_b(0) and generate the fusion relation.

For Z = T_a(Delta) (x) T_b(0) the procedure is
  1. irreducibility certificate (morphisms.irreducible): if it succeeds, there is no relation;
  2. search for a sub-defect S, or else a quotient Q, among the candidates
         1, eps, T_c(s), T_c(s) T_d(t)           (s, t in Z/32),
     using necessary conditions (dimension vectors; the characteristic polynomials of the loops t_1,
     t_e of a sub-object or quotient divide those of Z) and then Hom spaces modulo p;
  3. certification of the exact sequence 0 -> S -> Z -> Q -> 0 (find_ses / find_onto);
  4. identification of the remaining term with a candidate (also products of three T's at a
     common shift), by a certified isomorphism -- or, failing that, a further decomposition of it;
  5. the bound-state reading of two-term relations: a term T_c sits at fusing angle U pi/30,
     U in {Delta, 32 - Delta}, with m_c^2 = m_a^2 + m_b^2 + 2 m_a m_b cos(U pi/30).
Every relation that is printed has been certified exactly; the search steps only propose candidates.
"""
import itertools, time
from .quiver import Rep, ARROWS, fuse, fuse_all, unit, eps_defect, content_latex
from .morphisms import (find_ses, find_onto, find_isomorphism, irreducible, hom_basis,
                        vec_to_maps, charpoly_sigma, shift_poly, roots, SEARCH_PRIMES)
from .pretty import defect_latex, shift_rep
from .e8 import CONTENT, MASS_INDEX, masses, fusing_angle_ok

def _dims_le(a, b): return all(x <= y for x, y in zip(a, b))

def _ring_mul(a, b):
    a1, s1, e1 = a; a2, s2, e2 = b
    return (a1 * a2 + s1 * s2 + e1 * e2, a1 * s2 + s1 * a2 + s1 * e2 + e1 * s2, a1 * e2 + e1 * a2 + s1 * s2)

class Term:
    """a constituent: 1, eps, T_c(s), a product of T's, or an unidentified piece"""
    def __init__(self, kind, nodes=(), shifts=(), dims=None):
        self.kind, self.nodes, self.shifts, self.dims = kind, tuple(nodes), tuple(s % 32 for s in shifts), dims
    def latex(self):
        if self.kind == "unit": return r"\mathcal{D}_{1}"
        if self.kind == "eps": return r"\mathcal{D}_{\epsilon}"
        if self.kind == "unknown": return rf"\mathcal{{D}}_{{{content_latex(self.dims)}}}^{{\,?}}"
        return "".join(defect_latex(content_latex(CONTENT[c]), s) for c, s in zip(self.nodes, self.shifts))
    def tlatex(self):
        if self.kind == "unit": return "1"
        if self.kind == "eps": return r"\epsilon"
        if self.kind == "unknown": return rf"[{content_latex(self.dims)}]^{{?}}"
        return "".join(f"T_{{{c}}}({shift_rep(s)})" for c, s in zip(self.nodes, self.shifts))
    def mass_node(self):
        if self.kind == "unit": return 0
        if self.kind == "T" and len(self.nodes) == 1: return self.nodes[0]
        return None

def _reduced_shift(Cm, s, r, p):
    """modular reduction of C^{(w^s)} from that of C: arrows into sigma times r^s"""
    rs = pow(r, s % 32, p)
    out = dict(Cm)
    for (t, u) in ARROWS:
        if t == 1: out[(t, u)] = Cm[(t, u)] * rs
    return out

class Family:
    """a product of T's with fixed relative shifts; fam(s) is the product rotated by w^s"""
    def __init__(self, nodes, rel, R, Cm, cps):
        self.nodes, self.rel, self.R, self.Cm, self.cps = nodes, rel, R, Cm, cps
    def term(self, s):
        return Term("T", self.nodes, tuple(s + d for d in self.rel))

class Decomposer:
    """caches modular data of the eight defects and of their products"""
    def __init__(self, ctx, p=None, j=0):
        ctx.require(*range(1, 9))
        self.ctx = ctx
        self.p = p or SEARCH_PRIMES[0]
        self.r = roots(self.p)[j]
        self.cache = {}

    def _family(self, nodes, rel):
        key = (nodes, rel)
        if key not in self.cache:
            R = fuse_all([self.ctx.T[c].shift(d) for c, d in zip(nodes, rel)])
            Cm = R.mod(self.p, self.r)
            self.cache[key] = Family(nodes, rel, R, Cm, charpoly_sigma(Cm, R.dims[1], self.p))
        return self.cache[key]

    def families(self, dims, level, exact=False):
        """level 1: single T's; level 2: products of two T's with independent shifts;
        level 3: products of three T's at a common shift."""
        ok = (lambda d: tuple(d) == tuple(dims)) if exact else (lambda d: _dims_le(d, dims))
        if level == 1:
            return [self._family((c,), (0,)) for c in range(1, 9) if ok(CONTENT[c])]
        if level == 2:
            out = []
            for c, d in itertools.combinations_with_replacement(range(1, 9), 2):
                if ok(_ring_mul(CONTENT[c], CONTENT[d])):
                    out += [self._family((c, d), (0, delta)) for delta in range(32)]
            return out
        out = []
        for nodes in itertools.combinations_with_replacement(range(1, 9), 3):
            cont = _ring_mul(_ring_mul(CONTENT[nodes[0]], CONTENT[nodes[1]]), CONTENT[nodes[2]])
            if ok(cont): out.append(self._family(nodes, (0, 0, 0)))
        return out

    def _shifts(self, fam, cpZ, divides):
        """overall shifts s for which the loop charpolys of fam(s) divide (or equal) those of Z"""
        p, r = self.p, self.r
        P1, Pe = fam.cps
        good = []
        for s in range(32):
            rs = pow(r, s, p)
            Q1 = shift_poly(P1, rs, p)
            if divides:
                if not (cpZ[0] % Q1).is_zero(): continue
                if not (cpZ[1] % shift_poly(Pe, rs, p)).is_zero(): continue
            else:
                if Q1 != cpZ[0] or shift_poly(Pe, rs, p) != cpZ[1]: continue
            good.append(s)
        return good

    def _exact(self, term):
        if term.kind == "unit": return unit()
        if term.kind == "eps": return eps_defect()
        return fuse_all([self.ctx.T[c].shift(s) for c, s in zip(term.nodes, term.shifts)])

    def _modular_pieces(self, W, Wm, cpW, sub):
        """candidate sub-objects (sub=True) or quotients of W, with modular injective/surjective maps"""
        p, r = self.p, self.r
        for kind, dims in (("unit", (1, 0, 0)), ("eps", (0, 0, 1))):
            if _dims_le(dims, W.dims):
                C = unit() if kind == "unit" else eps_defect()
                Cm = C.mod(p, r)
                basis, _ = hom_basis(Cm, Wm, C.dims, W.dims, p) if sub else hom_basis(Wm, Cm, W.dims, C.dims, p)
                if basis: yield Term(kind), C
        for level in (1, 2):
            for fam in self.families(W.dims, level):
                if tuple(fam.R.dims) == tuple(W.dims): continue      # proper pieces only
                for s in self._shifts(fam, cpW, divides=True):
                    Cm = _reduced_shift(fam.Cm, s, r, p)
                    dC = fam.R.dims
                    if sub:
                        basis, offs = hom_basis(Cm, Wm, dC, W.dims, p)
                        good = bool(basis) and all(m.rank() == dC[v] for v, m in vec_to_maps(basis[0], offs, dC, W.dims, p).items() if dC[v])
                    else:
                        basis, offs = hom_basis(Wm, Cm, W.dims, dC, p)
                        good = bool(basis) and all(m.rank() == dC[v] for v, m in vec_to_maps(basis[0], offs, W.dims, dC, p).items() if dC[v])
                    if good:
                        term = fam.term(s)
                        yield term, self._exact(term)

    def identify(self, W):
        """identify W with 1, eps, T_d(t), T_c(s)T_d(t) or a triple product (certified isomorphism)."""
        if W.dims == (1, 0, 0): return Term("unit")
        if W.dims == (0, 0, 1): return Term("eps")
        p, r = self.p, self.r
        Wm = W.mod(p, r)
        cpW = charpoly_sigma(Wm, W.dims[1], p)
        for level in (1, 2, 3):
            for fam in self.families(W.dims, level, exact=True):
                for s in self._shifts(fam, cpW, divides=False):
                    term = fam.term(s)
                    try:
                        find_isomorphism(self._exact(term), W, "identify")
                        return term
                    except AssertionError:
                        continue
        return None

    def factors(self, W, depth=3, top=False):
        """constituents of W, each step certified; returns (terms, identities per step)."""
        if not top:
            t = self.identify(W)
            if t is not None: return [t], []
        if depth == 0: return [Term("unknown", dims=W.dims)], []
        p, r = self.p, self.r
        Wm = W.mod(p, r)
        cpW = charpoly_sigma(Wm, W.dims[1], p)
        for term, S in self._modular_pieces(W, Wm, cpW, sub=True):
            try:
                ses = find_ses(S, W, "explore")
            except AssertionError:
                continue
            rest, cert = self.factors(ses.Q, depth - 1)
            return [term] + rest, [ses.identities] + cert
        for term, Q in self._modular_pieces(W, Wm, cpW, sub=False):
            try:
                onto = find_onto(W, Q, "explore")
            except AssertionError:
                continue
            rest, cert = self.factors(onto.K, depth - 1)
            return rest + [term], cert + [onto.identities]
        return [Term("unknown", dims=W.dims)], []

def decompose(ctx, a, b, delta, dec=None):
    """decompose Z = T_a(delta) (x) T_b(0); returns a dict (JSON-serialisable)."""
    t0 = time.time()
    dec = dec or Decomposer(ctx)
    Z = fuse(ctx.T[a].shift(delta), ctx.T[b])
    res = {"a": a, "b": b, "delta": delta % 32, "dims": list(Z.dims)}
    irr, info = irreducible(Z)
    res["irreducible"] = irr
    res["alg_dim"] = info.get("alg_dim")
    if irr:
        res["elapsed"] = round(time.time() - t0, 3)
        return res
    terms, cert = dec.factors(Z, depth=3, top=True)
    res["found"] = not (len(terms) == 1 and terms[0].kind == "unknown")
    res["identified"] = res["found"] and all(t.kind != "unknown" for t in terms)
    res["identities"] = sum(cert)
    lhs = defect_latex(content_latex(CONTENT[a]), delta) + defect_latex(content_latex(CONTENT[b]), 0)
    res["statement"] = lhs + " = " + " + ".join(t.latex() for t in terms)
    res["tstatement"] = f"T_{{{a}}}({shift_rep(delta)})\\,T_{{{b}}}(0) = " + " + ".join(t.tlatex() for t in terms)
    res["nterms"] = len(terms)
    m, _ = masses()
    ma, mb = m[a], m[b]
    d = delta % 32
    reading = []
    if len(terms) == 2:
        for t in terms:
            node = t.mass_node()
            if node is None:
                reading.append({"term": t.latex(), "U": None, "mass": None}); continue
            mc = 0.0 if node == 0 else m[node]
            Us = [U for U in sorted({d, (32 - d) % 32}) if 0 < U <= 30 and fusing_angle_ok(ma, mb, mc, U)]
            reading.append({"term": t.latex(), "U": Us[0] if Us else None,
                            "mass": "0" if node == 0 else f"m_{{{MASS_INDEX[node]}}}"})
    res["reading"] = reading
    res["elapsed"] = round(time.time() - t0, 3)
    return res

def scan(ctx, a, b, deltas=range(32), progress=None):
    dec = Decomposer(ctx)
    rows = []
    for d in deltas:
        r = decompose(ctx, a, b, d, dec)
        rows.append(r)
        if progress: progress(r)
    return rows
