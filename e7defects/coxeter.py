r"""
coxeter.py -- the picture of the card (orbits): the 126 roots of E7 projected to the Coxeter plane.

The points are the exact projections computed by the check, elements of Z[x]/Phi_36(x), evaluated at x = e^{i pi/18}.
For each fusion relation T_a(u+s) T_b(u-r) = T_c(u) + J^{n_a} T_d(u+v) two sums of roots are drawn, at u = eps_c:
    alpha  + beta = gamma     the first term,
    alpha' + beta = delta     the second term; alpha' is alpha turned by -20 steps, lambda -> -lambda,
                              and T_a(u+s) = J^{n_a} T_a(u+s-20) gives the factor J^{n_a}.
The relation is chosen with radio buttons and the style sheet alone, so the figure needs no script of the page.
(The E8 page has its own version, e8defects/coxeter.py: each model's package is loaded and recorded on its own.)
"""
import cmath, math
from .e7 import MASS_INDEX, PARITY, TWIST

FIRST, SECOND, SHARED = "#2a66b3", "#c2570c", "#1f2328"
S, W, H, CX, CY = 74, 700, 660, 350, 300                  # pixels per unit of f_a/f; size and centre
SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")

def value(p):
    """the complex number of a polynomial in x = e^{i pi/18}"""
    return sum(int(c) * cmath.exp(1j * math.pi * k / 18) for k, c in enumerate(p.coeffs()))

def _xy(z): return CX + S * z.real, CY - S * z.imag
def _name(a, k): return f"T{str(a).translate(SUB)}(u{'' if k == 0 else f'+{k}' if k > 0 else f'−{-k}'})"
def _tex(a, k): return f"T_{a}(u{'' if k == 0 else f'{k:+d}'})"

def _line(p, q, col, w=2, dash=False, arrow=None):
    (x1, y1), (x2, y2) = _xy(p), _xy(q)
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{col}" stroke-width="{w}"'
            + (' stroke-dasharray="5 4"' if dash else "") + (f' marker-end="url(#cox-{arrow})"' if arrow else "") + "/>")

def _label(z, direction, text):
    d = direction / abs(direction)
    x, y = _xy(z); x += 11 * d.real; y -= 13 * d.imag
    anchor = "start" if d.real > 0.3 else "end" if d.real < -0.3 else "middle"
    return (f'<text x="{x:.1f}" y="{y + 4:.1f}" text-anchor="{anchor}" fill="#1f2328" stroke="#fff" stroke-width="4" '
            f'paint-order="stroke">{text}</text>')

def sums(point, rel):
    """the five points alpha, beta, gamma, alpha', delta of one relation (delta = 0 for the term 1)"""
    a, s, b, r, c, d, v = rel
    u = PARITY[c]
    return (point(a, u + s), point(b, u - r), point(c, u), point(a, u + s - 20), point(d, u + v) if d else 0j)

def _variant(i, point, rel):
    a, s, b, r, c, d, v = rel
    al, be, ga, al2, de = sums(point, rel)
    o = [f'<g class="v v{i}">',
         _line(al, ga, FIRST, 1.2, True), _line(be, ga, FIRST, 1.2, True),
         _line(0, al, FIRST, arrow="first"), _line(0, ga, FIRST, 3.2, arrow="first"),
         _line(0, al2, SECOND, arrow="second")]
    if d:
        o += [_line(al2, de, SECOND, 1.2, True), _line(be, de, SECOND, 1.2, True), _line(0, de, SECOND, 3.2, arrow="second")]
    o.append(_line(0, be, SHARED, arrow="shared"))
    side = ga / abs(ga) * 1j                               # alpha lies on one side of gamma, beta on the other
    turn = cmath.phase(de / be) if d else math.pi          # delta close to beta: keep their two labels apart
    near = abs(turn) < 0.7
    o += [_label(al, side + 0.35 * al / abs(al), _name(a, s)), _label(be, be if near else -side + 0.35 * be / abs(be), _name(b, -r)),
          _label(ga, ga, _name(c, 0)), _label(al2, al2, _name(a, s - 20))]
    if d: o.append(_label(de, de / abs(de) * 1j * math.copysign(1, turn) if near else de, _name(d, v)))
    return "".join(o) + "</g>"

def figure(table, proj, relations):
    """html of the figure. table[a, u]: the roots; proj: root -> Z[x]/Phi_36; relations: (label, (a, s, b, r, c, d, v))"""
    pts = {k: value(proj(root)) for k, root in table.items()}
    point = lambda a, u: pts[a, u % 36]
    o = [f'<svg viewBox="0 0 {W} {H}" width="100%" style="max-width:{W}px" xmlns="http://www.w3.org/2000/svg" role="img" '
         'aria-label="The 126 roots of E7 projected to the Coxeter plane, on eight rings, with the roots of one fusion relation" '
         'font-family="var(--sans), sans-serif" font-size="13"><defs>']
    for name, col in (("first", FIRST), ("second", SECOND), ("shared", SHARED)):
        o.append(f'<marker id="cox-{name}" viewBox="0 0 8 8" refX="7.5" refY="4" markerWidth="9" markerHeight="9" '
                 f'markerUnits="userSpaceOnUse" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="{col}"/></marker>')
    o.append("</defs>")
    rings = sorted(MASS_INDEX, key=MASS_INDEX.get)
    for a in rings:
        o.append(f'<circle cx="{CX}" cy="{CY}" r="{S * abs(point(a, PARITY[a])):.1f}" fill="none" stroke="#e3e0d8"/>')
    for (a, u), z in pts.items():
        x, y = _xy(z)
        o.append(f'<circle class="root" cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#8a93a3" stroke="#fff" stroke-width="0.8">'
                 f'<title>node {a}, u = {u}: radius m{str(MASS_INDEX[a]).translate(SUB)}/m₁ = {abs(z):.3f}</title></circle>')
    o += [_variant(i, point, rel) for i, (_, rel) in enumerate(relations)]
    y0 = H - 46                                            # ruler: which ring is which mass
    o.append(f'<line x1="{CX}" x2="{CX + S * abs(point(4, PARITY[4])):.1f}" y1="{y0}" y2="{y0}" stroke="#8a93a3"/>'
             f'<circle cx="{CX}" cy="{y0}" r="2" fill="#8a93a3"/>'
             f'<text x="{CX - 10}" y="{y0 + 4}" text-anchor="end" fill="#5d6470">radii of the rings</text>')
    for a in rings:
        x, up = CX + S * abs(point(a, PARITY[a])), MASS_INDEX[a] % 2
        o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{y0 - 5}" y2="{y0 + 5}" stroke="#8a93a3"/>'
                 f'<text x="{x:.1f}" y="{y0 - 10 if up else y0 + 19}" text-anchor="middle" fill="#1f2328">'
                 f'm{str(MASS_INDEX[a]).translate(SUB)}</text>')
    o.append("</svg>")

    radios, chips, notes = [], [], []
    for i, (lab, (a, s, b, r, c, d, v)) in enumerate(relations):
        radios.append(f'<input type="radio" name="cox" id="cox-r{i}"{" checked" if i == 0 else ""}>')
        chips.append(f'<label for="cox-r{i}">$T_{a}T_{b}\\to T_{c}$</label>')
        J = r"J\," if TWIST[a] else ""
        turned = f"${_tex(a, s)}={J}{_tex(a, s - 20)}$"
        if d:
            paper_v = v + 20 if v == -10 else v            # the paper writes T_1(u+10) for T_1(u-10)
            rhs = f"{J}{_tex(d, paper_v)}"
            second = (f"The second term (orange) is ${rhs}{f'={J}{_tex(d, v)}' if paper_v != v else ''}$: "
                      f"the same product, with {turned}.")
        else:
            rhs = "J" if TWIST[a] else "1"
            second = f"For the second term, ${rhs}$, write {turned} (orange): the two roots cancel."
        notes.append(f'<p class="v v{i}">\\eqref{{{lab}}}: ${_tex(a, s)}\\,{_tex(b, -r)}={_tex(c, 0)}+{rhs}$. '
                     f'The first term (blue) is $T_{c}$. {second}</p>')
    return ('<div class="cox">' + "".join(radios) + '<div class="chips" aria-label="fusion relation">' + "".join(chips) + "</div>"
            + '<div class="plane">' + "".join(o) + '</div><div class="notes">' + "".join(notes) + "</div></div>")
