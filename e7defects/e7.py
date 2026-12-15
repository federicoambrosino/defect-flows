"""
e7.py -- E7 data in Bourbaki labelling and the dictionary to tricritical Ising defects.

    1 - 3 - 4 - 5 - 6 - 7          node 7 = D_sigma  (mass m_1, minuscule 56)
            |
            2
Quiver vertices: 0 = 1, 1 = eps, 2 = eps', 3 = eps'', 4 = sigma, 5 = sigma'.
"""
import math
import numpy as np

E7_EDGES = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (2, 4)]
NODES = [7, 1, 2, 6, 3, 5, 4]                                     # ordered by mass
NBR = {a: sorted([b for (x, y) in E7_EDGES for b in ((y,) if x == a else (x,) if y == a else ())]) for a in range(1, 8)}
NBR_ORDER = {7: [6], 6: [5, 7], 5: [4, 6], 4: [2, 3, 5], 3: [1, 4], 2: [4], 1: [3]}
CONTENT = {7: (0, 0, 0, 0, 1, 0), 6: (1, 1, 1, 0, 0, 0), 5: (0, 0, 0, 0, 2, 2), 4: (2, 3, 3, 1, 0, 0),
           1: (1, 1, 0, 0, 0, 0), 3: (1, 2, 1, 0, 0, 0), 2: (0, 0, 0, 0, 1, 1)}
TWIST = {7: 1, 5: 1, 2: 1, 6: 0, 4: 0, 3: 0, 1: 0}                 # n_a: T_a(u+1)T_a(u-1) = J^{n_a} + ...
PARITY = {7: 0, 5: 0, 3: 0, 2: 0, 6: 1, 4: 1, 1: 1}                # bipartite colouring of the diagram
MASS_INDEX = {7: 1, 1: 2, 2: 3, 6: 4, 3: 5, 5: 6, 4: 7}
_c, _p = math.cos, math.pi
MASS_CLOSED = {7: (r"1", 1.0), 1: (r"2\cos\frac{5\pi}{18}", 2 * _c(5 * _p / 18)), 2: (r"2\cos\frac{\pi}{9}", 2 * _c(_p / 9)),
               6: (r"2\cos\frac{\pi}{18}", 2 * _c(_p / 18)), 3: (r"4\cos\frac{\pi}{18}\cos\frac{5\pi}{18}", 4 * _c(_p / 18) * _c(5 * _p / 18)),
               5: (r"4\cos\frac{\pi}{9}\cos\frac{2\pi}{9}", 4 * _c(_p / 9) * _c(2 * _p / 9)),
               4: (r"4\cos\frac{\pi}{18}\cos\frac{\pi}{9}", 4 * _c(_p / 18) * _c(_p / 9))}
QDIM_CLOSED = {7: r"\sqrt2\,\varphi", 1: r"1+\varphi", 2: r"\sqrt2\,(1+\varphi)", 6: r"1+2\varphi", 3: r"1+3\varphi",
               5: r"2\sqrt2\,(1+\varphi)", 4: r"3+6\varphi"}
H = 18                                                             # Coxeter number; one step = i pi/18 in rapidity

def incidence():
    I = np.zeros((7, 7))
    for a, b in E7_EDGES: I[a - 1, b - 1] = I[b - 1, a - 1] = 1
    return I

def masses():
    """Perron-Frobenius eigenvector of the incidence matrix, normalised to m = 1 at node 7."""
    w, v = np.linalg.eigh(incidence())
    m = np.abs(v[:, -1]); m = m / m[6]
    return {a: float(m[a - 1]) for a in range(1, 8)}, w

def qdims():
    """quantum dimensions of the UV contents on the vacuum (1, eps, eps', eps'', sigma, sigma')"""
    phi = (1 + 5 ** 0.5) / 2
    d = [1, phi, phi, 1, 2 ** 0.5 * phi, 2 ** 0.5]
    return {a: sum(n * x for n, x in zip(CONTENT[a], d)) for a in CONTENT}

def triangle(ma, s, mb, r):
    """m_a e^{i pi s/18} + m_b e^{-i pi r/18}"""
    return ma * complex(_c(_p * s / H), math.sin(_p * s / H)) + mb * complex(_c(_p * r / H), -math.sin(_p * r / H))
