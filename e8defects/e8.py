"""
e8.py -- E8 data in Bourbaki labelling: Dynkin diagram, UV contents of the eight defects, masses.

    1 - 3 - 4 - 5 - 6 - 7 - 8          node 8 = D_{1+sigma}  (mass m_1)
            |
            2
"""
import math
import numpy as np

E8_EDGES = [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4)]
NBR = {a: sorted([b for (x, y) in E8_EDGES for b in ((y,) if x == a else (x,) if y == a else ())]) for a in range(1, 9)}
NBR_ORDER = {1: [3], 2: [4], 3: [1, 4], 4: [2, 3, 5], 5: [4, 6], 6: [5, 7], 7: [6, 8], 8: [7]}
CONTENT = {8: (1, 1, 0), 7: (1, 2, 1), 6: (2, 3, 3), 5: (4, 6, 5), 4: (8, 12, 8), 1: (1, 1, 1), 3: (2, 4, 3), 2: (1, 2, 2)}
MASS_INDEX = {8: 1, 1: 2, 7: 3, 2: 4, 6: 5, 3: 6, 5: 7, 4: 8}         # node a carries m_{MASS_INDEX[a]}
CONSTRUCTION_ORDER = [8, 7, 6, 5, 4, 1, 3, 2]
PARITY = {8: 0, 6: 0, 4: 0, 1: 0, 7: 1, 5: 1, 3: 1, 2: 1}            # bipartite colouring of the T-system

# closed forms of m_a / m_1 (Zamolodchikov)
_c = math.cos; _p = math.pi; _m2 = 2 * _c(_p / 5)
MASS_CLOSED = {8: (r"1", 1.0), 1: (r"2\cos\frac{\pi}{5}", _m2), 7: (r"2\cos\frac{\pi}{30}", 2 * _c(_p / 30)),
               2: (r"4\cos\frac{\pi}{5}\cos\frac{7\pi}{30}", 2 * _m2 * _c(7 * _p / 30)),
               6: (r"4\cos\frac{\pi}{5}\cos\frac{2\pi}{15}", 2 * _m2 * _c(2 * _p / 15)),
               3: (r"4\cos\frac{\pi}{5}\cos\frac{\pi}{30}", 2 * _m2 * _c(_p / 30)),
               5: (r"8\cos^2\frac{\pi}{5}\cos\frac{7\pi}{30}", 4 * _m2 * _c(_p / 5) * _c(7 * _p / 30)),
               4: (r"8\cos^2\frac{\pi}{5}\cos\frac{2\pi}{15}", 4 * _m2 * _c(_p / 5) * _c(2 * _p / 15))}

def incidence():
    I = np.zeros((8, 8))
    for a, b in E8_EDGES: I[a - 1, b - 1] = I[b - 1, a - 1] = 1
    return I

def masses():
    """Perron-Frobenius eigenvector of the incidence matrix, normalised to m = 1 at node 8."""
    I = incidence()
    w, v = np.linalg.eigh(I)
    m = np.abs(v[:, -1]); m = m / m[7]
    return {a: float(m[a - 1]) for a in range(1, 9)}, w

def mass_of(node):
    """mass of a node (0 = vacuum)"""
    if node == 0: return 0.0
    return masses()[0][node]

def fusing_angle_ok(ma, mb, mc, U, tol=1e-9):
    """bound-state condition m_c^2 = m_a^2 + m_b^2 + 2 m_a m_b cos(U pi/30)."""
    return abs(mc * mc - (ma * ma + mb * mb + 2 * ma * mb * math.cos(U * math.pi / 30))) < tol
