"""Rational reconstruction of the active (two-level) directional test."""

import sympy as S
from itertools import product
from column import W
from math import prod

g = S.diag(1, 1, 6)
# D expressed after reflecting first axis and dividing third component by sqrt(6).
modes = S.eye(9)


def evaluate(i, j):
    u, x = [(1, 0), (0, 1), (-1, 0), (0, -1)][i % 4]
    v, y = [(1, 0), (0, 1), (-1, 0), (0, -1)][j % 4]
    f = S.Matrix([[1, v, y, u, u * v, u * y, x, x * v, x * y]])
    return S.diag(f, f, f)


pack = S.Matrix.vstack
one, v, Y, u, uv, uY, X, Xv, XY = [modes[:, k] for k in range(9)]
a, b, c = 3 * X + 2 * Xv, 3 * Y + 2 * uY, one - u - v - uv
d = pack(a, b, c)


def G(i, j):
    A = evaluate(i, j)
    return A.T * g * A


L = []
Q = S.zeros(27)
Z = S.zeros(1, 27)
for i, j in product(range(4), repeat=2):
    A = evaluate(i, j)
    M = G(i, j)
    s = (-1) ** (i + j)
    r = 2 * s * d.T * M
    Z += W[i, j] * r
    L.append(r)
    Q -= W[i, j] * s * M
    for p, q in [(1, 0), (0, 1)]:
        B = (evaluate(i + p, j + q) - evaluate(i - p, j - q)) / 2
        f = d.T * (A.T * g * B + B.T * g * A)
        Q += W[i, j] * (f.T * f)
L = pack(*L)
K = S.Matrix.hstack(*L.nullspace())
R = K.T * Q * K
assert Z.is_zero_matrix and L.rank() == 15 and R.rank() == 7
# Compute inertia by characteristic coefficients of det(t I + R).
t = S.Symbol("t")
poly = (-R).charpoly(t)
assert all(v >= 0 for v in poly.all_coeffs())
assert sum(v > 0 for v in map(int, poly.all_coeffs())) == 8
zero = S.zeros(9, 1)
T = S.Matrix.hstack(
    pack(3 * u + 2 * uv, -2 * XY, X + Xv),
    pack(-2 * XY, 3 * v + 2 * uv, Y + uY),
    pack(-b, a, zero),
    pack(-6 * c, zero, a),
    pack(zero, -6 * c, b),
)
assert T.rank() == 5 and (L * T).is_zero_matrix and (K.T * Q * T).is_zero_matrix
assert not (
    K.T
    * sum(
        (W[i, j] * (-1) ** (i + j) * G(i, j) for i, j in product(range(4), repeat=2)),
        S.zeros(27),
    )
    * K
).is_zero_matrix
print("rank", L.rank(), "nullity", K.cols, "positive", R.rank(), "orbit", T.rank())
print("det(t I + R) coefficients", poly.all_coeffs())
