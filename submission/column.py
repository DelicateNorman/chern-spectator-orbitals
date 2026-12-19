"""Exact test in Q(sqrt(6)), using Sylvester's criterion."""

import sympy as S
from itertools import product
from math import lcm

r = S.sqrt(6)
I = S.I
E = S.Rational(49, 2) - 10 * r
W = S.Matrix([[5, 6, 25, 6], [6, 10, 30, 10], [25, 30, 55, 30], [6, 10, 30, 10]])
D = (
    S.Matrix(
        [
            [-49, -6, 246, -6],
            [-6, 61, -301, 61],
            [246, -301, 541, -301],
            [-6, 61, -301, 61],
        ]
    )
    / 10
)
grid = [(1, 0), (0, 1), (-1, 0), (0, -1)]


def positive(y):
    a, b = S.expand(y).as_coeff_Add()
    b = S.cancel(b / r)
    assert a.is_Rational and b.is_Rational
    return (a > 0 and (b >= 0 or a * a > 6 * b * b)) or (
        b > 0 and a <= 0 and a * a < 6 * b * b
    )


def form():
    L = S.zeros(18)
    G = S.zeros(2, 18)
    scalar = S.zeros(1, 9)
    defect = S.zeros(2, 18)
    for i, j in product(range(4), repeat=2):
        u, X = grid[i]
        v, Y = grid[j]
        F = S.Matrix([[1, v, I * Y, u, u * v, I * u * Y, X, X * v, I * X * Y]])
        C = S.diag(F, F)
        a, b, c = -(3 + 2 * v) * X, (3 + 2 * u) * Y, r * (1 - u - v - u * v)
        A = S.Matrix([[c, a - I * b], [a + I * b, -c]])
        s = (-1) ** (i + j)
        t = 2 * r if s == 1 else S.Integer(5)
        P = (S.eye(2) + A / t) / 2
        H = S.eye(2) / 2 + (5 - 2 * r) * A
        assert (P * P - P).expand() == S.zeros(2)
        assert (H - s * E * S.eye(2) - (1 - 2 * s * E) * P).expand() == S.zeros(2)
        m = (1 - 2 * s * E) * W[i, j]
        p, q = m - s * D[i, j], m + s * D[i, j]
        assert positive(p) and positive(q)
        U = S.radsimp(s * p / (1 - 2 * s * E)).expand()
        V = S.radsimp(q / (2 * E)).expand()
        L += (C.H * (U * P - V * (S.eye(2) - P)) * C).expand()
        G += H * C / 16
        scalar += D[i, j] * F
        defect += (s * p * P - s * q * (S.eye(2) - P)) * C
    assert scalar == S.zeros(1, 9) and defect.expand() == S.zeros(2, 18)
    L = L.expand()
    G = G.expand()
    assert L == L.T == L.conjugate() and G == G.conjugate()
    return L, G


if __name__ == "__main__":
    L, G = form()
    J = S.diag(*([4, 2, 2, 2, 1, 1, 2, 1, 1] * 2)) / 4
    M = (100 * G.T * G - L - S.Rational(53, 5) * J).expand()
    assert positive(S.Rational(53, 5) * (1 - 2 * E) ** 2 * 57 - 2 * (294 - 12 * E))
    print("leakage margin above 1/57 confirmed")
    den = lcm(
        *[int(q.q) for a in M for q in [a.as_coeff_Add()[0], a.as_coeff_Add()[1] / r]]
    )
    K = (den * M).expand()
    print("clear denominator", den)
    for j in range(1, 19):
        t = K[:j, :j].det(method="domain-ge").expand()
        assert positive(t)
        print(j, float(S.N(t / den**j, 18)))
    print("18 positive minors; weight signs and both annihilators verified")
