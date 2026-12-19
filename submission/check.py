"""One-sided check of improvement by a finite-orbital Hamiltonian (python-flint)."""

from math import comb
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from flint import fmpz_mat as Mat
from pathlib import Path
import json, sys


class Reject(ValueError):
    pass


def need(ok, reason):
    if not ok:
        raise Reject(reason)


def eye(n):
    return Mat([[int(i == j) for i in range(n)] for j in range(n)])


def parse(c):
    need(
        type(c) == dict
        and set(c) == {"n", "den", "terms", "eta", "depth", "iterations"},
        "format",
    )
    n, d, t, dep, steps = [c[k] for k in ["n", "den", "terms", "depth", "iterations"]]
    need(
        all(type(x) == int for x in [n, d, dep, steps])
        and n >= 2
        and d > 0
        and dep >= 0
        and steps >= 0,
        "parameters",
    )

    def row(x, m):
        return type(x) == list and len(x) == m and all(type(a) == int for a in x)

    need(row(c["eta"], 2) and min(c["eta"]) > 0, "tolerance")
    e = Q(*c["eta"])
    need(e < Q(1, 20), "tolerance")
    need(type(t) == list and len(t) > 0, "terms")
    # term: mode index 0..8, row, column, real and imaginary numerators
    H = [Mat(2 * n, 2 * n) for _ in range(9)]
    for v in t:
        need(row(v, 5), "term")
        k, i, j, a, b = v
        need(0 <= k < 9 and 0 <= i <= j < n and (i < j or not b), "entry")
        for i0, j0, b0 in ([(i, j, b), (j, i, -b)] if i != j else [(i, j, 0)]):
            X = H[k]
            X[i0, j0] += a
            X[n + i0, n + j0] += a
            X[i0, n + j0] -= b0
            X[n + i0, j0] += b0
    return n, d, H, e, dep, steps


def pd(A):
    # For real symmetric matrices, Sylvester.
    n = A.nrows()
    return all(
        Mat([[A[i, j] for j in range(k)] for i in range(k)]).det() > 0
        for k in range(1, n + 1)
    )


def split(v):
    a = []
    b = []
    while v:
        s = 2 ** (len(v) - 1)
        a.append(v[0] * s)
        b.append(v[-1] * s)
        v = [x + y for x, y in zip(v, v[1:])]
    return a, b[::-1]


def region(T, dep):
    for i, j in product([0, 4], repeat=2):
        need(pd(T[i][j]), "spectral corner")
    if all(
        pd(T[i][j])
        for i, j in product(range(5), repeat=2)
        if i not in (0, 4) or j not in (0, 4)
    ):
        return 1
    need(dep > 0, "unresolved")
    total = 0
    for H in zip(*(split(row) for row in T)):
        for U in zip(*(split(list(col)) for col in zip(*H))):
            total += region(list(zip(*U)), dep - 1)
    return total


def chart(k):
    c = [1, 1, 0]
    s = [0, 1, 2]
    for _ in range(k):
        c, s = [-x for x in s], c
    return list(zip([1, 1, 2], c, s))


def energy(n, d, H, e, dep):
    total = 0
    I = eye(2 * n)
    a, b = e.numerator, e.denominator
    for p, q in product(range(4), repeat=2):
        F = {}
        L = {}
        for i, u in enumerate(chart(p)):
            for j, v in enumerate(chart(q)):
                F[i, j] = sum(
                    (
                        H[3 * l + k] * (u[l] * v[k])
                        for l, k in product(range(3), repeat=2)
                    ),
                    Mat(2 * n, 2 * n),
                )
                L[i, j] = d * u[0] * v[0]
        A = [[Mat(2 * n, 2 * n) for _ in range(5)] for _ in range(5)]
        B = [[0] * 5 for _ in range(5)]
        for i, j, k, l in product(range(3), repeat=4):
            c = (
                comb(2, i)
                * comb(2, j)
                * comb(2, k)
                * comb(2, l)
                * (12 // comb(4, i + k))
                * (12 // comb(4, j + l))
            )
            A[i + k][j + l] += F[i, j] * (F[k, l] - I * L[k, l]) * (c * b * b)
            B[i + k][j + l] += c * L[i, j] * L[k, l]
        for s in [1, -1]:
            T = [
                [I * ((a * b - s * a * a) * B[i][j]) + A[i][j] * s for j in range(5)]
                for i in range(5)
            ]
            total += region(T, dep)
    return total


def convol(F, G, n):
    Z = defaultdict(lambda: Mat(2 * n, 2 * n))
    for (i, j), a in F.items():
        for (k, l), b in G.items():
            Z[i + k, j + l] += a * b
    return {k: v for k, v in Z.items() if not v.is_zero()}


def invariants(n, d, H, e, steps):
    I = eye(2 * n)
    J = Mat(2 * n, 2 * n)
    for i in range(n):
        J[i + n, i] = 1
        J[i, n + i] = -1
    omega = [[(0, I * 2)], [(-1, I), (1, I)], [(-1, J), (1, -J)]]
    F = defaultdict(lambda: Mat(2 * n, 2 * n))
    for i, j in product(range(3), repeat=2):
        for (a, u), (b, v) in product(omega[i], omega[j]):
            F[a, b] += H[3 * i + j] * u * v
    F = {k: v for k, v in F.items() if not v.is_zero()}
    den = 4 * d
    for j in range(steps):
        G = {k: -2 * v for k, v in F.items()}
        G[0, 0] = G.get((0, 0), Mat(2 * n, 2 * n)) + I * (3 * den)
        F = convol(convol(F, F, n), G, n)
        den = den**3
        e = 4 * e * e
    f0 = F.get((0, 0), Mat(2 * n, 2 * n))
    rank = Q(sum(int(f0[i, i]) for i in range(n)), den)
    val = 0
    for (i, j), a in F.items():
        for (k, l), b in F.items():
            c = F.get((-i - k, -j - l))
            if c is not None and i * l != j * k:
                t = c * a * b
                val += (j * k - i * l) * sum(int(t[r + n, r]) for r in range(n))
    return rank, Q(val, den**3), e


def verify(obj, diagnostic=False):
    n, d, H, e, dep, k = parse(obj)
    if not diagnostic:
        need((49 - 2 * e) ** 2 > 2400, "must improve benchmark")
    count = energy(n, d, H, e, dep)
    rank, fac, a = invariants(n, d, H, e, k)
    need(abs(rank - 1) + n * a < Q(1, 2), "rank not certified")
    lo = Q(333, 106)
    hi = Q(355, 113)
    D = 3**k * (1 + a)
    error = 4 * hi * n * a * (D * D + 2 * D + 4)
    need(
        max(abs(2 * pi * fac - 1) for pi in [lo, hi]) + error < Q(1, 2),
        "Chern +1 not certified",
    )
    return dict(
        status="relaxed example" if diagnostic else "strict improvement certified",
        rank=1,
        chern=1,
        eta=str(e),
        boxes=count,
        chern_error_bound=str(error),
    )


if __name__ == "__main__":
    try:
        need(len(sys.argv) == 2, "input JSON required")
        print(json.dumps(verify(json.loads(Path(sys.argv[1]).read_text()))))
    except (ValueError, OSError) as ex:
        print(json.dumps(dict(status="not certified", reason=str(ex))))
        sys.exit(1)
