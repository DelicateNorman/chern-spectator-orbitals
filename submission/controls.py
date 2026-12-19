"""Positive and adverse cases for the finite-orbital verifier."""

from check import verify, Reject, parse, invariants, Q, Path, json

c = json.loads(Path(__file__).with_name("sample.json").read_text())


def reject(d, label, relaxed=False):
    try:
        verify(d, relaxed)
    except Reject as e:
        assert str(e) == label
        print("rejected", e)
    else:
        raise AssertionError(label)


reject(c, "must improve benchmark")
assert verify(c, True)["chern"] == 1
print("relaxed example passed")
base = dict(c, n=3, den=1, eta=[1, 200], terms=[[0, 0, 0, 1, 0]], depth=4)
reject(base, "Chern +1 not certified")
reject(dict(base, terms=base["terms"] + [[0, 1, 1, 1, 0]]), "rank not certified")
reject(dict(base, terms=[[0, 0, 0, 1, 1]]), "entry")
reject(dict(base, terms=[[0, 2, 1, 1, 0]]), "entry")
reject(dict(base, den=True), "parameters")
reject(dict(base, rank=1), "format")
reject(dict(base, eta=[1, 0]), "tolerance")
reject(dict(c, eta=[1, 200]), "spectral corner")
reject(dict(c, iterations=0), "Chern +1 not certified", True)
minus = dict(c, terms=[[k, i, j, a, -b] for k, i, j, a, b in c["terms"]])
n, d, H, e, _, k = parse(minus)
rank, fac, a = invariants(n, d, H, e, k)
assert abs(rank - 1) < Q(1, 1000) and abs(fac * 2 * Q(355, 113) + 1) < Q(1, 1000)
reject(minus, "Chern +1 not certified", True)

from check import energy


def wiggle(u, depth):
    return dict(
        base,
        den=10000,
        depth=depth,
        terms=[[0, 0, 0, 10000, 0], [3, 0, 0, u, 0], [6, 0, 0, u, 0]],
    )


reject(wiggle(35, 0), "unresolved")
assert energy(*parse(wiggle(35, 4))[:-1]) == 104
reject(wiggle(40, 1), "spectral corner")
print("35/10000 amplitude certified after splitting, 40/10000 overshoot detected")
# Independently recompute the polynomial functional by product integration,
# with the derivatives propagated by the matrix product rule.
import numpy as np

n, d, H, e, _, k = parse(c)
rplus, fplus, _ = invariants(n, d, H, e, k)
assert rplus == rank and fplus == -fac
A = np.array(
    [
        [
            [complex(int(a[i, j]), int(a[i + n, j])) / d for j in range(n)]
            for i in range(n)
        ]
        for a in H
    ]
)


def data(q):
    return np.array([1, np.cos(q), np.sin(q)]), np.array([0, -np.sin(q), np.cos(q)])


def triple(x, y):
    X, U = data(x)
    Y, V = data(y)
    a, b, c = [
        np.einsum("i,ijk->jk", np.kron(s, t), A) for s, t in [(X, Y), (U, Y), (X, V)]
    ]
    for j in range(k):

        def diff(z):
            e = z @ a + a @ z
            return 3 * e - 2 * (e @ a + a @ a @ z)

        a, b, c = 3 * a @ a - 2 * a @ a @ a, diff(b), diff(c)
    return np.trace(a).real, np.trace(a @ (b @ c - c @ b)).imag


for m in [28, 43]:
    g = 2 * np.pi * (np.arange(m) + 0.13) / m
    R, T = np.mean([triple(x, y) for x in g for y in g], axis=0)
    assert abs(R - float(rplus)) < 1e-12 and abs(T - float(fplus)) < 1e-12
    print("independent quadrature", m, R, 2 * np.pi * T)
