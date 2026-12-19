"""Unrephased complex coordinates; directed ball arithmetic via FLINT."""

from flint import arb, acb, acb_mat, ctx
from itertools import product
from math import prod


def test(bits):
    ctx.prec = bits
    I = acb(0, 1)
    r = arb(6).sqrt()
    t = 5 + 2 * r
    E = (5 - 2 * r) / (2 * t)
    f = [5, 6, 25, 6, 6, 10, 30, 10, 25, 30, 55, 30, 6, 10, 30, 10]
    m = [-49, -6, 246, -6, -6, 61, -301, 61, 246, -301, 541, -301, -6, 61, -301, 61]
    K = acb_mat(18, 18)
    G = acb_mat(2, 18)
    one = acb_mat([[1, 0], [0, 1]])
    A = acb_mat(18, 18)
    for j in range(16):
        x = arb.pi() * (j // 4) / 2
        y = arb.pi() * (j % 4) / 2
        c = x.cos()
        s = x.sin()
        v = y.cos()
        w = y.sin()
        z = -(3 + 2 * v) * s - I * (3 + 2 * c) * w
        d = r * (1 - c - v - c * v)
        H = one / 2 + acb_mat([[d, z], [z.conjugate(), -d]]) / t
        F = [a * b for a in [arb(1), c, s] for b in [arb(1), v, w]]
        U = acb_mat([F + [0] * 9, [0] * 9 + F])
        idx = (-1) ** (j // 4 + j % 4)
        top = 1 - idx * E
        low = idx * E
        P = (H - one * low) / (top - low)
        G += H * U / 16
        a = f[j] * (top - low) - idx * arb(m[j]) / 10
        b = f[j] * (top - low) + idx * arb(m[j]) / 10
        K += (
            U.transpose()
            * (P * (idx * a / (top - idx * E)) - (one - P) * (b / (2 * E)))
            * U
        )
        A += U.transpose() * U
    M = G.conjugate().transpose() * G * 100 - K

    def pivots(C):
        C = C.tolist()
        for i in range(18):
            v = C[i][i]
            assert v.imag.contains(0)
            yield v.real
            if not v.real > 0:
                return
            for j, k in product(range(i + 1, 18), repeat=2):
                C[j][k] -= C[j][i] * C[i][k] / v.real

    gauge = G.conjugate().transpose() * G

    def shift(margin, scale):
        return acb_mat(
            [
                [
                    M[i, j] + (scale - 100) * gauge[i, j] - margin * A[i, j] / 16
                    for j in range(18)
                ]
                for i in range(18)
            ]
        )

    d = list(pivots(shift(arb(53) / 5, 100)))
    assert len(d) == 18 and min(d) > 0
    for mu, p in [(11, 100), (arb(53) / 5, 0)]:
        neg = list(pivots(shift(mu, p)))
        assert neg[-1] < 0
    print(
        bits,
        "positive pivots",
        len(d),
        "min",
        min(d).str(10),
        "wrong 11 and missing gauge rejected",
    )
    return prod(d)


a, b = test(160), test(256)
assert a.overlaps(b)
print("determinant", b.str(18))
