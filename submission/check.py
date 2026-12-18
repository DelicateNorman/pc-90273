"""Finite exact checks for PC-90273. Not an asymptotic verifier."""

from fractions import Fraction as F
from itertools import product


def step(p, sticky):
    out = {}
    for r, a in p.items():
        for u, v in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
            s = abs(r + (u - v) // 2)
            w = F(1, 4) if r or not sticky else F(1, 3) if u == v else F(1, 6)
            out[s] = out.get(s, 0) + w * a
    return out


def walk():
    p = z = {0: F(1)}
    known = {2: F(5, 9), 4: F(571, 648), 6: F(105769, 93312)}
    for k in range(1, 81):
        p = step(p, True)
        z = step(z, False)
        a, b, c, d = (sum(x**m * h for x, h in p.items()) for m in range(1, 5))
        assert sum(p.values()) == 1 and F(k, 3) <= b <= F(k, 2)
        assert d <= k * k and a * a >= F(k, 27)
        assert p != z
        if k in known:
            assert a == known[k] and a != sum(x * h for x, h in z.items())
    print("walk mass, second and fourth moments and lower bound: 80 times")
    print("matched three exact response means; independent split rejected")


def inverse(x):
    a, b, c = x
    det = a * c - b * b
    assert det < 0
    return c / det, -b / det, a / det


def contrasts():
    n = 0
    for t in (F(1, 20), F(2, 5), F(9, 10), F(999, 1000)):
        for a, b, c in product(range(9), range(-4, 5), range(9)):
            if a * c < b * b or (8 - a) * (8 - c) < b * b:
                continue
            h = F(a, 8)
            k, z = F(b, 8), F(c, 8)
            x, _, y = inverse((h + 1 / t, k, z - 1 / t))
            u, _, v = inverse((h - 1 / t, k, z + 1 / t))
            bound = (1 / t - 1) / (1 + 1 / t) ** 2
            assert min(x, -y, -u, v) >= bound
            for s, r in [(1, 0), (0, 1), (1, 1), (5, 2)]:
                assert (x - u) * s * s + (v - y) * r * r >= 2 * bound * (s * s + r * r)
                n += 1
    print("exact inverse contrasts including rank one:", n)


def one_pair():
    # V = (I I)/sqrt(2), K = I + (J_1+J_2)/2. Differentiated
    # determinant and Fourier factorization at t=3/5, h=1/9.
    t, h = F(3, 5), F(1, 9)
    scale = F(81, 100)
    assert scale * (1 + h * h) == 1 - t * t / 2 and 2 * h * scale == t * t / 2
    # Var(log det K) = 2*Li_2(h^2) for a uniform phase difference.
    n = 24
    low = 2 * sum(h ** (2 * j) / j**2 for j in range(1, n + 1))
    high = low + 2 * h ** (2 * n + 2) / ((n + 1) ** 2 * (1 - h * h))
    assert F(2476, 100000) < low < high < F(2478, 100000)
    print("phase pair Var(log det K), rounded", float(low))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    walk()
    contrasts()
    one_pair()
