"""Independent numerical diagnostics, deterministic seed. Not proof."""

import numpy as np

rng = np.random.default_rng(90273)


def sample(d):
    n = 8 * d + 4
    x = np.eye(n, dtype=complex)
    for j in range(2 * d):
        for i in range(j % 2, n - 1, 2):
            a = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            q, r = np.linalg.qr(a)
            x[i : i + 2] = (q * np.sign(np.diag(r).real)) @ x[i : i + 2]
        if j % 2:
            x[[0, -1]] *= np.exp(2j * np.pi * rng.random((2, 1)))
    return x


def realify(z):
    x = np.zeros((2 * z.shape[0], 2 * z.shape[1]))
    x[::2, ::2] = x[1::2, 1::2] = z.real
    x[1::2, ::2] = z.imag
    x[::2, 1::2] = -z.imag
    return x


def off(a):
    b = a.copy()
    for i in range(0, len(a), 2):
        b[i : i + 2, i : i + 2] = 0
    return b


def sq(a):
    return np.linalg.norm(a, "fro") ** 2


def test(d, t):
    u = sample(d)
    n = len(u)
    k = n // 2
    v = realify(u[:k])
    p = v.T @ v
    angle = rng.uniform(0, 2 * np.pi, n)
    z = np.exp(1j * angle)
    j = t * realify(np.diag(z)) * np.tile([1, -1], n)
    mat = np.eye(n) + v @ j @ v.T
    r = v.T @ np.linalg.solve(mat, v)
    x = (u * z) @ u.T
    b = x[:k, k:]
    entropy2 = np.log1p(
        (t * t / (1 - t * t)) * np.linalg.svd(b, compute_uv=False) ** 2
    ).sum()
    reported = -k * np.log1p(-t * t) + np.linalg.slogdet(mat)[1]
    assert abs(entropy2 - reported) < 1e-10
    assert entropy2 > 1e-8
    bad = (u * z) @ (u * z).conj().T
    assert sq(bad[:k, k:]) < 1e-20
    m = 0
    for i in range(n):
        s = slice(2 * i, 2 * i + 2)
        h = j.copy()
        h[s, s] = 0
        a = v.T @ np.linalg.solve(np.eye(n) + v @ h @ v.T, v)
        assert np.linalg.eigvalsh(a[s, s])[-1] <= 1 + 1e-12
        keep = np.ones(2 * n, dtype=bool)
        keep[s] = False
        rinv = np.eye(2 * n - 2) + (h @ p)[keep][:, keep]
        got = (np.eye(2) + a[s, s] @ j[s, s]) @ r[s][:, keep] @ rinv
        m = max(m, np.max(abs(got - p[s][:, keep])))
    assert m < 1e-10
    # Trace(W^3) <= norm(W)*trace(W^2), W has nonnegative entries.
    w = (off(r) ** 2).reshape(n, 2, n, 2).sum(axis=(1, 3))
    assert np.trace(w @ w @ w) <= np.max(w.sum(axis=1)) * np.sum(w * w) + 1e-11
    assert (1 + t) ** (-4) * sq(off(p)) <= sq(off(r)) + 1e-12
    assert (1 - t) ** 4 * sq(off(r)) <= sq(off(p)) + 1e-12
    return abs(reported - entropy2), m


def derivative(d, t):
    u = sample(d)
    n = len(u)
    k = n // 2
    v = realify(u[:k])
    angle = rng.uniform(0, 2 * np.pi, n)
    velocity = rng.integers(-2, 3, n)

    def mat(y):
        return t * realify(np.diag(y)) * np.tile([1, -1], n)

    z = np.exp(1j * angle)
    r = v.T @ np.linalg.solve(np.eye(n) + v @ mat(z) @ v.T, v)
    x, y, w = [r @ mat(z * (1j * velocity) ** j) for j in (1, 2, 3)]
    exact = np.array(
        [np.trace(x), np.trace(y - x @ x), np.trace(w - 3 * y @ x + 2 * x @ x @ x)]
    )
    grid = 256
    vals = []
    for a in np.arange(grid) * (2 * np.pi / grid):
        b = ((u * (z * np.exp(1j * a * velocity))) @ u.T)[:k, k:]
        vals.append(
            np.log1p(
                (t * t / (1 - t * t)) * np.linalg.svd(b, compute_uv=False) ** 2
            ).sum()
        )
    coeff = np.fft.fft(vals) / grid
    freq = np.fft.fftfreq(grid) * grid
    got = np.array([np.real(np.sum((1j * freq) ** j * coeff)) for j in (1, 2, 3)])
    assert np.max(abs(got - exact)) < 1e-7
    return abs(got - exact)


if __name__ == "__main__":
    assert __debug__
    print("36 direct optics cases, adjoint controls, cavity and triangle checks")
    print(
        "max errors in entropy identity and row reconstruction",
        np.max(
            [
                test(d, t)
                for d in [1, 2, 4]
                for t in [0.02, 0.35, 0.8, 0.98]
                for _ in range(3)
            ],
            axis=0,
        ),
    )
    print(
        "12 spectral differentiation cases, maximum errors by derivative order",
        np.max(
            [
                derivative(d, t)
                for d in [1, 2, 3]
                for t in [0.35, 0.76]
                for _ in range(2)
            ],
            axis=0,
        ),
    )
