"""Pinned-string shooting at rounded masses and independent asymptotic checks."""

import mpmath as mp
import numpy as np
from verify import X, Y


def shoot(freq):
    # Propagate two solutions satisfying the left pin. The coefficients
    # are re-centered at each successive mass, then at the right pin.
    B = mp.mpf(1) / 32768
    lam = freq**2
    z = mp.pi * mp.sqrt(2 * lam / (1 + mp.sqrt(1 + 4 * B * lam)))
    p = mp.sqrt(z * z + mp.pi**2 / B)
    state = [[0, 1, 0, 0], [0, 0, 0, 1]]
    last = 0
    for x, m in zip(X + [10000], Y + [0]):
        length = mp.mpf(x - last) / 10000
        last = x
        cz, sz = mp.cos(z * length), mp.sin(z * length)
        cp, sp = mp.cosh(p * length), mp.sinh(p * length)
        for row in state:
            a, b, c, d = row
            A = a * cz + b * sz
            C = c * cp + d * sp
            jump = (
                mp.pi**4 * lam * (m * mp.mpf("1e-12")) * (A + C) / (B * (p * p + z * z))
            )
            row[:] = [A, b * cz - a * sz - jump / z, C, c * sp + d * cp + jump / p]
    return state[0][0] * state[1][2] - state[1][0] * state[0][2]


def brackets():
    with mp.workdps(360):
        root = mp.sqrt(mp.mpf(100000) / 100277)
        for n in range(1, 17):
            left, right = (shoot(n * root * (1 + k * mp.mpf("1e-8"))) for k in [-1, 1])
            assert left * right < 0
        print("16 shooting sign changes within relative 1e-8 at rounded masses")


def spike(N):
    n = mp.mpf(N)
    s = n ** (-mp.mpf(5) / 4)
    B = s**3
    m = mp.findroot(
        lambda x: 1 - 1 / (180 * x * x) - mp.pi / (60 * mp.sqrt(2 * x)), (0.07, 0.08)
    )
    a = 1 / (mp.pi * mp.sqrt(2 * m))
    x = a * s
    C = mp.sqrt(1 + 4 * B * n * n)
    z = mp.pi * n * mp.sqrt(2 / (1 + C))
    p = mp.pi * mp.sqrt((1 + C) / (2 * B))
    r = mp.sin(z * x) * mp.sin(z * (1 - x)) / (z * mp.sin(z))
    t = mp.sinh(p * x) * mp.sinh(p * (1 - x)) / (p * mp.sinh(p))
    e2 = 2 * mp.sin(mp.pi * n * x) ** 2
    K = n**2 * mp.pi**2 * (r - t) / C - e2 / (B * n * n)
    shift = m * s * e2 / (1 - m * s * K)
    bare = m * s * e2
    return [float((B * n * n - u) * n / s) for u in [bare, shift]]


def primal(N):
    d = N + 1
    v = np.arange(d) - N / 2
    W = (d * d - 1) * (d * d - 4) / 180
    V = (d * d - 1) / 12
    M = 2 * (V + np.sqrt((d - 1) * W))
    D = d * np.sqrt(W / (d - 1))
    # B=1 in the linear problem. Recover atoms from the null polynomial.
    null = 1 + d * (v**2 - V) / D
    z = np.roots(null)
    assert np.max(abs(abs(z) - 1)) < 1e-10
    moments = M - D - np.arange(d) ** 2
    moments[0] = M
    powers = z[None, :] ** np.arange(d)[:, None]
    masses = np.linalg.lstsq(powers, moments, rcond=None)[0].real
    res = np.max(abs(powers @ masses - moments)) / M
    assert min(masses) > 0 and res < 1e-10
    print("linear", N, "smallest share", min(masses) / M, "relative residual", res)


if __name__ == "__main__":
    brackets()
    for n in [2, 5, 16, 35, 64]:
        primal(n)
    with mp.workdps(90):
        for n in [16, 256, 4096, 65536, 2**24, 2**32, 2**40]:
            raw, corrected = spike(n)
            print("last-mode deficit", n, raw, corrected)
        assert abs(raw - 2.08454) < 0.001 and abs(corrected - 1.45640) < 0.001
