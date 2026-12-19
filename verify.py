"""Certify the limiting comparison and 16 exactly harmonic partials."""

from flint import arb, arb_mat, ctx

ctx.prec = 192
pi = arb.pi()
B = arb(1) / 32768
delta = arb(277) / 100000
X = [
    189,
    263,
    1033,
    1108,
    1656,
    1730,
    2260,
    2335,
    2859,
    2934,
    3455,
    3530,
    4050,
    4124,
    4644,
    4718,
]
Y = [
    2897599851,
    1530655304,
    264152069,
    94349305,
    240119455,
    99890170,
    223783894,
    111181750,
    212875768,
    119907405,
    201097893,
    130865304,
    186320960,
    145898318,
    152841334,
    186458887,
]
N = 16
x = [arb(j) / 10000 for j in X]
identity = arb_mat([[int(i == j) for i in range(N)] for j in range(N)])


def block(n):
    lam = n * n / (1 + delta)
    C = (1 + 4 * B * lam).sqrt()
    z = pi * (2 * lam / (1 + C)).sqrt()
    p = pi * ((1 + C) / (2 * B)).sqrt()
    D = delta + (1 + delta) * B * n * n
    e = arb_mat([[(pi * n * t).sin() * arb(2).sqrt()] for t in x])

    def entry(i, j):
        a, b = x[min(i, j)], x[max(i, j)]
        r = (z * a).sin() * (z * (1 - b)).sin() / (z * z.sin())
        t = (p * a).sinh() * (p * (1 - b)).sinh() / (p * p.sinh())
        return lam * pi * pi * (r - t) / C - e[i, 0] * e[j, 0] / D

    K = arb_mat([[entry(i, j) for j in range(N)] for i in range(N)])
    return D, e, K


def calc(m, ops):
    W = arb_mat([[v if i == j else 0 for j in range(N)] for i, v in enumerate(m)])
    f = []
    jac = []
    for D, e, K in ops:
        g = (identity - K * W).solve(e)
        f.append([(e.transpose() * W * g)[0, 0] - D])
        jac.append([g[i, 0] ** 2 for i in range(N)])
    return arb_mat(f), arb_mat(jac)


def mode_bound(M):
    peak = arb(0)
    for n in range(1, N + 1):
        total = arb(0)
        for j in range(1, 513):
            if j == n:
                continue
            d = (1 + delta) * j * j * (1 + B * j * j) - n * n
            assert (j - n) * d > 0
            total += n * n / abs(d)
        total += 2 * arb(n * n) / 512
        peak = peak.max(2 * M * total)
    assert peak < 1
    return peak


def prove(y, ops):
    m = [arb(y0) / 10**12 for y0 in y]
    rad = arb(1) / 10**10
    w = [arb(v, rad) for v in m]
    if len(w) != N or not all(v > 0 for v in w):
        raise ValueError("mass")
    peak = mode_bound(sum(w))
    f, jac = calc(m, ops)
    R = jac.inv().mid()
    assert not R.det().contains(0)
    _, full = calc(w, ops)
    E = identity - R * full
    v = R * f
    ratio = arb(0)
    for i in range(N):
        ratio = ratio.max(abs(v[i, 0]) / rad + sum(abs(E[i, j]) for j in range(N)))
    if not ratio < 1:
        raise ValueError("inclusion")
    assert ratio < arb('0.005') and peak < arb('0.85')
    print(
        "box ratio upper", float(ratio.upper()), "complement below", float(peak.upper())
    )
    print("total mass", sum(w), "fundamental", (1 + delta).rsqrt())
    assert sum(w) < arb(68) / 10000


def constants():
    def slope(m):
        return 1 - 1 / (180 * m * m) - pi / (60 * (2 * m).sqrt())

    a = arb("0.07995364646027")
    b = arb("0.07995364646028")
    assert slope(a) < 0 and slope(b) > 0
    m = a.union(b)
    h = 1 / (6 * m) - pi * (m / 2).sqrt()
    C = m + h / 30
    assert h > 0 and C > arb("0.128500469199") and C < arb("0.128500469200")
    assert C < 1 / arb(45).sqrt()
    print("m", m, "C", C)


if __name__ == "__main__":
    constants()
    ops = [block(n) for n in range(1, N + 1)]
    prove(Y, ops)
    for masses, reason in [
        ([0] + Y[1:], "mass"),
        ([Y[0] + 10000] + Y[1:], "inclusion"),
        (Y[::-1], "inclusion"),
    ]:
        try:
            prove(masses, ops)
        except ValueError as e:
            assert str(e) == reason
            print("rejected", reason)
            continue
        raise AssertionError("invalid certificate accepted")
