"""Rational kernel and symbolic spectral cross-checks."""

import sympy as S
from itertools import combinations


def symmetric():
    t, x = S.symbols("t x", positive=True)
    m = (1 - t * t) / 2
    y = m / x
    q = (x * x + y * y) / m
    r = q - 2
    # Build the odd block from the rank-one update; square the cross term
    # only in taking the determinant.
    p = (x + y) / m

    def d(u):
        return u - S.I * t / u

    def w(u):
        return (1 - u * u) * (1 + t * t / u**2)

    g = 2 / (p * (1 - S.I * t) ** 2)
    z1 = d(x) - g * w(x)
    z2 = d(y) - g * w(y)
    a, b = [S.factor(f) for f in (z1 + z2).as_real_imag()]
    c, e = [S.factor(f) for f in (z1 * z2 - g * g * w(x) * w(y)).as_real_imag()]
    assert S.cancel(c + 2 * t * t / m) == S.cancel(e + 2 * t * (q - 1)) == 0
    f = (
        -4
        * m
        * t
        * t
        * r
        * (
            1
            + (2 * r * (t**8 + 30 * t**4 + 1) + r * r * ((1 - t * t) ** 4 + 16 * t**4))
            / (1 + t * t) ** 4
        )
    )
    assert S.cancel((x + y) ** 2 * (a * a * c + a * b * e - e * e) - f) == 0
    assert (a * b * e).subs({x: S.Rational(4, 5), t: S.Rational(1, 3)}) != 0
    print("Symbolic odd-sector determinant and obstruction: exact")


def matrix(r, p, x):
    v = [(a * (1 - u * u), 2 * a * u) for u, a in zip(r, p)]
    n = len(x)
    assert sum(u for u, w in v) == sum(w for u, w in v) == 0
    M = S.zeros(n)
    for i, j in combinations(range(n), 2):
        z = (v[i][0] * v[j][1] - v[j][0] * v[i][1]) / (x[j] - x[i])
        M[i, i] += z
        M[j, j] += z
        M[i, j] = M[j, i] = -z
    return M, S.Matrix(v)


def kernels():
    count = bad = 0
    for n in range(3, 11):
        r = [-S.Integer(2), S.Integer(0), S.Integer(2)] + [
            S.Rational(k, n) for k in range(1, n - 2)
        ]
        C = S.Matrix([[v**j for v in r] for j in range(3)])
        for sign in [1, -1] if n > 3 else [1]:
            tail = S.Matrix(
                n - 3, 1, [S.Rational(1 if i else sign, 100) for i in range(n - 3)]
            )
            p = list(C[:, :3].inv() * (S.Matrix([1, 0, 1]) - C[:, 3:] * tail)) + list(
                tail
            )
            rr, pp = zip(*sorted(zip(r, p)))
            assert min(p[:3]) > 0
            for e in (1, 2, 4):
                x = [S.Integer(j + 1) ** e for j in range(n)]
                M, V = matrix(rr, pp, x)
                assert M * S.ones(n, 1) == M * S.Matrix(x) == S.zeros(n, 1)
                # Test kernel at a whole interpolation grid disjoint from the sites
                rows = []
                for k in range(n):
                    rows.append([S.prod(-k - z for z in x if z != y) for y in x])
                Y = S.Matrix(rows)
                B = Y * M * Y.T
                v = Y * V
                for i, j in combinations(range(n), 2):
                    assert B[i, j] * (j - i) == v[i, 0] * v[j, 1] - v[i, 1] * v[j, 0]
                minors = [M[:k, :k].det() for k in range(1, n - 1)]
                assert all(z > 0 for z in minors) == (sign == 1)
                if sign < 0:
                    assert min(minors) < 0
                    bad += 1
                count += 1
    print("Exact kernel tests", count, "signed rejections", bad)


def balance():
    counts = [0, 0, 0, 0]
    for d, c, b, a in combinations(range(31), 4):
        # Independent enumeration of all signs with a positive first.
        ok = any(
            a + i * b + j * c + k * d == 0
            for i in (-1, 1)
            for j in (-1, 1)
            for k in (-1, 1)
        )
        D = a * a + b * b - c * c - d * d
        test = (D * D - 4 * a * a * b * b - 4 * c * c * d * d) ** 2 == 64 * (
            a * b * c * d
        ) ** 2
        assert ok == test
        counts[0 if not ok else 1 if not d else 2 if a - b > c else 3] += 1
    assert min(counts) > 0
    print("Balance: no signs, zero face, plus and minus =", counts)


if __name__ == "__main__":
    balance()
    symmetric()
    kernels()
