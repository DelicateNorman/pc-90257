"""Seven distinct states. Arb checks; floats only suggest a Lyapunov matrix."""

import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from flint import arb, arb_mat, acb, ctx

ctx.prec = 240
vals = [226, 6, 842, -134, -1032, 51, 41]


def evaluate(t, nums):
    us = [arb(i) / 1000 for i in nums]
    p = []
    for u in us:
        b = 1 - (1 - t * t) * u * u
        p.append(((b + (b * b + 4 * t * t * u**4).sqrt()) / 2).sqrt())
    return sum(u * u / x - x for u, x in zip(us, p)), p, us


def root(nums):
    a = arb(1) / 64
    b = arb(1) / 4
    assert evaluate(a, nums)[0] > 0 and evaluate(b, nums)[0] < 0
    for _ in range(128):
        c = (a + b) / 2
        f = evaluate(c, nums)[0]
        if f > 0:
            a = c
        else:
            assert f < 0
            b = c
    t = a.union(b)
    assert 0 < t < 1 and t.rad() < arb("1e-36")
    return t


def quotient(t, nums):
    _, p, u = evaluate(t, nums)
    assert all(x > 0 for x in p)
    r = [y / x for x, y in zip(p, u)]
    assert all(abs(t * y) < 1 for y in r)
    # Construct directly from (7).
    L = []
    for i, a in enumerate(r):
        row = []
        for j, b in enumerate(r):
            row.append(
                acb(0)
                if i == j
                else -p[i]
                * p[j]
                * acb((1 + a * b) * (1 - t * t * a * b), -t * (a - b) * (a - b))
            )
        row[i] -= sum(row)
        L.append(row)
    q = [[a - b for a, b in zip(row[:-1], L[-1][:-1])] for row in L[:-1]]
    R = [[z.real for z in row] for row in q]
    imag = [[z.imag for z in row] for row in q]
    return arb_mat(
        [a + [-x for x in b] for a, b in zip(R, imag)]
        + [b + a for a, b in zip(R, imag)]
    )


def positive(A):
    return all(
        arb_mat([[A[i, j] for j in range(k)] for i in range(k)]).det() > 0
        for k in range(1, A.nrows() + 1)
    )


def check(nums, t, Y, rate):
    assert len(nums) == 7 and sum(nums) == 0 and len(set(nums)) == 7
    assert (
        0 < t < 1
        and evaluate(t.lower(), nums)[0] > 0
        and evaluate(t.upper(), nums)[0] < 0
    )
    K = quotient(t, nums)
    X = arb_mat(Y)
    assert X == X.transpose() and positive(X)
    assert positive(K.transpose() * X + X * K - X * (2 * rate))


def demo():
    t = root(vals)
    K = quotient(t, vals)
    size = K.nrows()
    approx = np.array([[float(K[i, j]) for j in range(size)] for i in range(size)])
    x0 = solve_continuous_lyapunov(approx.T, np.eye(size))
    y = [
        [int(round((x0[i, j] + x0[j, i]) * 2**26)) for i in range(size)]
        for j in range(size)
    ]
    rate = arb(1) / 10000
    check(vals, t, y, rate)
    neg = [row[:] for row in y]
    neg[0][0] = -1
    rejected = 0
    for args in [
        (vals, t, neg, rate),
        (vals, t, y, arb(1)),
        (vals, t + arb(1) / 10, y, rate),
        (vals[:-1] + [42], t, y, rate),
        (vals, t, [[int(i == j) for i in range(size)] for j in range(size)], rate),
    ]:
        try:
            check(*args)
        except AssertionError:
            rejected += 1
    assert rejected == 5
    print("Root", t)
    print("Positive leading minors for X and shifted Lyapunov form:", 2 * size)
    print(
        "Certified in-plane decay > 0.0001; distinct frequencies; mutations rejected",
        rejected,
    )


if __name__ == "__main__":
    demo()
