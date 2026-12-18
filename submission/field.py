"""Independent direct field differences. Floating diagnostics, not certificates."""

import numpy as np
from scipy.optimize import linear_sum_assignment


def forces(x):
    v = x[:, 1:]
    w = x[:, 0]
    dv = v[None, :, :] - v[:, None, :]
    dw = w[None, :] - w[:, None]
    d = np.linalg.norm(dv, axis=2)
    h = np.divide(np.sinh(d), d, out=np.ones_like(d), where=d > 0)
    return np.column_stack(
        ((np.sin(dw) * np.cosh(d)).sum(1), (dv * (h * np.cos(dw))[:, :, None]).sum(1))
    )


def lap(a):
    return np.diag(a.sum(axis=1)) - a


def check(u, expected):
    u = np.array(u, dtype=float) / 1000
    n = len(u)

    def solve(t):
        # solve using complex square root of 1−sin², not p's quadratic
        sz = u * (1 + 1j * t)
        cz = np.sqrt(1 - sz**2)
        return (cz * (t + 1j * 0)).real.sum() + cz.imag.sum(), -1j * np.log(
            cz + 1j * sz
        )

    a, b = 1e-4, 0.99
    assert solve(a)[0] < 0 < solve(b)[0]
    for _ in range(65):
        t = (a + b) / 2
        if solve(t)[0] < 0:
            a = t
        else:
            b = t
    z = solve(t)[1]
    direction = np.array([1, 2, 2]) / 3
    x = np.column_stack((z.real, z.imag[:, None] * direction))
    velocity = forces(x)
    velocity[:, 0] += np.cos(z).real.sum() * (1 + t * t) * u
    assert np.max(abs(velocity)) < 2e-12
    eye = np.eye(x.size).reshape(-1, n, 4)
    step = 2e-5
    M = np.column_stack(
        [
            ((forces(x - step * v) - forces(x + step * v)) / (2 * step)).ravel()
            for v in eye
        ]
    )
    delta = z[:, None] - z[None, :]
    L = lap(np.cos(delta))
    r = delta.imag
    B = lap(
        np.cos(delta.real) * np.divide(np.sinh(r), r, out=np.ones_like(r), where=r != 0)
    )
    beta = np.linalg.eigvalsh(B)
    assert max(abs(beta[:2])) < 1e-10 < beta[2]
    eig = np.linalg.eigvals(L)
    theory = np.concatenate([eig, eig.conj(), beta, beta])
    actual = np.linalg.eigvals(M)
    diff = abs(theory[:, None] - actual[None, :])
    i, j = linear_sum_assignment(diff)
    assert np.max(diff[i, j]) < 1e-7
    nz = actual[abs(actual) > 1e-7]
    assert len(nz) == 4 * n - 6
    a = min(nz.real)
    print(n, "sites; nullity 6, smallest nontrivial real part %.9g" % a)
    assert (a > 0) == expected


if __name__ == "__main__":
    check([1200, -1200, 600, -600], False)
    check([-420, -820, 1240, 0], False)
    check([226, 6, 842, -134, -1032, 51, 41], True)
