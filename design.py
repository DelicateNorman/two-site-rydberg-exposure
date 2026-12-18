"""Produce an example point, not a proof. Seed from Locher et al., Table I."""

import json
import numpy as np
from scipy.linalg import qr
from scipy.optimize import root

N = 256
duration = "7.72506187"
h = float(duration) / N
t = (np.arange(N) + 0.5) / N - 0.5
seed = (
    0.92491109 * float(duration) * t
    - 2.91001616 * np.sin((2 * np.pi * (1 + 0.5 * np.tanh(-0.89119131))) * t)
    - 0.08132401 * np.sin((4 * np.pi * (1 + 0.5 * np.tanh(0.63210387))) * t)
)


def evaluate(phi):
    Z = 0.0
    g = []
    residual = []
    for sites in [[0], [1], [0, 1]]:
        k = len(sites)
        u = np.exp(1j * phi[:, sites]) / np.sqrt(k)
        r = np.sqrt(k) / 2
        s, c = np.sin(r * h), np.cos(r * h)
        p, q = 1, np.zeros(k, dtype=complex)
        for v in u:
            b = v.conj() @ q
            d = -1j * p
            Z += (
                (h / 2 + s * c / (2 * r)) * abs(b) ** 2
                + (h / 2 - s * c / (2 * r)) * abs(d) ** 2
                + s * s / r * (d * b.conjugate()).real
                + h * (np.vdot(q, q).real - abs(b) ** 2)
            ) / 4
            p, q = c * p - 1j * s * b, q + ((c - 1) * b + s * d) * v
        g.append(p)
        for e in q:
            residual.extend([e.real, e.imag])
    z = g[2] * (g[0] * g[1]).conjugate()
    return np.array(residual + [z.imag]), z.real, Z


def basis(m):
    return np.stack([np.cos(np.pi * (t + 0.5) * k) for k in range(1, m + 1)], axis=1)


def fit():
    M = basis(15)

    def pair(u, v):
        return np.column_stack((u + v, u - v))

    ref = pair(seed, 0)
    A = np.stack([pair(v, 0 * v) for v in M.T] + [pair(v * 0, v) for v in M.T])

    def jac(ref):
        return np.array(
            [
                (evaluate(ref + 1e-5 * j)[0] - evaluate(ref - 1e-5 * j)[0]) / 2e-5
                for j in A
            ]
        ).T

    J = jac(ref)
    ix = qr(J, pivoting=True, mode="economic")[2][:9]
    print("directions", ix, "condition", np.linalg.cond(J[:, ix]))
    disturbance = np.zeros(len(A))
    disturbance[25] = 0.006
    disturbance[ix] = -np.linalg.solve(J[:, ix], J @ disturbance)

    def curve(c):
        return (
            ref
            + np.einsum("i,ijk->jk", disturbance, A)
            + np.einsum("i,ijk->jk", c, A[ix])
        )

    u = root(
        lambda c: evaluate(curve(c))[0], np.zeros(9), jac=lambda c: J[:, ix], tol=1e-11
    )
    p = curve(u.x)
    res, z, cost = evaluate(p)
    print(
        "residual",
        np.linalg.norm(res, np.inf),
        "branch",
        z,
        "cost",
        cost,
        "relative phase span",
        np.ptp(p[:, 0] - p[:, 1]),
    )
    assert np.max(abs(res)) < 1e-12 and z < -0.99999
    # The certificate uses nine individual frame phases, not cosine modes.
    D = np.zeros((9, 2 * N))
    for j in range(0, N, 4):
        for column in range(2):
            q = p.copy()
            q[j, column] += 1e-6
            D[:, 2 * j + column] = (evaluate(q)[0] - res) / 1e-6
    free = qr(D, pivoting=True, mode="economic")[2][:9]
    print("phase offsets", free, "condition", np.linalg.cond(D[:, free]))
    return dict(
        duration=duration,
        phases=[[format(x, ".17f") for x in r] for r in p],
        free=free.tolist(),
        radius="0.0000000001",
    )


if __name__ == "__main__":
    with open("example.json", "w") as f:
        json.dump(fit(), f, indent=1)
        f.write("\n")
