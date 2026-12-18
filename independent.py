"""Independent floating checks: block exponentials, Frechet derivatives and quadrature."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm, expm_frechet
from flint import arb, ctx
import verify


def evolution(doc):
    w = np.exp(1j * np.array(doc["phases"], float))
    h = float(doc["duration"]) / len(w)
    Z = 0.0
    G = []
    rows = []
    for sites in [(0,), (1,), (0, 1)]:
        d = 1 + len(sites)
        P = np.diag([0] + [1] * (d - 1))
        y = np.zeros((d, 10), complex)
        y[0, 0] = 1
        for i, pair in enumerate(w):
            H = np.zeros((d, d), complex)
            H[1:, 0] = pair[list(sites)] / 2
            H[0, 1:] = H[1:, 0].conj()
            A = -1j * H
            E = expm(h * np.block([[A, P], [np.zeros_like(H), A]]))
            U = E[:d, :d]
            z = U @ y
            Z += np.vdot(z[:, 0], E[:d, d:] @ y[:, 0]).real / 4
            for col, j in enumerate(doc["free"], 1):
                if j // 2 != i or j % 2 not in sites:
                    continue
                row = 1 + sites.index(j % 2)
                K = np.zeros_like(H)
                K[row, 0] = 1j * H[row, 0]
                K[0, row] = K[row, 0].conjugate()
                z[:, col] += (
                    expm_frechet(h * A, -1j * h * K, compute_expm=False) @ y[:, 0]
                )
            y = z
        G.append(y[0])
        for line in y[1:]:
            rows.extend([line.real, line.imag])
    a, b, c = G
    prod = a[0] * b[0] * c[0].conjugate()
    rows.append(
        -np.r_[
            prod,
            a[1:] * b[0] * c[0].conjugate()
            + a[0] * b[1:] * c[0].conjugate()
            + a[0] * b[0] * c[1:].conjugate(),
        ].imag
    )
    return np.array(rows), Z, prod.real


def validate(doc):
    expected, cost, phase = evolution(doc)
    w = [[(1j * verify.acb(x)).exp() for x in row] for row in doc["phases"]]
    active = {j: i for i, j in enumerate(doc["free"], 1)}
    gs = []
    J = []
    value = 0
    for sites in [[0], [1], [0, 1]]:
        mat, population = verify.sector(sites, arb(doc["duration"]) / len(w), w, active)
        value += float(population) / 4
        out = np.array(
            [[complex(mat[i, j]) for j in range(10)] for i in range(mat.nrows())]
        )
        gs.append(out[0])
        for v in out[1:]:
            J.extend([v.real, v.imag])
    a, b, c = gs
    r = c[0] * np.conj(a[0] * b[0])
    J.append(
        np.r_[
            r,
            c[1:] * np.conj(a[0] * b[0]) + c[0] * np.conj(a[1:] * b[0] + a[0] * b[1:]),
        ].imag
    )
    error = np.max(np.abs(expected - J))
    print(
        "matrix exponential",
        cost,
        "max derivative/residual difference",
        error,
        "cost difference",
        abs(cost - value),
    )
    if max(error, abs(cost - value), abs(phase - r.real)) > 1e-11:
        raise ArithmeticError("inconsistent propagation")


if __name__ == "__main__":
    ctx.prec = 150
    validate(json.loads(Path("example.json").read_text()))
    rng = np.random.default_rng(4001)
    for n in (6, 31, 128):
        validate(
            dict(
                free=rng.choice(2 * n, 9, replace=False).tolist(),
                duration="9.02",
                phases=[[str(a), str(b)] for a, b in rng.uniform(-3, 3, (n, 2))],
            )
        )

    # Positive real arithmetic only. No complex integration or derivatives.
    n = 65536
    lo = arb(0)
    last_q = last_f = hi = None
    for i in range(1, n):
        r = 1 + (arb(i) / (n - i)) ** 2
        A = 2 * r - 1 / r - 1 / r**2
        B = 2 * r - 3 + 1 / r + 1 / r**2 - 1 / r**3
        t = (A + (A * A + 4 * B).sqrt()) / 2
        x = t / (1 + t)
        y = 2 * t * r * r / (1 + 2 * t * r * r)
        q = (1 - x) * (1 - y).sqrt() + (2 * x * (1 - x) * y).sqrt()
        f = (2 * x + y) / (2 * x * (2 * y).sqrt())
        if i == 1:
            if not (q > arb("0.5") and q < 1):
                raise ArithmeticError("tail")
            hi = 8 * (1 - q).sqrt().sqrt() ** 3 / 3
        else:
            if not (last_q > q and last_f > f):
                raise ArithmeticError("mesh")
            lo += 2 * f * (last_q - q)
            hi += 2 * last_f * (last_q - q)
        last_q, last_f = q, f
    lo += q * 3 / arb(2).sqrt()
    hi += q * 2 * f
    print("independent Darboux lower", lo, "upper", hi)
    if not (lo > arb("2.4800") and hi < arb("2.4802")):
        raise ArithmeticError("inconclusive")
