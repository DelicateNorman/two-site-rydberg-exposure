"""Interval certificate for a strict upper bound on two-site CZ exposure."""

from copy import deepcopy
import json
from pathlib import Path
import re
import sys
from flint import acb, arb, arb_mat, acb_mat, ctx

IMAG = acb(0, 1)
B = "2.931287735220"


def need(ok, why):
    if not ok:
        raise ValueError(why)


def unique(pairs):
    need(len(pairs) == len(dict(pairs)), "duplicate field")
    return dict(pairs)


def decimal(value):
    need(
        type(value) is str and re.fullmatch(r"-?[0-9]+(?:[.][0-9]+)?", value),
        "decimal string",
    )
    return arb(value)


def sector(sites, h, w, active):
    k = len(sites)
    root = arb(k).sqrt()
    rate = root / 2
    c, s = (rate * h).cos(), (rate * h).sin()
    cc = h / 2 + s * c / (2 * rate)
    ss = h / 2 - s * c / (2 * rate)
    cs = s * s / rate
    psi = acb_mat(k + 1, 10)
    psi[0, 0] = 1
    cost = arb(0)
    for frame, pair in enumerate(w):
        v = [0] + [pair[j] / root for j in sites]
        U = acb_mat(k + 1, k + 1)
        U[0, 0] = c
        b = acb(0)
        for i in range(1, k + 1):
            vi = v[i].conjugate()
            b += vi * psi[i, 0]
            U[0, i] = -IMAG * s * vi
            U[i, 0] = -IMAG * s * v[i]
            for j in range(1, k + 1):
                U[j, i] = int(i == j) + (c - 1) * v[j] * vi
        # Ground amplitude at time tau: cos(rate*tau)*g - i sin(rate*tau)*b.
        g = psi[0, 0]
        cost += (
            h
            - cc * abs(g) ** 2
            - ss * abs(b) ** 2
            - cs * (g.conjugate() * (-IMAG * b)).real
        )
        nxt = U * psi
        for row, j in enumerate(sites, 1):
            column = active.get(2 * frame + j)
            if column is not None:
                # Differentiate the conjugation by the row phase.
                for m in range(k + 1):
                    nxt[m, column] += IMAG * (
                        int(m == row) * nxt[m, 0] - U[m, row] * psi[row, 0]
                    )
        psi = nxt
    return psi, cost


def norm(A):
    sums = [
        sum(abs(A[i, j]) for j in range(A.ncols())).upper() for i in range(A.nrows())
    ]
    need(all(z.is_finite() for z in sums), "nonfinite norm")
    return max(sums)


def test(doc, target=B):
    need(
        type(doc) is dict and set(doc) == {"duration", "radius", "free", "phases"},
        "fields",
    )
    T = decimal(doc["duration"])
    rho = decimal(doc["radius"])
    cap = decimal(target)
    need(T > 0 and rho > 0 and cap > 0, "positivity")
    p = doc["phases"]
    need(
        type(p) is list
        and len(p) > 0
        and all(type(a) is list and len(a) == 2 for a in p),
        "phase pairs",
    )
    f = doc["free"]
    need(
        type(f) is list
        and len(f) == 9
        and all(type(i) is int and 0 <= i < 2 * len(p) for i in f)
        and len(set(f)) == 9,
        "nine distinct offsets",
    )
    active = {j: k for k, j in enumerate(f, 1)}
    w = [[(IMAG * decimal(a)).exp() for a in pair] for pair in p]
    h = T / len(p)
    Z = arb(0)
    G = []
    rows = []
    for atoms in ((0,), (1,), (0, 1)):
        state, cost = sector(atoms, h, w, active)
        Z += cost / 4
        G.append([state[0, i] for i in range(10)])
        for j in range(1, state.nrows()):
            rows.append([state[j, i].real for i in range(10)])
            rows.append([state[j, i].imag for i in range(10)])
    a, b, d = G
    phase = d[0] * (a[0] * b[0]).conjugate()
    rows.append(
        [phase.imag]
        + [
            (
                d[i] * (a[0] * b[0]).conjugate()
                + d[0] * (a[i] * b[0] + a[0] * b[i]).conjugate()
            ).imag
            for i in range(1, 10)
        ]
    )
    need(phase.real + 9 * rho * h < 0, "wrong phase branch")
    F = arb_mat([[r[0]] for r in rows])
    J = arb_mat([r[1:] for r in rows])
    R = J.inv()
    # R encloses the single inverse of the exact center Jacobian.
    contraction = norm(R) * 81 * rho * (h + h * h)
    step = norm(R * F)
    need(
        contraction < 1 and step + contraction * rho < rho,
        "no contraction into the phase box",
    )
    err = 9 * rho * h * T * 3 / 4
    need(Z + err < cap, "upper bound not established")
    return len(w), step, contraction, phase.real, Z, err


def selftest():
    case = json.loads(
        Path(__file__).with_name("example.json").read_text(), object_pairs_hook=unique
    )
    example = "2.936"
    n, step, m, z, c, e = test(case, example)
    print("PASS example", n, "frames; cap", example)
    print("correction <=", step, "Lipschitz <=", m)
    print("phase real", z, "center exposure", c, "error <=", e)
    need(c - e > decimal(B), "example not separated from B")
    gap = [decimal(x) - decimal(y) for x, y in case["phases"]]
    delta = gap[0] - gap[-1]
    need(
        delta - 4 * decimal(case["radius"]) > arb("0.026")
        and delta + 4 * decimal(case["radius"]) < arb("0.027"),
        "phase variation",
    )
    print("first minus last relative phase", delta, "before correction")
    for name in [
        "strict",
        "shift",
        "radius",
        "wrong branch",
        "repeat",
        "bool",
        "small",
        "bad float",
    ]:
        bad = deepcopy(case)
        if name == "shift":
            bad["phases"][8][0] = "1.0"
        if name == "radius":
            bad["radius"] = "1"
        if name == "wrong branch":
            bad["duration"] = "0.01"
        if name == "repeat":
            bad["free"][1] = bad["free"][0]
        if name == "bool":
            bad["free"][0] = False
        if name == "small":
            bad["radius"] = "0.00000000000000000001"
        if name == "bad float":
            bad["phases"][1][1] = "nan"
        try:
            test(bad, B if name == "strict" else example)
        except (ValueError, ZeroDivisionError) as exc:
            print("reject", name, str(exc))
        else:
            raise AssertionError("bad example accepted")


if __name__ == "__main__":
    ctx.prec = 160
    if len(sys.argv) > 3 and sys.argv[1] == "--bits":
        ctx.prec = max(64, int(sys.argv[2]))
        del sys.argv[1:3]
    if len(sys.argv) == 1:
        selftest()
    elif len(sys.argv) in (2, 3):
        if len(sys.argv) == 3:
            need(sys.argv[1] == "--demo", "expected --demo")
            goal = "2.936"
        else:
            goal = B
        data = json.loads(Path(sys.argv[-1]).read_text(), object_pairs_hook=unique)
        info = test(data, goal)
        print("PASS cap", goal, info)
    else:
        sys.exit("usage: verify.py [--bits N] [ [--demo] file.json ]")
