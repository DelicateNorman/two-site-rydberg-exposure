"""Enclose the optimized overlap integral for site-resolved Rydberg pulses."""

from flint import acb, arb, ctx


def density(v, analytic):
    def root(x):
        return x.sqrt(analytic=analytic)

    h = 1 - v
    M = h * h + v**4
    k = root(M)
    S = h / k
    L = S * S
    A = 2 + 2 * L + L**2
    B = 2 - L + L**3
    a = v**2 * A / M
    b = L * B / M
    H = (a + root(a * a + 4 * b)) / 2
    T = v**2 * H
    # D means (1/v)d/dv. Use ordinary derivatives for a,b,H.
    DS = -(v**2) * (2 - v) / (M * k)
    DL = 2 * S * DS
    Mp = 4 * v**3 - 2 * h
    ap = (2 * v * A + v**3 * (2 + 2 * L) * DL - a * Mp) / M
    bp = (v * DL * (B + L * (3 * L * L - 1)) - b * Mp) / M
    Hp = (H * ap + bp) / (2 * H - a)
    DT = 2 * H + v * Hp
    U = L**2 + 2 * T
    W = L**3 + 2 * T
    V = (L + T) * root(W)
    DlogV = (DL + DT) / (L + T) + (3 * L * L * DL + 2 * DT) / (2 * W)
    Dq = (U * DS + S * (2 * L * DL + 2 * DT) - U * S * DlogV) / V
    vf = (L**3 + L + 3 * T) / (2 * root(H) * root(W))
    return -2 * vf * Dq


def require(condition):
    if not condition:
        raise ArithmeticError("enclosure not proved")


if __name__ == "__main__":
    ctx.prec = 128
    z = acb.integral(density, 0, 1)
    print("overlap floor", z)
    require(z.imag.contains(0))
    c = z.real
    B = arb("2.931287735220")
    require(c > arb("2.48007936770699709") and c < arb("2.48007936770699710"))
    require(c * arb(2).sqrt() > arb("3.50736187"))
    require(2 * (c / B) ** 2 - 1 > arb("0.6570193") ** 2)
    require((arb(2).sqrt() * c / B - 1) / (arb(2).sqrt() - 1) > arb("0.47445564"))
    print("sequential floor", c * arb(2).sqrt())
    print("rms", c / B, "weak peak", ((c / B) ** 2 * 2 - 1).sqrt())
    print("both beams fraction", (arb(2).sqrt() * c / B - 1) / (arb(2).sqrt() - 1))
    print("minor intensity", 2 * (c / B) ** 2 - 1)
