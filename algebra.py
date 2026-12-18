"""Exact gradient and regularization checks for the single-constraint minimum."""

import sympy as s

r, t, x, y, w, L, T, H, v = s.symbols("r t x y w L T H v", positive=True)


def zero(expr):
    if s.factor(expr) != 0:
        raise ArithmeticError(s.factor(expr))


A = 2 * r - 1 / r - 1 / r**2
B = 2 * r - 3 + 1 / r + 1 / r**2 - 1 / r**3
gx = -1 + (1 - 2 * x) * r / (1 - x)
gy = (1 - x) / (2 * (1 - y)) * (1 / r - 1)
P = (2 * y * y * gy + x * (y - 2 * x) * gx).subs(
    {x: t / (1 + t), y: 2 * t * r * r / (1 + 2 * t * r * r)}
)
print("stationarity factor", s.factor(s.cancel(P / (t * t - A * t - B))))
zero(P - 2 * t * t * r**3 / ((1 + t) ** 2 * (1 + 2 * t * r**2)) * (t * t - A * t - B))

q = (1 + 2 * t * r) / ((1 + t) * s.sqrt(1 + 2 * t * r * r))
zero(
    s.diff(q, t) * (1 + t) ** 2 * (1 + 2 * t * r * r) ** s.Rational(3, 2)
    + (r - 1) ** 2
    - r * r * t * (2 * r - 3 - 2 * r * t)
)
zero((A / r).subs(r, 1 / L) - (1 - L) * (2 + 2 * L + L**2))
zero((B / r**2).subs(r, 1 / L) - L * (1 - L) * (2 - L + L**3))
f = (2 * x + y) / (2 * s.sqrt(2 * y) * x)
zero(
    f.subs({x: T / (L + T), y: 2 * T / (L**3 + 2 * T)})
    - (L**3 + L + 3 * T) / (2 * s.sqrt(T) * s.sqrt(L**3 + 2 * T))
)
zero(
    q.subs({r: 1 / L, t: T / L})
    - (L**2 + 2 * T) * s.sqrt(L) / ((L + T) * s.sqrt(L**3 + 2 * T))
)
print("rational reduction and monotonicity identities: OK")

e, c = s.symbols("e c", positive=True)
z = s.symbols("z", positive=True)
W = w - c * e
Y = 1 - z * e
S = 1 + W * W - e
g = e * s.sqrt(z) + s.sqrt((S - 2 * W**2) * Y)
zero(
    (s.diff(g, e).subs(e, 0) * 2 * s.sqrt(1 - w * w)).subs(z, 1 - w * w)
    - (2 * w * c - w**4)
)
zero(
    (s.diff((S + Y) / (W * s.sqrt(Y)), e).subs(e, 0) * w).subs(z, 1 - w * w)
    + 1
    - w * w * (1 - w * w) / 2
    - c * (2 / w - w)
)
print("joint boundary descent identities: OK")
