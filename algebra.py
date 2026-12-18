"""Check homogeneous maps, contact algebra, and example multiplicity budgets."""

import sympy as sp

s, t, u = sp.symbols("s t u")
L = s - 2 * u
U = u * (s - u)
F = t * t + u * u
H = F - 2 * s * u
Q = (t * t - U) ** 2 - s * s * U
a, b, x, y = s**3 * t * L, s * Q, t * F * H, F * (-s * s * L + u * H)


def zero(expr):
    if sp.cancel(expr) != 0:
        raise ArithmeticError(expr)


zero(s * x - u * a - t * b)
zero(s * y - u * b + t * a)
# Cleared Kopp form
zero(
    x * (a * a + b * b) * (a * a + b * b - 2 * a * x - 2 * b * y)
    - a * (x * x + y * y) * (x * x + y * y - 2 * a * x - 2 * b * y)
)
X, Y, Z, p, q = sp.symbols("X Y Z p q")
C = (X**2 + Y**2 - Z**2) ** 2 + 4 * Z**2 * (X**2 - Z**2)
zero(Q.subs({s: 2 * Z, u: X + Z, t: Y}) - C)
print("map, ratio, resonance and normalized quartic: exact")
for z, model, cond, sign in [
    (X, q - p * (X - p) / q - (X - p) ** 2 / (2 * q**3), p**2 + q**2 - 1, 1),
    (Y, q + p * (Y - p) / q + (Y - p) ** 2 / (2 * q**3), q**2 - p**2 - 1, -1),
]:
    error = 4 * q**6 * (model**2 + sign * z * z - 1) - (z - p) ** 3 * (
        z - p + 4 * p * q * q
    )
    zero(sp.rem(sp.cancel(error), cond, q))
    print(
        "Taylor contact",
        z,
        "fourth coordinate",
        sp.expand((p - 4 * p * q * q).subs(q**2, 1 - sign * p * p)),
    )
n, h = sp.symbols("n h")


def check_reduction(expr, target):
    e = expr.subs({s: 2 * n, u: n - h}) - target * h
    zero(sp.rem(e, t * t - 3 * n * n + 2 * h * h, t))


G = 4 * n * n - 2 * n * h - h * h
for expr, target in zip(
    (a, b, x, y),
    (
        16 * n**3 * t,
        2 * n * h**3,
        t * (2 * n - h) * G,
        -G * (6 * n * n + 3 * n * h - h * h),
    ),
):
    check_reduction(expr, target)
print("special ellipse reduction exact")
m, k = sp.symbols("m k")


def inspect(label, xi, eta, w, expect):
    def sub(f):
        return sp.Poly(
            sp.expand(f.subs({s: 2 * w, u: xi + w, t: eta})), m, k, domain=sp.QQ
        )

    A, B, R, imag = map(sub, [a, b, x, y])
    g = sp.gcd(sp.gcd(A, B), sp.gcd(R, imag))
    reduced = B.exquo(g)
    print(
        label,
        "remaining degree",
        reduced.total_degree(),
        "B =",
        sp.factor(reduced.as_expr()),
    )
    if reduced.total_degree() != expect:
        raise ArithmeticError("height drop")


inspect("endpoint line", m, k, m, 4)
inspect("secant", 0 * m + k, 2 * k, m, 5)
inspect("through endpoint", m + k, 3 * k, m, 4)
inspect("circle through both endpoints", m * m - k * k, 2 * m * k, m * m + k * k, 4)
inspect("ordinary circle", 2 * (m * m - k * k), 4 * m * k, m * m + k * k, 6)
# (4X-3)^2+(4Y)^2=65 via (1+8i)*(m+ik)^2.
D = m * m + k * k
xx = 3 * D + m * m - k * k - 16 * m * k
yy = 8 * (m * m - k * k) + 2 * m * k
zero((xx - 3 * D) ** 2 + yy**2 - 65 * D**2)
inspect("sharp cubic circle", xx, yy, 4 * D, 6)
# ellipse Y^2+2X^2=3 by a line of slope m/k through (1,1).
w = m * m + 2 * k * k
xx = w - 2 * k * (m + 2 * k)
yy = w - 2 * m * (m + 2 * k)
zero(yy**2 + 2 * xx**2 - 3 * w**2)
inspect("special ellipse", xx, yy, w, 8)
inspect("circle centered at endpoint", 4 * (m * m - k * k) - D, 8 * m * k, D, 4)
