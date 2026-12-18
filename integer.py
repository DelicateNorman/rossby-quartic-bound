"""Independent exact tests, using only the Python standard library."""

from fractions import Fraction as F
from math import gcd


def check(a, b, x, y):
    def frequency(r, s):
        return F(r, r * r + s * s)

    u, v = a - x, b - y
    assert a * b * x * u and gcd(a, b, x, y) == 1
    assert frequency(a, b) == frequency(x, y) + frequency(u, v)
    # Independently the Wu--Peng circle norm identity.
    r, s = x * u - y * v, x * v + y * u
    M = a * a + b * b
    assert (2 * a * r - M * a) ** 2 + (2 * a * s - M * b) ** 2 == M**3
    return F(x * a + b * y, M) * 2 - 1, F(x * b - a * y, M) * 2


def from_ratio(X, Y, Z):
    # Use complex reciprocal frequency instead of the homogeneous map.
    # R=(1+X/Z-iY/Z)/2 ; 1/R+1/(1-R)-1=4/(1-(X/Z-iY/Z)^2)-1.
    u = Z * Z - X * X + Y * Y
    v = 2 * X * Y
    A = -4 * Z * Z * v
    B = u * u + v * v - 4 * Z * Z * u
    a, b, x, y = 2 * Z * A, 2 * Z * B, (Z + X) * A + Y * B, (Z + X) * B - Y * A
    g = gcd(a, b, x, y)
    return tuple(t // g for t in (a, b, x, y))


if not __debug__:
    raise RuntimeError("assertions required")
examples = [
    (334508643, 34, 10148112, 149944574),
    (25157928, 37, 4208896, -18011242),
    (153720320, 52, 55297625, -129549346),
    (53244312576, 364, 2486684744, 26914707473),
    (55423984956, 373, 7875257660, 38038981685),
]
for row in examples:
    a, b, x, y = row
    X, Y = check(*row)
    assert a * a > 3 * b**8
    print("Wu-Peng", a, b, F(a, b**4), "ratio", X, Y)

p, q = 1, 0
for n in range(1, 33):
    p, q = 15 * p + 56 * q, 4 * p + 15 * q
    m, k = p + 5 * q, 4 * q
    D = m * m + k * k
    assert gcd(m, k) == 1 and 11 * k * k - 40 * k * m + 16 * m * m == 16
    xx = 3 * D + m * m - k * k - 16 * m * k
    yy = 8 * (m * m - k * k) + 2 * m * k
    a, b, x, y = from_ratio(xx, yy, 4 * D)
    X, Y = check(a, b, x, y)
    assert (4 * X - 3) ** 2 + (4 * Y) ** 2 == 65
    if n <= 3 or n == 32:
        print(
            "cubic",
            n,
            "digits",
            len(str(abs(a))),
            len(str(abs(b))),
            "a/b^3",
            float(abs(F(a, b**3))),
        )

n, t = 1, 1
for i in range(32):
    n, t = 2 * n + t, 3 * n + 2 * t
    H = 4 * n * n - 2 * n - 1
    a, b = 16 * n**3 * t, 2 * n
    X, Y = check(a, b, t * (2 * n - 1) * H, -H * (6 * n**2 + 3 * n - 1))
    assert Y * Y + 2 * X * X == 3
    assert F(a, b**4) ** 2 == 3 - F(8, b * b)
    if i in (0, 1, 2, 31):
        print(
            "quartic",
            i + 1,
            "digits",
            len(str(a)),
            len(str(b)),
            "a/b^4",
            float(F(a, b**4)),
        )
