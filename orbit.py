"""Exact sufficient test for Rossby witnesses on integral quadratic orbits."""

import json
import sys
from math import isqrt
from copy import deepcopy
from pathlib import Path
import sympy as sp

X, Y = sp.symbols("X Y")


def need(t, why):
    if not t:
        raise ValueError(why)


def integer(t):
    need(type(t) is int, "integer required")
    return t


def pair(t):
    need(type(t) is list and len(t) == 2, "expected pair")
    return tuple(map(integer, t))


def expr(L):
    need(type(L) is list, "expected polynomial")
    ans = sp.Integer(0)
    for term in L:
        need(type(term) is list and len(term) == 3, "expected monomial")
        c, i, j = map(integer, term)
        need(0 <= i and 0 <= j and i + j <= 40, "degree outside checker")
        ans += c * X**i * Y**j
    return ans


def check(Doc):
    need(
        type(Doc) is dict and set(Doc) == {"D", "unit", "seed", "a", "b", "x", "y"},
        "fields",
    )
    D = integer(Doc["D"])
    need(D > 1 and isqrt(D) ** 2 != D, "positive nonsquare D required")
    U, V = pair(Doc["unit"])
    P, Q = pair(Doc["seed"])
    need(
        P > 0 and Q > 0 and U > 1 and V > 0 and U * U - D * V * V == 1,
        "unit or seed invalid",
    )
    K = P * P - D * Q * Q

    def red(f):
        # Substitute Y^2=(X^2-K)/D over Q. Always unique.
        return sp.rem(f, Y**2 - (X**2 - K) / D, Y, domain=sp.QQ[X])

    a, b, x, y = map(lambda k: red(expr(Doc[k])), ("a", "b", "x", "y"))
    c, d = a - x, b - y
    M = a * a + b * b
    N = x * x + y * y
    L = c * c + d * d

    def mul(f, g):
        return red(f * g)

    need(
        sp.expand(mul(a, mul(N, L)) - mul(M, mul(x, L) + mul(c, N))) == 0,
        "identity failed",
    )

    def leading(f):
        f = sp.Poly(f, X, Y, domain=sp.QQ)
        need(not f.is_zero, "forbidden identically zero component")
        k = f.total_degree()
        r = f.nth(k, 0)
        s = f.nth(k - 1, 1) if k else 0
        if r * s < 0:
            pos = (D * r * r > s * s) if r > 0 else (D * r * r < s * s)
        else:
            pos = r > 0 or s > 0
        return int(k), bool(pos)

    da, pa = leading(a)
    db, pb = leading(b)
    leading(x)
    leading(c)
    need(pa and pb, "output not eventually positive")
    return da, db


def certify(doc, target):
    da, db = check(doc)
    if target == "unbounded":
        need(da > 4 * db, "no divergence of a/b^4")
    elif target == "sharp":
        need(da == 4 * db and db > 0, "not quartic growth with b unbounded")
    else:
        raise ValueError("unknown test")
    print("PASS", target, "degrees", da, db)


def unique(pairs):
    need(len(pairs) == len(dict(pairs)), "duplicate key")
    return dict(pairs)


if __name__ == "__main__":
    if len(sys.argv) == 3:
        certify(
            json.loads(Path(sys.argv[2]).read_text(), object_pairs_hook=unique),
            sys.argv[1],
        )
    elif len(sys.argv) == 1:
        case = json.loads(
            Path(__file__).with_name("pell.json").read_text(), object_pairs_hook=unique
        )
        certify(case, "sharp")
        for key, val in [
            (None, None),
            ("both", None),
            ("unit", [3, 1]),
            ("D", 4),
            ("seed", [1, 2]),
            ("a", []),
            ("x", []),
            ("x", case["a"]),
            ("x", case["x"] + [[1, 0, 0]]),
            ("b", [[2, 0, True]]),
            ("y", [[1, 0, 41]]),
        ]:
            z = deepcopy(case)
            if key == "both":
                z["x"] = []
                z["y"] = []
            elif key:
                z[key] = val
            try:
                certify(z, "unbounded" if key is None else "sharp")
            except ValueError as e:
                print("reject", key, str(e))
            else:
                raise RuntimeError("negative control accepted")
    else:
        sys.exit("usage: python orbit.py [unbounded|sharp file.json]")
