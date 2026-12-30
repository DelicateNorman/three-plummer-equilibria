"""Exact count or lower bound for three noncollinear Plummer centers."""

import json
import sys
from itertools import pairwise

import sympy as sp

x, y = sp.symbols("x y")


def require(condition):
    if not condition:
        raise ArithmeticError("failed exact arithmetic check")


def equations(data):
    a, b, c = map(sp.Rational, data["squared_sides"])
    m1, m2, m3 = map(sp.Rational, data["masses"])
    r = sp.Rational(data["core_squared"])
    if min(a, b, c, m1, m2, m3, r) <= 0 or 4 * a * b <= (a + b - c) ** 2:
        raise ValueError("positive parameters and strict triangle required")
    u, v, w = m1 * x**3, m2 * y**3, m3
    base = r * (u + v + w) ** 2
    A = base + c * v * v + b * w * w + (b + c - a) * v * w
    B = base + c * u * u + a * w * w + (a + c - b) * u * w
    C = base + b * u * u + a * v * v + (a + b - c) * u * v
    return ((x * x * A - C).expand(), (y * y * B - C).expand())


def matrices(f, g):
    # Increasing powers of y in each row of the Sylvester matrix.
    def rows(poly, n):
        h = sp.Poly(poly, y)
        return [
            [h.nth(k - i) if k >= i else sp.S.Zero for k in range(14)] for i in range(n)
        ]

    S = rows(g, 6) + rows(f, 8)

    def determinant(z):
        return sp.Poly(sp.Matrix(z).det(method="domain-ge"), x, domain=sp.QQ)

    def minor(i):
        return determinant([row[i : i + 1] + row[2:] for row in S[:-1]])

    R = determinant(S)
    require(R.degree() == 64)
    return R, minor(1), minor(0)


def primitive(P):
    return P.clear_denoms(convert=True)[1].primitive()[1]


def variation(L):
    s = [v for v in L if v]
    return sum(a * b < 0 for a, b in pairwise(s))


def signed_sum(P, Q):
    # Sum of signs of Q over the distinct positive roots of squarefree P.
    require(P.eval(0) != 0 and sp.gcd(P, Q).degree() == 0)
    if P.degree() == 0:
        return 0
    a = primitive(P)
    b = primitive((P.diff() * Q).rem(P))
    at_zero = []
    at_infinity = []
    while True:
        at_zero.append(int(a.eval(0)))
        at_infinity.append(int(a.LC()))
        if b.is_zero:
            break
        # prem multiplies rem by LC(b)^(deg(a)-deg(b)+1).
        multiplier = -1 if b.LC() < 0 and (a.degree() - b.degree() + 1) % 2 else 1
        a, b = b, primitive(-multiplier * a.prem(b))
    return variation(at_zero) - variation(at_infinity)


def positive(P):
    return signed_sum(P, sp.Poly(1, x, domain=sp.QQ))


def count(data, debug=False):
    f, g = equations(data)
    R, A, B = matrices(f, g)
    P = R.sqf_part()
    bad = sp.gcd(P, A * B)
    good = P.exquo(bad)
    n = positive(good)
    signs = signed_sum(good, -A * B)
    require(n >= abs(signs) and (n + signs) % 2 == 0)
    unresolved = positive(bad)
    if debug:
        print(
            "Degrees",
            R.degree(),
            P.degree(),
            bad.degree(),
            "resolved positive x",
            n,
            "sign sum",
            signs,
        )
    return {
        "count" if unresolved == 0 else "lower_bound": (n + signs) // 2,
        "unresolved_positive_abscissas": unresolved,
    }


def at_least(result, k):
    if result.get("count", result.get("lower_bound")) >= k:
        return "CERTIFIED"
    if "count" in result:
        return "REFUTED"
    return "INCONCLUSIVE"


def tests():
    # Signed queries against known factorizations including roots of both signs.
    for n in range(1, 10):
        P = sp.Poly(
            sp.prod(x - j for j in [*range(1, n + 1), -1, -3]) * (x * x + 2),
            x,
            domain=sp.QQ,
        )
        for k in range(12):
            Q = sp.Poly((2 * x - 2 * k - 1) * (-1) ** k, x, domain=sp.QQ)
            require(
                signed_sum(P, Q) == sum(sp.sign(Q.eval(j)) for j in range(1, n + 1))
            )
    print("108 exact sign queries passed")
    trial = {
        "squared_sides": [100, 101, 102],
        "masses": [100, 101, 102],
        "core_squared": 3,
    }
    for bad in [
        {"core_squared": 0},
        {"squared_sides": [1, 1, 4]},
        {"squared_sides": [1, 1, 9]},
        {"masses": [3, 0, 7]},
        {"masses": [-1, 3, 2]},
    ]:
        try:
            equations(trial | bad)
        except ValueError:
            continue
        raise ArithmeticError("accepted invalid geometry")
    print("Rejected five invalid inputs")
    for h2, answer in [(3, 7), (21, 5)]:
        output = count(trial | {"core_squared": h2}, debug=True)
        require(output["count"] == answer)
        require(
            at_least(output, answer) == "CERTIFIED"
            and at_least(output, answer + 1) == "REFUTED"
        )
        print("Squared radius", h2, "count", answer, "higher count rejected")
    symmetric = count(
        {"squared_sides": [25, 25, 25], "masses": [1, 1, 1], "core_squared": 4}
    )
    require(
        symmetric["unresolved_positive_abscissas"] > 0
        and at_least(symmetric, 8) == "INCONCLUSIVE"
    )
    print("Symmetric projection correctly flagged as incomplete")


if __name__ == "__main__":
    if sys.argv[1] == "--test":
        tests()
    else:
        with open(sys.argv[1], encoding="utf-8") as stream:
            model = json.load(stream, parse_float=sp.Rational)
        result = count(model, debug="--details" in sys.argv)
        result["at_least_eight"] = at_least(result, 8)
        print(json.dumps(result))
