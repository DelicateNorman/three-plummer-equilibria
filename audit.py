"""Independent Cartesian elimination, exact interval signs and analytic checks."""

import sympy as sp


def require(condition):
    if not condition:
        raise ArithmeticError("audit failed")


def sign(poly, left, right):
    a = b = 0
    for coeff in poly.all_coeffs():
        a, b = min(a * left, a * right) + coeff, max(b * left, b * right) + coeff
    require(a * b > 0)
    return int(sp.sign(a))


def independent(h2):
    # Original vertices in a Cartesian basis scaled to make edge 12 of length 1.
    # The second axis vector has squared length q2, in the same units.
    X, Y = sp.symbols("X Y")
    a, b, c = map(sp.Integer, [100, 101, 102])
    p = (b + c - a) / (2 * c)
    q2 = b / c - p**2
    # Use the other chart, t1=1,t2=X,t3=Y.
    W1 = 101 * X**3 + 102 * p * Y**3
    W2 = 102 * Y**3
    S = 100 + 101 * X**3 + 102 * Y**3

    def square(i, j):
        return c * ((W1 - i * S) ** 2 + q2 * (W2 - j * S) ** 2) + h2 * S**2

    F = (X**2 * square(1, 0) - square(0, 0)).expand()
    G = (Y**2 * square(p, 1) - square(0, 0)).expand()
    sequence = sp.subresultants(G, F, Y)
    require([sp.degree(g, Y) for g in sequence] == [8, 6, 5, 4, 3, 2, 1, 0])

    def P(g):
        return sp.Poly(g, X, domain=sp.QQ)

    R = P(sequence[-1])
    A = P(sequence[-2].coeff(Y))
    B = P(-sequence[-2].subs(Y, 0))
    squarefree = R.sqf_part()
    regular = squarefree.exquo(sp.gcd(squarefree, A))
    # Certify that Y=B/A is a common root at the regular projections.
    for F0 in (F, G):
        U = sp.Poly(F0, Y)
        val = P(0)
        for i, k in enumerate(U.all_coeffs()):
            val = (val * B + P(k) * (A**i)).rem(regular)
        require(val.is_zero)
    # All positive projection roots are simple, so each lifts uniquely.
    intervals = R.intervals(eps=sp.Rational(1, 10**38), inf=0)
    roots = 0
    for (l, r), mult in intervals:
        require(l > 0 and mult == 1)
        if sign(A, l, r) == sign(B, l, r):
            roots += 1
    require(roots == {3: 7, 21: 5}[h2])
    print(
        "Other chart, core squared",
        h2,
        "isolated positive projections",
        len(intervals),
        "equilibria",
        roots,
    )


def analytic():
    t = sp.Symbol("t")
    s = (t**3 - 1) / (t**3 + 2)
    H = 3 * (t**5 + t**4 + t**3 + 2 * t * t - t - 1) / ((1 + t) * (t**3 + 2) ** 2)
    Q = H + (1 - s) ** 2
    require(((t * t - 1) * Q - 3 * s).cancel() == 0)
    d = 2 * t**7 + 4 * t**6 + 6 * t**5 + 5 * t**4 - 14 * t**3 - 24 * t**2 - 16 * t - 8
    require((H.diff(t) + 3 * t * d / ((1 + t) ** 2 * (t**3 + 2) ** 3)).cancel() == 0)
    require(
        (
            9 / (2 * t * t * Q)
            - t**3
            - 2
            - (t**3 + 2)
            * (1 - t)
            * (2 * t**3 + 4 * t**2 + 6 * t + 3)
            / (2 * t * t * (t * t + t + 1))
        ).cancel()
        == 0
    )
    tests = [
        (sp.Rational(1, 4), 2),
        (sp.Rational(1, 2), 1),
        (sp.Rational(3, 4), 2),
        (sp.Rational(4, 5), 0),
    ]
    for q, n in tests:
        w = sp.Poly((H - q).cancel().as_numer_denom()[0], t)
        require(w.count_roots(0, sp.oo) - int(w.eval(1) == 0) == n)
    a, v, b, c = sp.symbols("a v b c")
    moments = [
        1,
        a,
        v + a * a,
        b + 3 * a * v + a**3,
        c + 4 * a * b + 6 * a * a * v + a**4,
    ]
    G = sum(sp.binomial(sp.Rational(1, 3), i) * t**i * moments[i] for i in range(5))
    require((G**3).diff(t, 2).subs(t, 0).expand() == -2 * v / 3)
    K = -sp.Rational(27, 8) * (G**3).diff(t, 4).subs(t, 0)
    require(K.expand() == 10 * c + 30 * a * b + 27 * a * a * v - 3 * v * v)
    print("Equilateral branches, transverse signs and chord derivatives exact")


if __name__ == "__main__":
    analytic()
    independent(3)
    independent(21)
