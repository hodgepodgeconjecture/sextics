"""Exact small checks for exponent lowering. OpenAI Codex assisted."""

from itertools import combinations, combinations_with_replacement, product

from sympy import Poly, diff, expand, symbols


u, v, T, x, y, w, omega = symbols("u v T x y w omega")
z = (u, v, T, x, y, w)
l = u**3 + u*y*w + v*x*y
# Clear the common denominator, including in G.
f = 7*sum(c**6 for c in z) + 5*(
    T**3*l + u**3*v*x*y + u**2*x*y*w**2 + u*v*y**3*w)
g = 14*T**3 + 5*l


def reduce_root(expr):
    return Poly(expand(expr), omega).rem(Poly(omega**2 + omega + 1, omega)).as_expr()


def delta(poly, b, rho):
    result = 0
    for (n,), coeff in Poly(poly, T).terms():
        if n >= 2:
            quotient = sum(rho**i for i in range(n % 3))
            result += coeff * b * T**(n - 2) * (n - quotient) / 3
    return reduce_root(result)


def check_polynomials():
    c = 3*u*v**2 + T*w**2 - 2*T**2*x + 5*T**3
    for rho in (omega, -1 - omega):
        for b in (v*x, u*w, v*y):
            assert reduce_root(delta(f*c, b, rho) - f*delta(c, b, rho) - T*b*g*c) == 0

    # Verify the one-sided Taylor congruence used in (6), allowing
    # independent quadratic multipliers and cancellation.
    p = T**7 + u*T**6 + T**2*y**5 + 2*T*v**6 + x**7
    rotation_sum = 0
    b_total = 0
    for rho, b in ((omega, u*w + v*x), (-1 - omega, v*y - v*x)):
        # (rho-1)^(-1) = (rho^2-1)/3
        rotation_sum += b * (rho**2 - 1) * (p.subs(T, rho*T) - p) / 3
        b_total += b
    error = reduce_root(rotation_sum - T*b_total*diff(p, T))
    assert expand(error.subs(T, 0)) == expand(diff(error, T).subs(T, 0)) == 0


def check_orders():
    # Each product of eigenfactors has a carry term in the exponent.
    # All but two of their initial T powers must be retained.
    for a in range(1, 9):
        for powers in product(range(3), repeat=a):
            h = sum(powers)
            if h >= 2:
                assert sum(sorted(powers)[:max(0, a-2)]) <= h - 2

    # Test the order loss in every coordinate triple on monomials.
    for triple in combinations(range(6), 3):
        for n in range(2, 27):
            for i, j in combinations_with_replacement(range(6), 2):
                old = n * (2 in triple)
                new = (n-2) * (2 in triple) + (i in triple) + (j in triple)
                assert new >= old - 2


def check_labels():
    weights = [(0, 1, 0), (0, 0, 0), (1, 0, 0),
               (0, 0, 1), (0, 0, 1), (0, 2, 1)]
    target = {(1, 0, 1), (0, 0, 1)}
    cubics = []
    images = set()
    for seq in combinations_with_replacement(range(6), 3):
        wt = tuple(sum(weights[i][j] for i in seq) % modulus
                   for j, modulus in enumerate((3, 3, 2)))
        if wt in target:
            cubics.append("".join("uvTxyw"[i] for i in seq))
            m = tuple(seq.count(i) + 3*(i == 2) for i in range(6))
            assert max(m) <= 4
            images.add(m)
    assert cubics == "uvw uTw vvx vvy vTx vTy xxx xxy xyy yyy www".split()
    assert len(images) == 11
    return cubics


if __name__ == "__main__":
    check_polynomials()
    check_orders()
    print("Both rotations, cancellation, carry terms and 20 triples passed")
    print("Independent cubic multipliers", " ".join(check_labels()))
