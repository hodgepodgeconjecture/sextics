"""Exact period rows and double-cover calculation for cyclic-surface-quadratic.md."""
from collections import Counter, defaultdict
from itertools import product

import sympy as sp

from cyclic_surface_boundary import CASES, first
from cyclic_surface_single import I, K4, K5, MOVES, freq, label, match, neg, word

CUTS = {p: (label(k), label(p)) for k, p, *_ in CASES}
CUTS["12"] = (K4, (1, 2))
s, b = sp.symbols("s b")


def middle(assignment):
    """All exceptional middle labels on two-slot neighbors, including conjugates."""
    groups = defaultdict(dict)
    for h, ((K, P), chi) in assignment.items():
        if K == I or len(P) != 2:
            continue
        i, = set(P) & set(K)
        j, = set(P) - set(K)
        r = freq(h, K)
        if (h[i]+1-r) % 6:
            continue
        assert not (h[j]+1+r) % 6 and sum(h) == 12
        groups[K, P][h] = chi
        groups[K, P][tuple(4-a for a in h)] = neg(chi)
    assert not groups[K5, (4, 5)] and not groups[K5, (1, 2)]
    return groups


def check_orbit(K, P, chars):
    # Fix the two product endpoints and the unramified root.
    # Slot order on M is y4,y5,z1,z2,z4,z5. On the product it is 0,...,5.
    t = K[-1]
    slots = [t-4, 2, 3, t-4, 4, 5]
    reference = 9-t if 3 in P or P == (1, 2) else 2
    stabilizer = []
    for e in product(range(6), repeat=5):
        g = e+(0,)
        if g[5-t] != g[reference]:
            continue
        if all(len({g[slots[i]] for i in block if i not in P}) == 1
               for block in (K, set(range(6))-set(K))):
            stabilizer.append(g)
    assert len(stabilizer) == 36 and 6**5//len(stabilizer) == 216
    assert len(set(chars)) == len(chars)
    assert all(sum(a*b for a, b in zip(g, d)) % 6 == 0
               for g in stabilizer for d in chars)


def tables():
    assignment = match()
    firsts = first(assignment)
    groups = middle(assignment)
    assert len(firsts) == 67
    parts = {}
    for name, (K, P) in CUTS.items():
        chars = groups[K, P]
        check_orbit(K, P, list(chars.values()))
        by_middle = defaultdict(dict)
        for x in sorted(firsts):
            for y in chars:
                step = tuple(v-u for u, v in zip(x, y))
                c = sum(t*G.get(step, 0) for t, G in zip((s, b), MOVES))
                if c:
                    by_middle[y][x] = c
        parts[name] = sp.Matrix([[row.get(x, 0) for x in sorted(firsts)]
                                 for _, row in sorted(by_middle.items())])
        if name == "45":
            orders = {x: d[4]+d[5]-1 for x, d in firsts.items()}
            assert Counter(orders.values()) == {1: 11, 2: 17, 3: 10, 4: 18,
                                                 5: 7, 6: 3, 7: 1}
            hits = sorted((word(x), word(y), str(c), orders[x])
                          for y, row in by_middle.items() for x, c in row.items())
            assert hits == [
                ("001230", "311340", "s", 4), ("003003", "133104", "b", 7),
                ("010113", "043113", "b", 5), ("030003", "043113", "s", 4),
                ("041010", "041313", "-b", 4), ("100104", "133104", "b", 3),
                ("100131", "403131", "s", 5), ("300120", "403131", "s", 3)]
            print("45 hits with orders on the blown up surface")
            for row in hits:
                print(*row)
            print("45 orders on all 67 inputs", sorted(Counter(orders.values()).items()))
    assert [M.rows for M in parts.values()] == [8, 4, 7, 3, 5, 4, 3, 2]
    return parts


def rank(matrix, mixed):
    """Exact upper rank and a minor certifying the lower rank after specialization."""
    cols = matrix.rref()[1]
    if not cols:
        return 0, sp.Integer(1)
    transposed = matrix[:, cols].T
    pivots = transposed.rref()[1]
    det = sp.factor(transposed[:, pivots].det())
    assert det != 0
    if mixed:
        # The rank over Q(b) is attained everywhere except possibly 0,1.
        factors = sp.factor_list(det, b)[1]
        assert all(p in (b, b-1) for p, exponent in factors)
    return len(cols), det


def ranks(parts):
    big = sp.Matrix.vstack(*parts.values())
    assert big.shape == (36, 67)
    for velocity, expected, individual in (
            ((1, 0), 23, [8, 4, 5, 3, 3, 3, 2, 2]),
            ((0, 1), 24, [5, 3, 7, 2, 3, 4, 2, 0]),
            ((1, 1), 33, [8, 3, 7, 3, 5, 4, 3, 2]),
            ((1, b), 34, [8, 4, 7, 3, 5, 4, 3, 2])):
        def test(M):
            return rank(M.subs(dict(zip((s, b), velocity))), velocity == (1, b))
        assert [test(M)[0] for M in parts.values()] == individual
        n, det = test(big)
        assert n == expected
        print(velocity, individual, "joint", n, "minor", det)


def local():
    # t'=u^2 t + tau*gamma*u on the moving equator, v=1/u at zero.
    # The central form is 2*c*u*t dt wedge du through first order in t.
    A, B, c, gamma, u, t, tau, v, w = sp.symbols("A B c gamma u t tau v w")
    a0, a2 = sp.symbols("a0 a2")
    P, Q = a0+A*u+a2*u**2, (B+2*a2*u)*t
    dtheta = sp.diff(Q, t)-sp.diff(P, u)
    assert sp.expand(dtheta) == B-A
    substitution = {u: 1/v, t: w*v**2}
    p, q = P.subs(substitution), Q.subs(substitution)
    assert sp.expand(p*v**2) == a2+A*v+a0*v**2
    # Change of lift from the displacement of the second normal coordinate.
    shifted = sp.expand(p*2*w*v-q/v**2+2*c*gamma*w)
    Bprime = sp.diff(shifted, w).subs(v, 0)
    assert sp.expand(shifted-w*(Bprime+2*a0*v)) == 0
    assert sp.expand(Bprime-(2*A+2*c*gamma-B)) == 0
    strip = sp.integrate(2*c*u*t+tau*dtheta, (t, 0, -tau*gamma/u))
    assert sp.expand(strip*u + tau**2*gamma*(B-Bprime)/2) == 0
    print("Equator coefficient before substitution", sp.factor(strip*u/tau**2))

    # On a normalized curve use formal differentials in a common frame.
    # dA_i and dB_i are holomorphic on the curve before adjusting the lift.
    r, q, x, y, z, w = sp.symbols("r q x y z w")
    lhs = (r-c*z)*(c*y)-(-c*w)*(q+c*x)
    rhs = c*(c*(x*w-y*z)+r*y+q*w)
    assert sp.expand(lhs-rhs) == 0


if __name__ == "__main__":
    local()
    ranks(tables())
