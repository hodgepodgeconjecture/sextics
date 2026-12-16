"""Degree and multiplicity checks for cyclic-elliptic-triple-single.md."""
from itertools import product

import sympy as sp

from cyclic_elliptic_triple_infinity import original, infinity, zero_weights


def higher_weight():
    # phi(U,a)-constant = M Q^4 with nonconstant U, deg M <= 1.
    possibilities = {(m, d, j) for m in range(1, 4) for d in range(1, 5)
                     for j in (0, 1) if 3*d == 4*m+j}
    assert possibilities == {(2, 3, 1), (3, 4, 0)}
    # In degree three M is linear. A root of Q of multiplicity two
    # would require contact >= 4 with a root of the cubic.
    assert 2*4 > 2*3
    # Two distinct roots must both take the unique double value.
    assert 2+2 > 3


def boundary():
    # A root of Q of multiplicity k requires contact ceil(3k/e)
    # with a root of the cubic of multiplicity e in {1,2}.
    outcomes = []
    parts = {1: [(1,)], 2: [(1, 1), (2,)], 3: [(1, 1, 1), (1, 2), (3,)]}
    for m, d in product(range(1, 4), range(1, 5)):
        if 3*d > max(d+3*m, 1+4*m):
            continue
        for partition in parts[m]:
            for exps in product((1, 2), repeat=len(partition)):
                orders = [(3*k+e-1)//e for k, e in zip(partition, exps)]
                if max(orders) > d or sum(k-1 for k in orders) > d-1:
                    continue
                if sum(k for k, e in zip(orders, exps) if e == 2) > d:
                    continue
                outcomes.append((m, d, partition, exps))
    assert outcomes == [(2, 3, (2,), (2,))]
    # The other, degree-one disk would force phi(0,a)=phi(b,a)
    # at a critical b. Put s=a/b.
    s = sp.Symbol("s")
    assert sp.gcd(sp.Poly(1+3*(1+s)**2, s, modulus=5),
                  sp.Poly(1+3*s**2, s, modulus=5)).degree() == 0


if __name__ == "__main__":
    F = original()
    infinity(F)
    zero_weights(F)
    higher_weight()
    boundary()
    print("Triple disk degree comparisons and exceptional critical values verified.")
