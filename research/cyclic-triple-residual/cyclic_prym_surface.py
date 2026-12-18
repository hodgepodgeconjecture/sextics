"""Fermat surface trace on all 900 slots. Prepared with OpenAI Codex assistance."""

from fractions import Fraction as Q
from itertools import product
from math import prod

from cyclic_prym_curve_test import rank


def grid():
    # At u = x = 1 let v = i and y = j.
    first, second = range(1, 5), range(5, 8)
    for group, other, sign in ((first, second, 1), (second, first, -1)):
        for i, j in product(group, repeat=2):
            di = prod(i-k for k in group if i != k)
            dj = prod(j-k for k in group if j != k)
            jac = sign*di*dj*prod((i-k)*(j-k) for k in other)
            assert jac and (-1-i**6)*(-1-j**6)
            yield i, j, Q(1, jac)


def main():
    z = list(grid())
    assert len(z)*36 == 900
    # In each slot use T^6 = -1-i^6, w^6 = -1-j^6. For the block T^k w^l,
    # the trace of multiplication after division by 36*T^5*w^5 picks
    # precisely the complementary block T^(5-k) w^(5-l).
    for i, j, weight in z:
        for k, t in product(range(6), range(4)):
            for base in (i, j):
                e, r = divmod(k+t-5, 6)
                tr = Q(-1-base**6)**e if r == 0 else 0
                assert tr == (k+t == 5)
    restricted = paired = 0
    for k, l in product(range(6), repeat=2):
        ev = [[i**a*j**b for i, j, _ in z]
              for a, b in product(range(8-k), range(8-l))]
        res = [[i**a*j**b*weight for i, j, weight in z]
               for a, b in product(range(k-1), range(l-1))]
        assert all(sum(a*b for a, b in zip(v, w)) == 0
                   for v, w in product(ev, res))
        restricted += rank(ev)
        paired += rank(res)
    assert (900-restricted, paired) == (128, 100)
    # A = u^3 x^3. Choose h = T^5 w^5 just above (1,1).
    assert z[0][:2] == (1, 1)
    print("Dimension of H^1(B)", 900-restricted, "pairing rank", paired)
    print("Trace for the selected slot up to sign", z[0][2])


if __name__ == "__main__":
    main()
