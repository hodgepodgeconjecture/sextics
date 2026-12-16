"""Local contributions to the equivariant normal indices on the pinned sextic.

Use actual eigenvalues for the action on sections, not shifts in the input
monomials. The generator of each inertia group has tangent exponent one.
"""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd

from small_denominator_bound import polynomial, source

GROUP = tuple(product(range(3), range(3), range(2)))


def exponent(m, weights):
    return sum(i*j for i, j in zip(m, weights)) % 6


def branches():
    for a, b, c in GROUP:
        weights = (2*a, 0, 2*b, 3*c, 3*c, (3*c-2*a) % 6)
        assert all(exponent(m, weights) == 0 for m in polynomial)
        assert (exponent(source, weights) + sum(weights)) % 6 == 2*b
        step = gcd(6, *weights)
        e = 6//step
        if e == 1:
            continue
        for x, n in Counter(weights).items():
            if n == 1:
                continue
            tangent = sorted((i-x) % 6//step for i in weights)
            assert tangent[:2] == [0, 0]
            tangent = tangent[2:]  # remove the radial direction and sextic normal
            if 1 not in tangent:
                continue
            tangent.remove(1)  # remove the curve tangent
            contribution = tuple(e-1-sum((u-k) % e for u in tangent) for k in range(e))
            yield (a, b, c), step, 2*b//step, contribution


def check_character(chi, cases):
    differing = set()
    for (a, b, c), step, r, contrib in cases:
        e = 6//step
        k = exponent(chi, (2*a, 2*b, 3*c))//step
        l = (r-k) % e
        cost = -step*(contrib[0]+contrib[k]+contrib[l])
        assert cost >= 0
        if k == l or cost > 6:
            continue
        # In units of one sixth, retain character difference, cost, index difference.
        diff = (k-l)*step % 6
        gap = step*(contrib[k]-contrib[l])
        differing.add((diff, cost, gap))
        assert (cost == 0 and abs(gap) == 12) or (cost >= 3 and abs(gap) <= 6)
    assert len({g for _, c, g in differing if c == 0}) <= 1
    # Total cost plus absolute gap is at most six in any counterexample.
    # At most two positive costs and one zero cost can occur.
    for n in range(1, 4):
        for branch_data in combinations_with_replacement(sorted(differing), n):
            if sum(d for d, _, _ in branch_data) % 6 == 0:
                assert sum(c for _, c, _ in branch_data) + abs(sum(g for _, _, g in branch_data)) > 6


def main():
    cases = list(branches())
    for chi in GROUP:
        check_character(chi, cases)
    print(len(cases), 'local cases. All 18 character tests pass.')
    # For the genus-four models there are two order-two and three order-three
    # branch values. The normalized order-three generator is gamma inverse.
    half = next(v for g, _, _, v in cases if g == (0, 0, 1))
    third = next(v for g, _, _, v in cases if g == (2, 0, 0))
    indices = [1 + half[h % 2] + third[-h % 3] for h in range(6)]
    assert indices == [0, 1, -3, 1, 0, -2]
    print('Genus-four indices in shift order:', indices)


if __name__ == '__main__':
    main()
