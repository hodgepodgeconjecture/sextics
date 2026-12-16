"""Character and monomial tests for a quadratic orbit in a row-graded Pfaffian."""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction

from small_denominator_bound import monomials, polynomial, weight

GROUP = list(product(range(3), range(3), range(2)))
QUADRICS = list(monomials(2))
MONOMIALS = sorted(polynomial)


def add(*weights):
    return tuple(sum(x)%m for x,m in zip(zip(*weights), (3,3,2)))


def sum_terms(*terms):
    return tuple(map(sum,zip(*terms)))


def matchings(rows):
    if not rows:
        yield ()
        return
    for j in range(1,len(rows)):
        for tail in matchings(rows[1:j]+rows[j+1:]):
            yield ((rows[0],rows[j]),*tail)


def support_tables():
    triples = {}
    for terms in combinations_with_replacement(QUADRICS,3):
        exponent = sum_terms(*terms)
        if exponent in polynomial:
            keys = tuple(sorted(weight(t) for t in terms))
            triples[keys] = triples.get(keys,0) | 1 << MONOMIALS.index(exponent)
    z = (0,0,3,0,0,0)
    norms = []
    for j in range(3):
        w = (0,j,0)
        linear = [t for t in monomials(1) if not t[2] and weight(t)==w]
        quadrics = [t for t in QUADRICS if not t[2] and weight(t)==add(w,w)]
        support = {sum_terms(z,z)}
        for lists in ((quadrics,)*3, ([z],linear,linear,linear), ([z],linear,quadrics)):
            support.update(sum_terms(*terms) for terms in product(*lists))
        norms.append(sum(1<<i for i,m in enumerate(MONOMIALS) if m in support))
    return triples,norms


def verify():
    # Absorb twice a row shift on each order-three factor into the common twist.
    # Adding the parity character to all rows leaves every entry unchanged.
    target = (1 << len(MONOMIALS))-1
    match = list(matchings(tuple(range(6))))
    triples,norms = support_tables()
    survivors = []
    for parity in (0,1):
        twist = (0,0,parity)
        entry = [[add(a,b,twist) for b in GROUP] for a in GROUP]
        for labels in combinations_with_replacement(range(18),6):
            rows = tuple(GROUP[i] for i in labels)
            if sum(r[2] for r in rows)>3 or any(add(*rows,twist,twist,twist)):
                continue
            pairs = {(i,j):entry[labels[i]][labels[j]] for i,j in combinations(range(6),2)}
            cover = 0
            for edges in match:
                cover |= triples.get(tuple(sorted(pairs[ij] for ij in edges)),0)
            for j,norm in enumerate(norms):
                if cover|norm == target:
                    survivors.append((parity,labels,j))
    assert survivors == [(0,(6,8,10,12,14,16),j) for j in range(3)]
    assert GROUP[6:18:2] == [(i,j,0) for i in (1,2) for j in range(3)]
    mixed = [Fraction(c,7) for m,c in polynomial.items() if max(m)<6]
    assert set(mixed)=={Fraction(5,7)} and mixed[0]**6 != 6**6*Fraction(27,4)
    print('Only one row multiset covers the fixed coefficients; its binary obstruction excludes 5/7.')


if __name__ == '__main__':
    verify()
