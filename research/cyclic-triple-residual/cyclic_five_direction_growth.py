"""Five invariant directions with strict two-step growth on the fixed and Fermat sextics."""
from itertools import combinations_with_replacement
import numpy as np

from small_denominator_bound import add, echelon, jacobian_columns, monomials, polynomial, source, weight

SUPPORTS = (
    ('+310110', '+303000', '+200112', '+110031', '+103011', '+013110'),
    ('+200202', '+400101', '-130011', '-020103', '+020040', '+000033'),
    ('-040110', '+013020', '-110031', '-013110', '-110301', '-000033'),
    ('-000213', '+000330', '+103011', '+103101', '-200022', '-110211'),
    ('+200202', '-033000', '-220002', '+006000', '-330000', '+013200'),
)
POST = ('220002', '040200', '020013', '000600', '000330')


def quotient(degree, char, prime, fermat):
    mons = [m for m in monomials(degree) if weight(m) == char]
    index = {m:i for i, m in enumerate(mons)}
    pivots = {}
    if fermat:
        free = [i for i, m in enumerate(mons) if max(m) <= 4]
    else:
        for col in jacobian_columns(degree, char):
            row = {index[m]:c % prime for m,c in col.items() if c % prime}
            while row:
                j = max(row)
                coeff = row.pop(j)
                if j not in pivots:
                    inverse = pow(coeff, -1, prime)
                    pivots[j] = {i:v*inverse % prime for i,v in row.items()}
                    break
                for i,v in pivots[j].items():
                    value = (row.get(i, 0) - coeff*v) % prime
                    if value:
                        row[i] = value
                    else:
                        row.pop(i, None)
        free = [i for i in range(len(mons)) if i not in pivots]
    normal = np.zeros((len(mons), len(free)), dtype=np.int64)
    normal[free] = np.eye(len(free), dtype=int)
    for j in sorted(pivots):
        for i,v in pivots[j].items():
            normal[j] -= v*normal[i]
        normal[j] %= prime
    assert len(free) == sum(max(m) <= 4 for m in mons)
    return [mons[i] for i in free], index, normal


def matrices(directions, left, right, prime):
    _, index, normal = right
    return [sum(c*normal[[index[add(n,m)] for n in left[0]]] for m,c in move.items()) % prime
            for move in directions]


def rank(matrix, prime):
    return len(echelon(matrix, prime=prime)[1])


def verify():
    moves = [{tuple(map(int, s[1:])):(1 if s[0] == '+' else -1) for s in support} for support in SUPPORTS]
    old = [{tuple(map(int,s)):1} for s in POST]
    assert all(sum(m) == 6 and weight(m) == (0,0,0) for move in moves for m in move)
    assert {m:c for m,c in polynomial.items() if max(m) < 6} == {m:5 for m in moves[0]}
    char = weight(source)
    dual = weight(tuple(4-i for i in source))
    for prime in (101,109):
        for fermat in (True,False):
            tangent = quotient(6, (0,0,0), prime, fermat)
            one = ([(0,)*6], {}, None)
            assert rank(np.vstack(matrices(moves, one, tangent, prime)), prime) == 5
            a,b,c = [quotient(i, char, prime, fermat) for i in (6,12,18)]
            ad,bd = [quotient(i, dual, prime, fermat) for i in (6,12)]
            assert [len(t[0]) for t in (a,b,c,ad,bd)] == [41,119,26,26,119]
            up = matrices(moves, a, b, prime)
            down = matrices(moves, b, c, prime)
            conjugate = matrices(moves, ad, bd, prime)
            assert rank(np.vstack(up), prime) == rank(np.vstack(conjugate), prime) == 119
            rng = np.random.default_rng(42)
            witness = np.zeros((1066,1066), dtype=np.int64)
            for i,j in combinations_with_replacement(range(5), 2):
                product = up[i] @ down[j] % prime
                assert np.array_equal(product, up[j] @ down[i] % prime)
                witness += np.kron(product, rng.integers(0,3,(26,41)))
            assert rank(witness % prime, prime) == 1066
            print('Fermat' if fermat else 'Fixed', prime, '119/119 on both sides, two-step rank 1066.')
            if prime == 109 and not fermat:
                assert [rank(np.vstack(matrices(old, l, r, prime)), prime)
                        for l,r in ((a,b), (ad,bd))] == [119,104]
                print('Five posted monomials independently reproduced at 109: 119 and 104.')


if __name__ == '__main__':
    verify()
