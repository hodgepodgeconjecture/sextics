"""One arc on a line surface in characteristic five.

Compute the coherent trace of all degree-six box numerators.
Requires SymPy, PyYAML and python-flint. Prepared with OpenAI Codex assistance.
"""
from itertools import permutations, product

import sympy as sp
from flint import nmod_mat, nmod_poly

from cyclic_prym_frame_surface import system


LENGTH = 426


def poly(x):
    return nmod_poly(x, 5)


ZERO, ONE = poly(0), poly(1)


def mul(x, y):
    return (x*y).truncate(LENGTH)


def dot(a, b):
    return sum((mul(x, y) for x, y in zip(a, b)), ZERO)


def solve(matrix, rhs):
    """Elimination over the truncated ring using unit pivots throughout."""
    rows = [a+b for a, b in zip(matrix, rhs)]
    for i in range(7):
        k = next(k for k in range(i, 7) if rows[k][i][0])
        rows[i], rows[k] = rows[k], rows[i]
        inv = rows[i][i].inverse_series_trunc(LENGTH)
        rows[i] = [mul(x, inv) for x in rows[i]]
        for j in range(7):
            if i != j:
                rows[j] = [a-mul(rows[j][i], b) for a, b in zip(rows[j], rows[i])]
    return [a[7:] for a in rows]


def arc():
    variables, eq, jac, _, _ = system()

    def convert(f):
        terms = []
        # r=0, including in the two independent tangent calculations.
        for powers, c in sp.Poly(f.subs(variables[-1], 0), *variables[:-1],
                                 domain=sp.QQ).terms():
            coefficient = int(c.p)*pow(int(c.q), -1, 5) % 5
            if coefficient:
                terms.append((coefficient, [i for i, n in enumerate(powers)
                                            for _ in range(n)]))
        return terms

    def evaluate(terms):
        total = ZERO
        for c, indices in terms:
            value = ONE
            for j in indices:
                value = mul(value, point[j])
            total = total+c*value
        return total

    equations = [convert(f) for f in eq]
    derivatives = [[convert(jac[i, j]) for j in range(9)] for i in range(7)]
    z = poly([0, 1])
    point = [poly(d) for d in (0, 2, 1, 2, 3, 3, 4)]+[z, 2+z+z**5+z**13]
    for _ in range(LENGTH.bit_length()+1):
        residual = [evaluate(f) for f in equations]
        J = [[evaluate(f) for f in row] for row in derivatives]
        if not any(residual):
            break
        change = solve([row[:7] for row in J], [[g] for g in residual])
        point = [x-d[0] for x, d in zip(point, change)]+point[7:]
    assert not any(residual)
    # The two tangent columns on the SURFACE are evaluated along the arc.
    tangents = solve([row[:7] for row in J], [[-q for q in row[7:]] for row in J])
    tangents += [[ONE, ZERO], [ZERO, ONE]]
    assert all(not dot(row, col) for row in J for col in zip(*tangents))
    return point[:4], point[4:8], list(zip(*tangents))


def coefficients(a, b, tangents):
    def sign(perm):
        count = sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4))
        return 1-2*(count % 2)

    def det(c, d):
        # Expansion in the y row of the last column carries a minus sign.
        return -sum(sign(s)*mul(mul(a[s[0]], b[s[1]]), mul(c[s[2]], d[s[3]]))
                    for s in permutations(range(4)))

    u, v = tangents
    D = [det(u[4:8], v[4:8]),
         det(u[:4], v[4:8])+det(u[4:8], v[:4]),
         det(u[:4], v[:4])]
    assert [int(x[0]) for x in D] == [1, 4, 1]
    return D


def protected(label):
    i, _, k, l, h, n = label
    return (2*i+3*l+3*h+n+3) % 6 == 0 and k % 3 != 2


def main():
    a, b, tangents = arc()
    D = coefficients(a, b, tangents)
    # Record order u,v,T,x,y,w at the point B+s A.
    A = [a[0], a[1], ONE, a[2], ZERO, a[3]]
    B = [b[0], b[1], ZERO, b[2], ONE, b[3]]

    def trace(label):
        t = D+[ZERO, ZERO]
        for i, n in enumerate(label):
            for _ in range(n):
                t = [mul(v, B[i])+mul(w, A[i]) for v, w in zip(t, [ZERO]+t)]
        return t[4]

    labels = sorted((e for e in product(range(5), repeat=6) if sum(e) == 6),
                    key=lambda e: (not protected(e), e[2] % 3, e))
    assert len(labels) == 426 and sum(map(protected, labels)) == 67
    assert sum(protected(e) and e[2] % 3 == 0 for e in labels) == 41
    assert (3, 0, 0, 3, 0, 0) in labels[:41]
    rows = []
    for label in labels:
        value = trace(label)
        rows.append([int(value[j]) for j in range(LENGTH)])
    for size, expected in [(41, 1), (67, 1), (426, 4)]:
        W = nmod_mat([row[:size] for row in rows[:size]], 5)
        assert W.rank() == size and int(W.det()) == expected
        print('trace rank', size, 'leading determinant', expected)


if __name__ == '__main__':
    main()
