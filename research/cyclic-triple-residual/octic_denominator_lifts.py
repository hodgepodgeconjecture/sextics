"""Unramified denominator lifts and the first ramified test at five."""
from itertools import combinations_with_replacement

import numpy as np

from octic_cover_coefficient import linear_combination
from octic_equations import accumulate, cross, ordinary_freedom
from octic_fermat_shears import field, first_identity_corrections, project_row
from octic_source_lift import algebra

PRIME = 5
DIRECTIONS = (
    (1, (0, 0, 3, 0, 0, 0)),
    (1, (1, 0, 0, 1, 0, 1)),
    (1, (3, 0, 0, 0, 0, 0)),
    (4, (0, 0, 0, 0, 0, 3)),
    (4, (0, 0, 0, 3, 0, 0)),
)


def reduce_mod_five(column):
    return {m: int(v) % PRIME for m, v in column.items() if v % PRIME}


def seeds():
    # The gradient used here is that of G=7F.
    ds = [algebra.shifted(algebra.gradient[i], m) for i, m in DIRECTIONS]
    ns = [field({i: {algebra.add(m, algebra.source): 1}}) for i, m in DIRECTIONS]
    return ds, ns


def corrections():
    # n(H)=A*d for the Fermat form H. Scaling d by seven gives n(G)=A*(7d) modulo five.
    for d, n in first_identity_corrections():
        yield {m: 7*v for m, v in d.items()}, n


def obstruction(ds, ns, functional, multiplier, expected):
    """Check a polynomial row-space witness after multiplying by a parameter monomial."""
    def value(col):
        return sum(v * col.get(m, 0) for m, v in functional.items())

    syzygies, multiples = ordinary_freedom()
    matrix = {}
    divided = {}
    for i, d in enumerate(ds):
        monomial = () if i == 0 else (i,)
        cols = [cross(d, k) for k in syzygies]
        if i == 0:
            cols.extend(multiples)
        for j, col in enumerate(cols):
            coefficient = value(col)
            assert coefficient % PRIME == 0
            if coefficient // PRIME % PRIME:
                divided[j, monomial] = coefficient // PRIME % PRIME
            for m, v in reduce_mod_five(col).items():
                matrix.setdefault(m, {})[j, monomial] = v

    # The chosen numerator has exact first identity and second residual divisible by five.
    defect = {}
    for i, j in combinations_with_replacement(range(len(ds)), 2):
        coefficient = cross(ds[i], ns[j])
        if i != j:
            accumulate(coefficient, cross(ds[j], ns[i]), 1)
        assert all(v % PRIME == 0 for v in coefficient.values())
        entry = value(coefficient) // PRIME % PRIME
        if entry:
            defect[i, j] = entry
    assert defect == expected

    tests = [divided]
    for d, n in corrections():
        for base_d, base_n in zip(ds, ns, strict=True):
            assert (value(cross(base_d, n)) + value(cross(d, base_n))) % PRIME == 0
        if d:
            tests.append({(j, ()): v for j, k in enumerate(syzygies)
                          if (v := value(cross(d, k)) % PRIME)})

    # Work in the polynomial ring of the chart, without specializing its parameters.
    def multiply(row, monomial):
        return {(j, tuple(sorted(m + monomial))): v for (j, m), v in row.items()}

    pivots = {}
    for monomial in [(), *((i,) for i in range(1, len(ds)))]:
        for row in matrix.values():
            project_row(multiply(row, monomial), pivots)
    rank = len(pivots)
    for row in tests:
        project_row(multiply(row, multiplier), pivots)
    assert len(tests) == 95 and len(pivots) == rank


def unramified():
    ds, ns = seeds()
    # Coordinates of the shear chart are [1,b,c,d,e]. The first two witnesses give b=d=0.
    obstruction(ds, ns, {(4, 4, 3, 4, 0, 1): 1}, (), {(0, 1): 1})
    obstruction(ds, ns, {(4, 0, 3, 3, 2, 4): 1}, (), {(0, 3): 4})
    support = [(3, 4, 0, 3, 0, 6), (3, 4, 0, 3, 6, 0), (3, 4, 0, 9, 0, 0),
               (3, 4, 6, 3, 0, 0), (9, 4, 0, 3, 0, 0)]
    obstruction(ds, ns, dict(zip(support, [1, 1, 3, 1, 4])), (4,), {(0, 0): 3, (2, 2): 2})
    # If e is nonzero then c is 1 or -1. Each specialization has a constant obstruction.
    support_line = [(0, 4, 9, 3, 0, 0), (3, 4, 6, 3, 0, 0), (6, 4, 3, 3, 0, 0), (9, 4, 0, 3, 0, 0)]
    for c, values, residual in ((1, [1, 4, 4, 1], 4), (-1, [1, 1, 4, 4], 1)):
        base_d = linear_combination([ds[0], ds[2]], (1, c))
        base_n = [linear_combination([ns[0][j], ns[2][j]], (1, c)) for j in range(6)]
        obstruction([base_d, ds[4]], [base_n, ns[4]], dict(zip(support_line, values)),
                    (), {(0, 0): residual})
    # With b=d=e=0 the product c*(3+4*c^2) must vanish.
    obstruction([ds[0], ds[2]], [ns[0], ns[2]], dict(zip(support, [1, 1, 4, 1, 3])),
                (1,), {(0, 0): 3, (1, 1): 4})
    print('Modulo 25 the chart requires b=d=e=0 and c*(c^2-3)=0 for any integral numerator.')


def ramified():
    ds, ns = seeds()
    seed_d = linear_combination([ds[0], ds[4]], (1, 1))
    seed_n = [linear_combination([ns[0][j], ns[4][j]], (1, 1)) for j in range(6)]
    tangent = list(corrections())
    cols = []
    for d, n in tangent:
        col = cross(seed_d, n)
        accumulate(col, cross(d, seed_n), 1)
        cols.append(col)
    _, multiples = ordinary_freedom()
    cols.extend(multiples)
    rows, piv = algebra.echelon(algebra.basis_matrix(cols), reduced=True, prime=PRIME)
    free = sorted(set(range(len(cols))) - set(piv))
    basis = np.zeros((len(cols), len(free)), dtype=np.int64)
    basis[free] = np.eye(len(free), dtype=np.int64)
    basis[piv] = -rows[:len(piv), free] % PRIME

    denominator_columns = [d for d, _ in tangent]
    numerator_columns = [[n[j] for _, n in tangent] for j in range(6)]
    directions = []
    for v in basis[:len(tangent)].T:
        d = reduce_mod_five(linear_combination(denominator_columns, v))
        n = [reduce_mod_five(linear_combination(component, v)) for component in numerator_columns]
        directions.append((d, n))
    assert len(directions) == 102
    denominator_rank = len(algebra.echelon(algebra.basis_matrix([d for d, _ in directions]), prime=PRIME)[1])
    assert denominator_rank == 15
    pivots = {}
    for col in cols:
        project_row(reduce_mod_five(col), pivots)
    assert len(pivots) == 403
    for i, (d, n) in enumerate(directions):
        for j in range(i, len(directions)):
            other_d, other_n = directions[j]
            if not d and not other_d:
                continue
            col = cross(d, other_n)
            if i != j:
                accumulate(col, cross(other_d, n), 1)
            project_row(reduce_mod_five(col), pivots)
    assert len(pivots) == 597
    residual = cross(seed_d, seed_n)
    assert all(v % PRIME == 0 for v in residual.values())
    project_row(reduce_mod_five({m: -v//PRIME for m, v in residual.items()}), pivots)
    assert len(pivots) == 598
    print('Ramification index two: second-order rank 597, augmented rank 598.')


if __name__ == '__main__':
    unramified()
    ramified()
