"""Test poles of arbitrary order using the universal homogeneous numerator freedom."""
from itertools import combinations

import numpy as np

from octic_equations import accumulate, cross, ordinary_freedom
from octic_five_adic_model import P, denominator_model, kernel, reduced_rows, substitute
from octic_fermat_shears import project_row
from octic_shared_shear_lifts import field_sum, integral_pairs, linear_combination, linear_term, ordinary_columns, remainder, residue
from octic_source_lift import algebra
from octic_unramified_shear_families import affine_space, families, monomial_fields, rational_candidates


def independent_columns():
    syzygies, multiples = ordinary_freedom()
    labels = []
    for i, j in combinations(range(6), 2):
        wt = algebra.weight(algebra.add(algebra.source, algebra.add(algebra.units[i], algebra.units[j])))
        labels.extend((i, j, m) for m in algebra.monomials(4) if algebra.weight(m) == wt)
    assert len(labels) == len(syzygies)
    position = {m: i for i, m in enumerate(labels)}
    rows = []
    for k, m in monomial_fields(3, algebra.weight(algebra.source), remove_euler=True):
        row = np.zeros(len(labels), dtype=np.int64)
        for i in range(6):
            if i != k:
                key = min(i, k), max(i, k), algebra.add(m, algebra.units[i])
                row[position[key]] = 1 if k < i else -1
        rows.append(row)
    _, pivots = reduced_rows(np.array(rows))
    assert len(pivots) == len(rows) == 33
    keep = [s for j, s in enumerate(syzygies) if j not in pivots]
    assert len(keep) + len(multiples) == 378
    return keep, multiples


def leading_blocks(ds, syzygies, multiples, point, digits, *, residual=None):
    """Necessary conditions for a nonzero leading homogeneous numerator after quotienting Euler freedom."""
    M, carries, fields = ordinary_columns(linear_combination(ds, point), syzygies, multiples)
    base = {}
    for col in M:
        project_row(residue(col), base)
    if residual is not None:
        # Clearing a simple pole can contribute a scalar multiple of the undivided residual.
        project_row(residue(residual), base)
    blocks = []
    for j, v in enumerate(digits.T):
        d = linear_combination(ds, v)
        cols = []
        for f, h in zip(fields, carries, strict=True):
            c = cross(d, f)
            if j == 0:
                accumulate(c, h)
            cols.append(remainder(c, base))
        blocks.append(cols)

    # The columns after the constant block multiply free first-digit coordinates.
    while True:
        pivots = {}
        for cols in blocks[1:]:
            for c in cols:
                project_row(residue(c), pivots)
        rs = [remainder(c, pivots) for c in blocks[0]]
        if not any(rs):
            break
        K = kernel(algebra.basis_matrix(rs))
        if not K.shape[1]:
            return []
        blocks = [[residue(linear_combination(cols, v)) for v in K.T] for cols in blocks]
    return blocks


def pole_slice(blocks, u, digits, quadrics):
    K = kernel(algebra.basis_matrix([linear_combination(cols, u) for cols in blocks]))
    if not K[0].any():
        return None
    j = np.flatnonzero(K[0])[0]
    v = K[:, j] * pow(int(K[0, j]), -1, P) % P
    K = np.delete(K, j, axis=1)
    K = np.column_stack((v, (K - v[:, None]*K[0]) % P))
    q = substitute(quadrics, K, P)
    return affine_space(digits @ K % P, q)


def leading_pole(ds, syzygies, multiples, point, digits, quadrics):
    blocks = leading_blocks(ds, syzygies, multiples, point, digits)
    if not blocks:
        return 'zero'
    if len(blocks[0]) == 1 and pole_slice(blocks, [1], digits, quadrics) is None:
        return 'inconsistent'
    return 'unresolved'


def pole_census(forms, ds):
    S, F = independent_columns()
    counts = {'zero': 0, 'inconsistent': 0, 'unresolved': 0}
    unresolved = []
    for point, changes, quadrics in rational_candidates(forms, dict(families())[(1,)]):
        why = leading_pole(ds, S, F, point, changes, quadrics)
        counts[why] += 1
        if why == 'unresolved':
            unresolved.append(tuple(int(v) for v in point[6:14]))
    expected = {(0, 1, t, 0, 0, 0, 0, 0) for t in range(5)}
    expected.update((0, 0, 1, 0, t, 0, 0, 0) for t in range(5))
    expected.update({(0, 1, 1, 1, 0, 0, 0, 0), (0, 1, 4, 2, 0, 0, 0, 0),
                     (0, 0, 1, 4, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0, 0, 0), (0, 0, 0, 0, 1, 0, 0, 0)})
    print('Leading-pole census:', counts, flush=True)
    assert counts == {'zero': 20, 'inconsistent': 105, 'unresolved': 15}
    assert set(unresolved) == expected


def ramified_neighborhood(ds, ns, a, direction, correction, unit, ranks):
    # Local arithmetic in Z_5[pi], pi^2=5*unit. The matrix is A+pi*B.
    S, F = ordinary_freedom()
    q = np.eye(36, dtype=np.int64)[a] + P*correction
    d, n = linear_combination(ds, q), field_sum(ns, q)
    dz, nz = linear_combination(ds, direction), field_sum(ns, direction)
    real = [cross(d, s) for s in S] + F
    odd = [cross(dz, s) for s in S] + [{} for _ in F]
    r = cross(d, n)
    accumulate(r, cross(dz, nz), P*unit)
    assert not residue(r)
    matrix = algebra.basis_matrix(real + odd + [r, linear_term(dz, nz, d, n)])
    A, B = np.split(matrix[:, :-2], 2, axis=1)
    target = matrix[:, -1] % P  # reduction of r(q+pi*z)/pi
    modulus = P**4
    for step, rank in enumerate(ranks):
        _, pivots = reduced_rows(np.column_stack((A, target)))
        assert len(pivots) == rank+1 and pivots[-1] == A.shape[1]
        if step == len(ranks)-1:
            assert rank == 378
            break
        keep = pivots[:-1]
        K = kernel(A)
        product = A @ K % modulus
        assert not (product % P).any()
        modulus //= P
        A, B = (np.column_stack((A[:, keep], B @ K)) % modulus,
                np.column_stack((B[:, keep], (product // P)*pow(unit, -1, modulus))) % modulus)
    print(f'Coordinate {a}: ranks {ranks}, final augmented rank 379.', flush=True)


def verify():
    forms, _ = denominator_model()
    ds, ns = integral_pairs()
    e = np.eye(36, dtype=np.int64)
    ramified_neighborhood(ds, ns, 6, e[2], 2*e[11]+2*e[13], 1, (279, 340, 378))
    ramified_neighborhood(ds, ns, 13, 2*e[5]+2*e[10]+e[17]+e[24]+e[31], 4*e[6], 2, (299, 363, 378))
    pole_census(forms, ds)


if __name__ == '__main__':
    verify()
