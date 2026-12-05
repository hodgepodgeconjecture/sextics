"""Exclude integral shared numerators above both index-two shear endpoints."""
from itertools import combinations_with_replacement

import numpy as np

from octic_cover_coefficient import linear_combination
from octic_equations import accumulate, coefficients, cross, ordinary_freedom
from octic_fermat_shears import field, project_row
from octic_five_adic_model import P, denominator_model, kernel, polar_matrices, reduced_rows, substitute
from low_degree_corrections import monomial_fields
from octic_source_lift import algebra, load_lift


def residue(col):
    return {m: int(c) % P for m, c in col.items() if c % P}


def remainder(col, pivots):
    """Reduce an ordinary coefficient column against a fixed column space."""
    pending = residue(col)
    free = {}
    while pending:
        m = max(pending)
        c = pending[m]
        if m not in pivots:
            free[m] = pending.pop(m)
        else:
            for n, v in pivots[m]:
                t = (pending.get(n, 0) - c*v) % P
                if t:
                    pending[n] = t
                else:
                    pending.pop(n, None)
    return free


def field_sum(fields, v):
    return [linear_combination([k[i] for k in fields], v) for i in range(6)]


def integral_pairs():
    d, n, _ = load_lift()
    ds = [{m: 7*v for m, v in coefficients(d).items()}]
    five_n = [coefficients(5*f) for f in n]
    monomial = (0, 0, 0, 2, 0, 2)
    accumulate(five_n[0], algebra.shifted(algebra.gradient[4], monomial), 12348)
    accumulate(five_n[4], algebra.shifted(algebra.gradient[0], monomial), -12348)
    assert all(v % P == 0 for comp in five_n for v in comp.values())
    ns = [[{m: v//P for m, v in comp.items() if v} for comp in five_n]]
    for i, m in monomial_fields(3, (0, 0, 0), remove_euler=True):
        ds.append(algebra.shifted(algebra.gradient[i], m))
        ns.append(field({i: {algebra.add(algebra.source, m): 1}}))
    for den, num in zip(ds, ns, strict=True):
        identity = algebra.shifted(den, algebra.source, -1)
        for i, comp in enumerate(num):
            for m, v in comp.items():
                accumulate(identity, algebra.shifted(algebra.gradient[i], m), v)
        assert not any(identity.values())
    return ds, ns


def linear_term(d, n, base_d, base_n):
    col = cross(base_d, n)
    accumulate(col, cross(d, base_n))
    return col


def numerator_constraints(rows, count, degree):
    terms = list(combinations_with_replacement(range(count), degree))
    index = {m: j for j, m in enumerate(terms)}
    pivots = {}
    for s in combinations_with_replacement(range(count), degree-1):
        shifts = [index[tuple(sorted((*s, i)))] for i in range(count)]
        for r in rows:
            project_row({(j, shifts[i]): v for (j, i), v in r.items()}, pivots)
    equations = [r for (j, _), r in pivots.items() if j == -1]
    mat = np.zeros((len(equations), len(terms)), dtype=np.int64)
    for i, r in enumerate(equations):
        for (_, j), v in r:
            mat[i, j] = v
    return mat


def ordinary(col):
    return {('ordinary', m): v for m, v in col.items()}


def together(col, q):
    out = ordinary(col)
    out.update({('quadric', j): int(v) for j, v in enumerate(q) if v})
    return out


def ordinary_columns(base_d, syzygies, multiples):
    M = [cross(base_d, s) for s in syzygies] + multiples
    matrix = algebra.basis_matrix(M)
    K = kernel(matrix)
    product = matrix @ K
    assert not (product % P).any()
    keys = sorted(set().union(*M))
    carries = [dict(zip(keys, c)) for c in (product // P % P).T]
    freedoms = [[residue(f) for f in field_sum(syzygies, v[:len(syzygies)])] for v in K.T]
    return M, carries, freedoms


def second_constraints(forms, q, L, ds, ns, base_d, base_n, syzygies, M, carries, freedoms):
    J = polar_matrices(forms, 36) @ q
    # Project the second digit against all nuisance columns, including arbitrary
    # second denominator corrections and products with residual numerator freedoms.
    pivots = {}
    for col in [*M, *carries]:
        project_row(residue(ordinary(col)), pivots)
    for i, (d, n) in enumerate(zip(ds, ns, strict=True)):
        project_row(residue(together(linear_term(d, n, base_d, base_n), J[:, i])), pivots)
        for f in freedoms:
            project_row(residue(ordinary(cross(d, f))), pivots)
    zds = [linear_combination(ds, v) for v in L.T]
    zns = [field_sum(ns, v) for v in L.T]
    for d in zds:
        for s in syzygies:
            project_row(residue(ordinary(cross(d, s))), pivots)
    base = cross(base_d, base_n)
    value = substitute(forms, q[:, None], P**2)[:, 0]
    assert all(v % P == 0 for v in base.values()) and not (value % P).any()
    cols = [remainder(together({m: v//P for m, v in base.items()}, value//P), pivots)]
    quadratic = substitute(forms, L, P)
    for t, (i, j) in enumerate(combinations_with_replacement(range(L.shape[1]), 2)):
        c = cross(zds[i], zns[j])
        if i != j:
            accumulate(c, cross(zds[j], zns[i]))
        cols.append(remainder(together(c, quadratic[:, t]), pivots))
    second, _ = reduced_rows(algebra.basis_matrix(cols))
    return second


def verify_endpoint(forms, a, ds, ns):
    q = np.eye(36, dtype=np.int64)[a]
    J = polar_matrices(forms, 36) @ q
    L = kernel(np.vstack((J, q)))
    syzygies, multiples = ordinary_freedom()
    M, carries, freedoms = ordinary_columns(ds[a], syzygies, multiples)
    first_base = {}
    for col in M:
        project_row(residue(col), first_base)

    def first_rows(basis):
        rows = {}
        for i, v in enumerate(basis.T):
            d, n = linear_combination(ds, v), field_sum(ns, v)
            cols = [linear_term(d, n, ds[a], ns[a]), *[cross(d, k) for k in freedoms]]
            for j, col in enumerate(cols, start=-1):
                for m, coeff in remainder(col, first_base).items():
                    rows.setdefault(m, {})[j, i] = coeff
        return list(rows.values())

    initial = L.shape[1]
    first = first_rows(L)
    linear = numerator_constraints(first, initial, 1)
    if len(linear):
        L = L @ kernel(linear) % P
        first = first_rows(L)
    k = L.shape[1]
    first_quadrics = numerator_constraints(first, k, 2)

    second = second_constraints(forms, q, L, ds, ns, ds[a], ns[a], syzygies, M, carries, freedoms)
    joint, _ = reduced_rows(np.vstack((second, np.pad(first_quadrics, ((0, 0), (1, 0))))))
    assert len(joint) and joint[0, 0] == 1 and not joint[0, 1:].any()
    return initial, k, len(freedoms), len(first_quadrics), len(second), len(joint)


def verify():
    forms, shear = denominator_model()
    ds, ns = integral_pairs()
    for a, expected in ((shear[0], (19, 14, 132, 0, 19, 19)),
                        (shear[2], (25, 25, 112, 17, 106, 107))):
        result = verify_endpoint(forms, a, ds, ns)
        print(f'Coordinate {a}: {result}; constant 1 in the joint row space.', flush=True)
        assert result == expected


if __name__ == '__main__':
    verify()
