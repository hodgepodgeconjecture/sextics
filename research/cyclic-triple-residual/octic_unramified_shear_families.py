"""Test the eight Fermat residue families for unramified characteristic-zero lifts."""
from itertools import combinations_with_replacement, islice, product

import numpy as np
import sympy as sp

from octic_equations import ordinary_freedom
from octic_fermat_shears import INVARIANT, monomial_fields, necessary_equations
from octic_five_adic_model import P, denominator_model, kernel, polar_matrices, reduced_rows, second_digit, substitute
from octic_shared_shear_lifts import field_sum, integral_pairs, linear_combination, ordinary_columns, second_constraints
from octic_source_lift import algebra


def families():
    fields = monomial_fields(3, INVARIANT)
    gauge = {f: i+1 for i, f in enumerate(monomial_fields(3, INVARIANT, remove_euler=True))}
    for group in ((1,), (2,), (4,), (5,), (1, 4), (1, 5), (4, 5), (1, 4, 5)):
        active = [(i, m) for i, m in fields if i in group and (len(group) == 1 or all(m[k] == 0 for k in group))]
        basis = np.zeros((36, len(active)), dtype=np.int64)
        for j, (i, m) in enumerate(active):
            if (i, m) in gauge:
                basis[gauge[i, m], j] = 1
            else:
                # Remove the quadratic multiple of the Euler field with this last component.
                t = algebra.sub(m, algebra.units[5])
                for k in range(5):
                    basis[gauge[k, algebra.add(t, algebra.units[k])], j] = -1
        assert len(reduced_rows(basis)[1]) == len(active)
        yield group, basis


def geometric_first_digits(forms, basis):
    remaining = []
    polar = polar_matrices(forms, 36)

    def chart(B):
        n = B.shape[1]
        vals = substitute(forms, B, P**2)
        if n == 1:
            b = vals[:, 0]
            J = polar @ B[:, 0]
            if not (b % P).any() and not (kernel(J.T).T @ (b // P) % P).any():
                remaining.append(tuple(B[:, 0]))
            return
        pairs = list(combinations_with_replacement(range(n), 2))
        x = sp.symbols(f'x:{n}')
        linear = kernel(vals.T).T
        derivatives = (linear @ (polar @ B).reshape(len(forms), -1) % P).reshape(len(linear), 36, n)
        raw = linear @ vals
        assert not (raw % P).any()
        divided = raw // P % P
        system = []
        for deriv, rhs in zip(derivatives, divided, strict=True):
            system.append(([(int(j), int(k), int(deriv[j, k])) for j, k in zip(*np.nonzero(deriv))],
                           [(pairs[j], int(rhs[j])) for j in np.flatnonzero(rhs)]))
        equations = [sum(int(v)*x[i]*x[j] for (i, j), v in zip(pairs, r) if v) for r in reduced_rows(vals)[0]]
        for degree in range(3):
            equations.extend(necessary_equations(system, x, degree))
            gb = sp.groebner([f.subs(x[0], 1) for f in equations], *x[1:], modulus=P, order='grevlex')
            if list(gb) == [1]:
                return
            keep = [0, *[k for k in range(1, n) if gb.reduce(x[k]**8)[1] != 0]]
            if len(keep) < n:
                chart(B[:, keep])
                return
        raise AssertionError('The projective chart still has unresolved coordinates.')

    for j in range(basis.shape[1]):
        chart(basis[:, j:])
    return set(remaining)


def affine_space(change, rows):
    """Eliminate affine-linear consequences until one forces the homogenizer to vanish or none remains."""
    while True:
        n = change.shape[1]
        linear = kernel(rows[:, n:].T).T @ rows[:, :n] % P
        B = kernel(linear)
        if not B[0].any():
            return None
        if B.shape[1] == n:
            return change, rows
        j = np.flatnonzero(B[0])[0]
        v = B[:, j] * pow(int(B[0, j]), -1, P) % P
        B = np.delete(B, j, axis=1)
        B = np.column_stack((v, (B - v[:, None]*B[0]) % P))
        rows = substitute(rows, B, P)
        change = change @ B % P


def rational_points(n):
    for j in range(n):
        for tail in product(range(P), repeat=n-j-1):
            yield [0]*j + [1, *tail]


def rational_candidates(forms, basis):
    n = basis.shape[1]
    restricted = substitute(forms, basis, P)
    i, j = np.triu_indices(n)
    points = rational_points(n)
    tested = special = first = ordinary = 0
    while batch := list(islice(points, 1024)):
        tested += len(batch)
        v = np.array(batch, dtype=np.int64).T
        candidates = ~(restricted @ (v[i]*v[j]) % P).any(axis=0)
        for q in (basis @ v[:, candidates]).T:
            special += 1
            digits = second_digit(forms, q)
            if digits is None:
                continue
            first += 1
            space = affine_space(*digits)
            if space is None:
                continue
            ordinary += 1
            yield q, *space
    assert (tested, special, first, ordinary) == (97656, 2031, 301, 140)
    print(f'X1 over F5: {tested} points, {special} modulo five, {first} through 25, '
          f'{ordinary} after the affine-linear test.', flush=True)


def rational_family(forms, basis):
    ds, ns = integral_pairs()
    syzygies, multiples = ordinary_freedom()
    for q, _, _ in rational_candidates(forms, basis):
        base_d, base_n = linear_combination(ds, q), field_sum(ns, q)
        M, carries, freedoms = ordinary_columns(base_d, syzygies, multiples)
        # With q changing by a multiple of five, the half-order first direction is zero.
        zero = np.zeros((36, 0), dtype=np.int64)
        constraints = second_constraints(forms, q, zero, ds, ns, base_d, base_n,
                                          syzygies, M, carries, freedoms)
        assert constraints.shape == (1, 1) and constraints[0, 0] == 1
    print('All 140 joint integral numerator tests are obstructed.', flush=True)


def verify():
    forms, _ = denominator_model()
    spaces = dict(families())
    units = np.eye(36, dtype=np.int64)
    expected = {(2,): [], (4,): [28], (5,): [], (1, 4): [6],
                (1, 5): [6], (4, 5): [], (1, 4, 5): [6]}
    for group, indices in expected.items():
        result = geometric_first_digits(forms, spaces[group])
        assert result == {tuple(units[i]) for i in indices}
        print(f'{group}: residue coordinates through 25: {indices}.', flush=True)
    for a in (6, 28):
        digits = second_digit(forms, units[a])
        assert digits is not None and affine_space(*digits) is None
    rational_family(forms, spaces[(1,)])


if __name__ == '__main__':
    verify()
