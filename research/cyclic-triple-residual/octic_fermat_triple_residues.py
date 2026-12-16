"""Exclude all quadratic multiples of the Fermat triple denominators at unramified places above five."""
from itertools import combinations

import numpy as np

from low_degree_corrections import monomial_fields
from octic_five_adic_model import denominator_model
from octic_source_lift import algebra
from octic_unramified_shear_families import geometric_first_digits


def diagonal_indices():
    quadrics = [m for m in algebra.monomials(2) if algebra.weight(m) == (0, 0, 0)]
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    index = {field: j+1 for j, field in enumerate(fields)}
    return np.array([[index[i, algebra.add(m, algebra.units[i])] for m in quadrics]
                     for i in range(5)])


def verify():
    forms, _ = denominator_model(keep=3)
    indices = diagonal_indices()
    assert indices.shape == (5, 4)
    checked = 0
    for group in combinations(range(5), 3):
        if (0 in group) == (3 in group):
            continue
        basis = np.zeros((36, 4), dtype=np.int64)
        basis[indices[list(group)], np.arange(4)] = 1
        assert not geometric_first_digits(forms, basis)
        checked += 1
    assert checked == 6
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    x0 = [j+1 for j, (i, _) in enumerate(fields) if i == 0]
    assert not geometric_first_digits(forms, np.eye(36, dtype=np.int64)[:, x0])
    print('Six projective triple families and the X0 component are empty through 25 over unramified extensions.')


if __name__ == '__main__':
    verify()
