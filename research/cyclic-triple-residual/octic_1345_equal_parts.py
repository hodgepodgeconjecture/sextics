"""Test equal tangential quadratics among Y components on octic support 1345."""
import argparse

import numpy as np

from octic_1345_difference_fibers import graded_dimensions
from octic_component_support import independent_equations, integral_basis
from octic_dyadic_model import substitute
from small_denominator_bound import echelon, sub, units


def verify(label, through):
    components = tuple(map(int, label))
    fields, rows = independent_equations((1, 3, 4, 5))
    basis = integral_basis(rows, 50, 1, prime=101)
    groups = {}
    inclusion = np.zeros((31, 31), dtype=np.int64)
    inclusion[0, 0] = 1
    for j, (i, m) in enumerate(fields, 1):
        key = (i, m)
        if i in components and m[i]:
            key = ('shared', sub(m, units[i]))
        inclusion[j, groups.setdefault(key, len(groups)+1)] = 1
    n = len(groups)+1
    quadrics = substitute(basis, inclusion[:, :n], 101)
    assert len(echelon(quadrics, prime=101)[1]) == len(quadrics) == 63
    dims = graded_dimensions(quadrics, n, through)
    if label == '345':
        assert n == 23 and dims == [851, 0][:through-2]
    else:
        assert n == 27 and dims == [1953, 5544, 0][:through-2]
    return dims


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('components', choices=['345', '34', '35', '45'], default='345', nargs='?')
    parser.add_argument('--through', type=int, choices=range(3, 7), default=5)
    args = parser.parse_args()
    verify(args.components, args.through)
