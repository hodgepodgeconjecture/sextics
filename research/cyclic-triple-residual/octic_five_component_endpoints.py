"""Test all dyadic normal orders on the finite five-component section."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import sympy as sp

from octic_1345_boundary_numerator import ordinary_rows_on_basis
from octic_dyadic_model import binary_echelon, linear_kernel, solve_linear
from octic_equations import monomial_fields
from octic_five_component_initials import (
    PAIRS, TRIPLES, PRECISION, chart, coefficient_planes, denominator_rows, weighted_initials,
)


def insert(pivots, bits):
    while bits:
        col = bits.bit_length()-1
        if col not in pivots:
            pivots[col] = bits
            return
        bits ^= pivots[col]


def restrict(initials, terms, graph):
    """Evaluate in characteristic two. In graph, -1 denotes the constant one."""
    active = 0
    images = {}
    for col, term in enumerate(terms):
        if all(i in graph for i in term):
            active |= 1 << col
            images[col] = tuple(sorted(graph[i] for i in term if graph[i] >= 0))
    pivots = {}
    for row in initials:
        insert(pivots, row & active)
    equations = []
    for row in pivots.values():
        polynomial = set()
        while row:
            bit = row & -row
            polynomial.symmetric_difference_update([images[bit.bit_length()-1]])
            row ^= bit
        equations.append(polynomial)
    return equations


def geometric_test(rows, n, vanish, empty=False, power=2):
    """Eliminate linear equations first, then check unit or coordinate-power membership."""
    linear = [r for r in rows if all(len(m) <= 1 for m in r)]
    keys = [(i,) for i in range(n)] + [()]
    matrix = np.array([[m in row for m in keys] for row in linear], int).reshape(-1, n+1)
    echelon, pivots = binary_echelon(matrix)
    if n in pivots:
        assert empty
        return
    free = [i for i in range(n) if i not in pivots]
    symbols = sp.symbols('u:'+str(len(free)))
    values = dict(zip(free, symbols))
    for j, row in zip(pivots, echelon):
        values[j] = sum((values[i] for i in free if row[i]), int(row[-1]))
    if not free:
        inconsistent = any(sum(sp.prod(values[i] for i in m) for m in r) % 2 for r in rows)
        assert bool(inconsistent) == empty
        assert empty or all(not values[i] for i in vanish)
        return
    equations = {sp.Poly(sum(sp.prod(values[i] for i in m) for m in row),
                         *symbols, modulus=2).as_expr() for row in rows}
    basis = sp.groebner(equations-{0}, *symbols, modulus=2)
    if empty:
        assert list(basis) == [1]
    else:
        assert all(basis.reduce(sp.sympify(values[i])**power)[1] == 0 for i in vanish)


def verify_denominators(section, change, *, blocks=None):
    if blocks is None:
        blocks = denominator_rows(section, change)
    tests = [Fraction(1,5), Fraction(1,3), Fraction(2,5), Fraction(1,2),
             Fraction(3,5), Fraction(2,3), Fraction(3,4), Fraction(1)]
    for order in tests:
        a, b = order.numerator, order.denominator
        data = []
        for rows, terms in zip(blocks, (PAIRS, TRIPLES)):
            weights = np.array([a*sum(i >= 3 for i in m) for m in terms])
            initials = list(weighted_initials(rows, weights, b))
            assert len(initials) == len(rows)
            data.append((initials, terms))

        def equations(graph):
            return [eq for rows, terms in data for eq in restrict(rows, terms, graph)]

        if 2*a <= b:
            # The previously proved endpoint cones, with the deleted z1 omitted.
            first = {0:-1, 3:0, 13:1, 32:1}
            if 2*a == b:
                first[25] = -1
            geometric_test(equations(first), 2, [0,1] if 2*a == b else [0])
            geometric_test(equations({2:-1, 3:0, 29:1}), 2, [0])
        if 2*a < b:
            # If both center displacements have valuation >= order, they
            # too can be scaled. Their leading digits are independent.
            moving = []
            for rows, terms in zip(blocks, (PAIRS, TRIPLES)):
                weights = np.array([a*sum(i != 0 for i in m) for m in terms])
                initials = weighted_initials(rows, weights, b)
                moving.extend(restrict(initials, terms, {0:-1, 1:0, 2:1, 13:2, 32:2}))
            geometric_test(moving, 3, [2], power=3)
        if 2*a > b:
            graph = {2:-1, **{3+i:i for i in range(31)}}
            geometric_test(equations(graph), 31, set(range(31))-{22,26}, empty=a==b)
        print('Denominator initial equations verified at weight', order, flush=True)


def numerator_initials(rows, a, b, boost=None):
    k = 129
    linear, quad = rows[:, :34*k].reshape(-1, 34, k), rows[:, 34*k:]
    weights = np.r_[np.repeat(np.arange(34) >= 3, k), (np.array(PAIRS) >= 3).sum(axis=1)]*a
    if boost is not None:
        # An invertible change of the projective numerator over the local field.
        kernel = boost
        pivots = binary_echelon(kernel.T)[1]
        rest = [i for i in range(k) if i not in pivots]
        change = np.column_stack((kernel, np.eye(k, dtype=int)[:, rest]))
        assert len(binary_echelon(change)[1]) == k
        linear = linear @ change
        weights[:34*k] += np.tile(np.r_[np.zeros(len(pivots),int), np.full(len(rest),a)],34)
    matrix = np.column_stack((linear.reshape(len(rows), -1), quad)) % (2**PRECISION)
    initials = list(weighted_initials(coefficient_planes(matrix, PRECISION), weights, b))
    assert len(initials) == 1232
    width = matrix.shape[1]
    packed = np.array([np.frombuffer(row.to_bytes((width+7)//8,'little'), np.uint8)
                       for row in initials])
    return np.unpackbits(packed, axis=1, bitorder='little')[:, :width]


def pencil(initials, ones, variable=()):
    """Three coefficient matrices of the polynomial pencil in the remaining slope."""
    result = np.zeros((len(initials), 3, 130), np.uint8)
    linear = initials[:, :34*129].reshape(-1, 34, 129)
    for d, indices in enumerate([ones, variable]):
        if indices:
            result[:,d,:129] = linear[:,list(indices)].sum(axis=1) % 2
    active = set(ones) | set(variable)
    for col,(i,j) in enumerate(PAIRS):
        if i in active and j in active:
            result[:,int(i in variable)+int(j in variable),-1] ^= initials[:,34*129+col]
    return result


def assert_module_contains(matrix, power, multiples):
    pivots = {}
    packed = np.packbits(matrix.reshape(len(matrix), -1), axis=1, bitorder='little')
    width = matrix.shape[-1]
    for row in packed:
        for d in range(multiples+1):
            insert(pivots, int.from_bytes(row, 'little') << (width*d))
    for j in range(width):
        row = 1 << (width*power+j)
        while row and (i := row.bit_length()-1) in pivots:
            row ^= pivots[i]
        assert row == 0


def check_moving_pole(unweighted, poles):
    # The two normalized center displacements move at order m<h.
    # Cancel the constant coefficient of every numerator column before
    # reducing the terms of order m.
    constant = pencil(unweighted, {0})[:,0]
    linear = unweighted[:,:34*129].reshape(-1,34,129)
    slopes = [linear[:,j] @ poles[:-1] % 2 for j in (1,2)]
    echelon, pivots = binary_echelon(np.column_stack((constant, *slopes)))
    rank = sum(j < 130 for j in pivots)
    tangent = echelon[rank:len(pivots),130:].reshape(-1,2,5)
    assert linear_kernel(tangent[:,0]).shape == (5,3)
    common = linear_kernel(tangent.reshape(-1,5))
    assert common.shape == (5,1)
    vector = poles[:-1] @ common % 2
    assert np.flatnonzero(vector.ravel()).tolist() == [97,110,115,124]
    # The pole already extends across the first normal term on the binary
    # graph. Compute the correction before passing to mixed orders.
    pole = vector[:,0]
    assert not (linear[:,:3] @ pole % 2).any()
    normal = linear[:,13] + linear[:,32]
    correction = solve_linear(linear[:,0], normal @ pole)
    assert correction is not None
    assert not ((linear[:,0] @ correction[0] + normal @ pole) % 2).any()
    pivot, = binary_echelon(common.T)[1]
    # On c=1 the remaining variable is b/c. Split off the constant kernel.
    rest = [i for i in range(5) if i != pivot]
    assert_module_contains(tangent[:,[1,0]][:,:,rest], 0, 1)


def verify_numerator(change):
    fields = [f for i,f in enumerate(monomial_fields(3,(0,0,0),remove_euler=True),1)
              if i not in (1,3)]
    rows = ordinary_rows_on_basis(fields, change)
    assert rows.shape == (1234,4981)
    small = numerator_initials(rows, 1, 4)
    assert_module_contains(pencil(small, {2,29}), 0, 0)
    poles = linear_kernel(pencil(small, {0,13,32})[:,0])
    assert poles.shape == (130,5) and not poles[-1].any()

    half = numerator_initials(rows, 1, 2)
    assert_module_contains(pencil(half, {2}, {29}), 1, 1)
    unweighted = numerator_initials(rows, 0, 1)
    check_moving_pole(unweighted, poles)
    kernel = linear_kernel(pencil(unweighted, {0})[:,0,:129])
    assert kernel.shape == (129,7)
    half_p = numerator_initials(rows, 1, 2, boost=kernel)
    assert_module_contains(pencil(half_p, {0,25}), 0, 0)

    middle = numerator_initials(rows, 3, 5)
    for fixed, variable in [(25,29),(29,25)]:
        assert_module_contains(pencil(middle, {2,fixed}, {variable}), 0, 0)
    print('Q excluded. At P, 0 < m < h < 1/2. Pole dimensions on the two center charts are 1 and 3.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('section', type=Path)
    args = parser.parse_args()
    change = chart()
    verify_denominators(json.loads(args.section.read_text()), change)
    verify_numerator(change)
