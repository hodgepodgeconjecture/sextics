"""Uniform dyadic obstructions over the residue [1:1:0:0] on support 12345."""
from math import prod

import numpy as np
import sympy as sp

from octic_five_component_residues import (
    CENTERS, INFINITY, N, PAIRS, cancel, coefficient_planes, divided_layers,
    full_quadrics, geometric_cover, geometric_test, half_model, integral_basis,
    lattice_change, leading_system, linear_kernel, monomial_fields, monomials,
    multiply_quadrics, normal_degree, numerator_matrix, ordinary_rows_on_basis,
    pullback, quadratic_and_cubic, quartic_blocks, quartic_jets, restrict, span,
    substitute, unpack, weighted_initials,
)
from octic_quartic_jets import rescale, shear

# Normal indices plus four center coordinates.
G = [6, 7, 19, 20]
DIRECTIONS = [[4], [13, 30, 33]]


def affine_ideal(blocks, size):
    variables = sp.symbols('x:' + str(size-1))
    params = (1, *variables)
    equations = set()
    for rows, terms in blocks:
        values = [prod(params[i] for i in t) for t in terms]
        equations.update(sum(values[j] for j in np.flatnonzero(r)) for r in rows)
    return sp.groebner(equations, *variables, sp.Symbol('w'), modulus=2), params


def vanishes(ideal, expr):
    value = ideal.reduce(sp.sympify(expr))[1]
    for _ in range(4):
        if value == 0:
            return
        value = ideal.reduce(sp.expand(value**2))[1]
    assert value == 0, (expr, value)


def jet_tests(blocks, basis, small):
    linear, (rest, pure, square) = blocks
    second = (rest[:, len(pure):], square) if small else (rest, pure+square)
    return [pullback(*linear, basis), pullback(*second, basis)]


def point_layers(q, half, first, second):
    infinity = quartic_jets(second, N, INFINITY, 2, order=0)
    infinity = span(infinity[:, infinity.shape[1]//2:])
    embedding = np.zeros((N, 32), int)
    embedding[[0, 1], 0] = 1
    embedding[4:, 1:] = np.eye(31, dtype=int)
    weights = normal_degree(PAIRS, 4)
    for stage, sources in enumerate((first, second), 1):
        blocks = quartic_blocks(sources, stage)
        for small in (True, False):
            if stage == 1:
                initial = unpack(weighted_initials(coefficient_planes(q, 12), weights,
                                                   4 if small else 2), len(PAIRS))
            else:
                initial = leading_system(half[:2], weights, not small)
            for leaf, _ in geometric_cover(substitute(initial, embedding, 2), 32, nonzero=(0,)):
                basis = embedding @ leaf % 2
                assert basis[0, 0] and not basis[0, 1:].any()
                tests = [pullback(initial, PAIRS, basis), *jet_tests(blocks, basis, small)]
                if stage == 1 and small:
                    assert not basis[[i for i in range(4, N) if i not in INFINITY]].any()
                    tests.append(pullback(infinity, monomials(len(INFINITY), 4), basis[list(INFINITY)]))
                gb, p = affine_ideal(tests, basis.shape[1])
                z = [sum(p[i] for i in np.flatnonzero(r)) for r in basis[4:]]
                expected = [0]*31
                expected[0] = z[0]
                if stage == 1 and not small:
                    expected[22] = expected[23] = 1
                    expected[26] = expected[28] = z[26]
                    expected[29] = z[29]
                    vanishes(gb, z[0]*(z[26]+z[29]))
                if stage == 2:
                    expected[9] = expected[26] = expected[29] = z[9]
                    for j in G:
                        expected[j-4] = int(not small)
                for val, want in zip(z, expected, strict=True):
                    vanishes(gb, val-want)


def ordinary_half(change, second):
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)[1:]
    matrix = ordinary_rows_on_basis(fields, change)
    linear = matrix[:, :N*129].reshape(-1, N, 129)
    pivots = [39, 117]
    for p, cols in zip(pivots, ([39,54,67,76,83,90,111,120], [117,126]), strict=True):
        linear[:, :, p] = linear[:, :, cols].sum(axis=2) % 16384
    weights = np.r_[np.repeat(np.arange(N) >= 4, 129), normal_degree(PAIRS, 4)]
    weights[:N*129] += np.tile(~np.isin(np.arange(129), pivots), N)
    initial = unpack(weighted_initials(coefficient_planes(matrix, 14), weights, 2), len(weights))
    for equal in (False, True):
        chart = np.zeros((N, 3), int)
        chart[[0, 1, 26, 27], 0] = 1
        if equal:
            chart[4, 1] = 1
            chart[[30, 32, 33], 2] = 1
        else:
            chart[[30, 32], 1] = 1
            chart[33, 2] = 1
        linear, quad = numerator_matrix(initial, chart)
        terms = monomials(3, 2)
        rows = np.zeros((len(initial), len(terms), 130), np.uint8)
        rows[:, :3, :129] = linear.transpose(0, 2, 1)
        rows[:, :, -1] = quad
        while True:
            constants = cancel(rows[:, 1:].reshape(len(rows), -1), rows[:, 0])
            kernel = linear_kernel(constants).astype(np.uint8)
            if kernel.shape[0] == kernel.shape[1]:
                break
            rows = rows @ kernel % 2
        assert rows.shape[2] == 1
        gb, (_, x, y) = affine_ideal([(span(rows[:, :, 0]), terms)], 3)
        vanishes(gb, x)
        if equal:
            vanishes(gb, y)
    sources = [(shear(f, t, 0, (1,), 2), t) for f, t in second]
    terms = monomials(2, 4)
    jet = quartic_jets(sources, N, (0, 33), 2, order=0)
    gb, (_, w) = affine_ideal([(span(jet[:, len(terms):]), terms)], 2)
    vanishes(gb, w)


def small_displacement(q):
    change = np.eye(N, dtype=int)
    change[1, 0] = 1
    q = substitute(q, change, 16384)
    triples = monomials(N, 3)
    index = {t:i for i, t in enumerate(triples)}
    cubics = []
    for i in range(N):
        cubics.extend(coefficient_planes(multiply_quadrics(q, i, pairs=PAIRS, index=index), 12))
    graph = {0:-1, 1:0, 2:1, 3:2, 4:3}
    for a, b in ((1, 4), (1, 3), (2, 5)):
        eq = []
        for raw, terms in ((coefficient_planes(q, 12), PAIRS), (cubics, triples)):
            initial = weighted_initials(raw, a*normal_degree(terms, 1), b)
            eq.extend(restrict(initial, terms, graph))
        geometric_test(eq, 4, {3}, power=3)


def disk_test(forms, integral_center):
    sources = quadratic_and_cubic(forms, 2, 8, 4, n=N)
    blocks = quartic_blocks(sources, 2)
    for small in (True, False):
        basis = np.zeros((N, 6), int)
        basis[:4, :4] = np.eye(4, dtype=int)
        if not small:
            basis[G, 0] = 1
        for j, inds in enumerate(DIRECTIONS, 4):
            basis[inds, j] = 1
        gb, (_, b, c, d, x, y) = affine_ideal(jet_tests(blocks, basis, small), 6)
        vanishes(gb, y)
        if integral_center:
            vanishes(gb, x)
        else:
            vanishes(gb, x*c)
            vanishes(gb, x*d)
    fourth = shear(rescale(forms, CENTERS, 4, 16, n=N), PAIRS, 0, G, 4)
    sources = quadratic_and_cubic(fourth, 4, 8, 4, n=N)
    ids = CENTERS if integral_center else (*CENTERS, 4)
    jet = quartic_jets(sources, N, ids, 4, order=0)
    terms = monomials(len(ids), 4)
    gb, _ = affine_ideal([(span(jet[:, len(terms):]), terms)], len(ids))
    assert list(gb) == [1]


def verify():
    rows, _ = full_quadrics()
    change, order = lattice_change()
    change = change[:, order]
    assert np.flatnonzero(change[1]).tolist() == [5]
    change = np.delete(np.delete(change, 5, axis=1), 1, axis=0)
    q = integral_basis(substitute(integral_basis(rows, 500, 40), change, 2**40), 40, 14)
    digits = np.stack([(q >> j) % 2 for j in range(14)]).astype(np.uint8)
    half = half_model(digits)
    first, second = [quadratic_and_cubic(model, e, 8, 4, n=N)
                     for e, model in ((1, digits), (2, half))]
    point_layers(q, half, first, second)
    ordinary_half(change, second)
    small_displacement(q)
    print('Verified both initial directions and the moving-center cubic.', flush=True)

    # First allow arbitrary half-integral center corrections in the translated chart.
    translated = shear(half, PAIRS, 0, (1,), 2)
    weights = np.array([sum(i in (1, 2, 3) for i in t) for t in PAIRS])
    scaled = np.zeros_like(translated)
    for w in np.unique(weights):
        scaled[w:, :, weights == w] = translated[:len(translated)-w, :, weights == w]
    disk_test(divided_layers(scaled, 2, 6)[0], False)

    # Integral center corrections can instead be introduced before the first division.
    center = np.eye(N, dtype=int)
    center[1, 0] = 1
    center[1, 1] = center[2, 2] = center[3, 3] = 2
    q = integral_basis(substitute(q, center, 16384), 14, 9)
    digits = np.stack([(q >> i) % 2 for i in range(9)]).astype(np.uint8)
    translated = shear(rescale(digits, CENTERS, 2, 14, n=N), PAIRS, 0, (26, 27), 2)
    disk_test(divided_layers(translated, 2, 6)[0], True)
    print('Verified the half-integral disk restrictions and integral disk exclusion.')


if __name__ == '__main__':
    verify()
