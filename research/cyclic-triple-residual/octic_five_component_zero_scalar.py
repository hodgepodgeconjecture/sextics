"""Exclude the entire t=0 proper five-component octic chart, over C."""
from itertools import combinations_with_replacement

import numpy as np

from octic_equations import load_lift, monomial_fields, ordinary_blocks, ordinary_equations
from octic_five_component_residues import (
    CENTERS, INFINITY, N, PAIRS, SHIFT, cancel, coefficient_planes, divided_layers,
    geometric_cover, half_model, integral_basis, lattice_change, leading_system,
    monomials, normal_degree, pullback, quadratic_and_cubic, quartic_jets, span,
    substitute, unpack, weighted_initials,
)
from octic_five_component_unit_center import affine_ideal, vanishes
from octic_quartic_jets import rescale, shear

A = (1, 0, 0, 0)
C = (0, 0, 1, 0)
AC = (1, 0, 1, 0)
P = (1, 1, 0, 0)


def zero_model():
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)[1:]
    ds, ns, koszul, multiples = ordinary_blocks(fields, *load_lift()[:2])
    rows, rank = ordinary_equations((ds[1:], ns[1:], koszul, multiples))
    assert (len(rows), rank) == (66, 1413)
    change, order = lattice_change()
    change = change[:, order]
    assert np.flatnonzero(change[0]).tolist() == [4]
    assert np.flatnonzero(change[1]).tolist() == [5]
    change = np.delete(change[2:], 5, axis=1)
    change[:, 4] = 0  # fix t=0, reserving its slot to preserve the normal labels
    return integral_basis(substitute(integral_basis(rows, 500, 40), change, 2**40), 40, 14)


def quartic_constraints(sources, e):
    pure = monomials(4, 4)
    mixed = [t + (i,) for t in monomials(4, 3) for i in range(4, N)]
    square = [t + u for t in monomials(4, 2)
              for u in combinations_with_replacement(range(4, N), 2)]
    jets = quartic_jets(sources, N, CENTERS, e).astype(np.uint8)
    p = len(pure)
    if e == 1:
        assert not jets[:, p:2*p].any()
    # Coefficient carries between binary digits are e places apart.
    # At e=1 the canceled pure binary entries already vanish individually.
    rows = cancel(jets[:, p:2*p], np.column_stack((jets[:, :p], jets[:, 2*p:])))
    mixed_rows = rows[:, p:p+len(mixed)]
    projected = cancel(mixed_rows, np.column_stack((rows[:, :p], rows[:, p+len(mixed):])))
    return (mixed_rows, mixed), (projected, pure, square)


def quadratic_constraints(model, e, small, q):
    degree = normal_degree(PAIRS, 4)
    if e == 1:
        return unpack(weighted_initials(coefficient_planes(q, 12), degree,
                                        4 if small else 2), len(PAIRS))
    rows = cancel(model[0][:, degree == 0], np.column_stack((model[0], model[1])))
    return leading_system(np.stack(np.hsplit(rows, 2)), degree, not small)


def test_center(initial, blocks, center, e, small, infinity):
    ids = list(INFINITY) if e == 1 and small else list(range(4, N))
    ids.remove(4)  # scalar normal is identically zero
    embedding = np.zeros((N, 1 + len(ids)), dtype=int)
    embedding[:4, 0] = center
    embedding[ids, 1:] = np.eye(len(ids), dtype=int)
    linear, (rest, pure, square) = blocks
    for leaf, _ in geometric_cover(substitute(initial, embedding, 2), len(ids)+1, nonzero=(0,)):
        basis = embedding @ leaf % 2
        assert np.array_equal(basis[center.index(1)], np.eye(len(leaf.T), dtype=int)[0])
        tests = [pullback(initial, PAIRS, basis), pullback(*linear, basis)]
        tests.append(pullback(rest[:, len(pure):], square, basis) if small else
                     pullback(rest, pure + square, basis))
        if e == 1 and small:
            tests.append(pullback(infinity, monomials(len(INFINITY), 4), basis[list(INFINITY)]))
        gb, params = affine_ideal(tests, basis.shape[1])
        if list(gb) == [1]:
            continue
        assert e != 4 or small
        z = [sum(params[i] for i in np.flatnonzero(r)) for r in basis[4:]]
        expected = [0]*len(z)
        if e == 1 and not small:
            for i, c in zip(SHIFT, center, strict=True):
                expected[i] = c
        if e == 2 and not small:
            expected[2] = expected[15] = 1
            expected[3] = expected[16] = center[1]
        if e == 4 and center == A:
            expected[4] = expected[17] = z[4]
        for val, target in zip(z, expected, strict=True):
            vanishes(gb, val - target)


def eighth_model(quarter):
    degree = normal_degree(PAIRS, 4)
    digits = np.zeros((22, *quarter.shape[1:]), dtype=np.uint8)
    assert 2*len(quarter) >= len(digits)
    for i, row in enumerate(quarter):
        for w in range(3):
            j = 2*i+w
            if j < len(digits):
                digits[j][:, degree == w] = row[:, degree == w]
    return divided_layers(digits, 8, 12)[0]


def verify():
    q = zero_model()
    digits = np.stack([(q >> i) % 2 for i in range(14)]).astype(np.uint8)
    half = half_model(digits)
    quarter = rescale(half, CENTERS, 4, min(2*len(half)-1, 18), n=N)
    for i, indices in ((0, (6, 19)), (1, (7, 20))):
        quarter = shear(quarter, PAIRS, i, indices, 4)
    quarter = divided_layers(quarter, 4, 7)[0]
    half_sources = quadratic_and_cubic(half, 2, 8, 4, n=N)
    jet = quartic_jets(half_sources, N, INFINITY, 2, order=0)
    infinity = span(jet[:, jet.shape[1]//2:])

    for e, model in ((1, digits), (2, half), (4, quarter)):
        sources = half_sources if e == 2 else quadratic_and_cubic(model, e, 8, 4, n=N)
        blocks = quartic_constraints(sources, e)
        if e == 1:
            # a=1, slope c arbitrary, z/z10=e10+e29 on the open residue line.
            basis = np.zeros((N, 2), dtype=int)
            basis[[0, 14, 33], 0] = basis[2, 1] = 1
            rest, pure, square = blocks[1]
            chart, terms = pullback(rest[:, len(pure):], square, basis)
            unit = [int(t == (0, 0, 0, 0)) for t in terms]
            assert len(span(np.vstack((chart, unit)))) == len(chart)
        for small in (True, False):
            initial = quadratic_constraints(model, e, small, q)
            for center in ((A, C, AC, P) if e == 1 else (A, P)):
                test_center(initial, blocks, center, e, small, infinity)
        print('Checked both normal scales at ramification scale', e, flush=True)

    eighth = shear(eighth_model(quarter), PAIRS, 8, (21,), 8)
    sources = quadratic_and_cubic(eighth, 8, 8, 4, n=N)
    jet = quartic_jets(sources, N, (8,), 8, order=0)
    assert jet[:, 1].any()
    print('The last direction is excluded at infinity. No t=0 denominator on support 12345.')


if __name__ == '__main__':
    verify()
