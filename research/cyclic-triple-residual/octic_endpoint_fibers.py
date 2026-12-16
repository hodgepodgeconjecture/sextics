"""Exclude the two exact octic centers and specified neighborhoods of them."""
from argparse import ArgumentParser
from itertools import product

import numpy as np

from octic_complex_fibers import fiber_equations
from octic_dyadic_model import geometric_cover, integral_model, linear_kernel, row_basis, special_plane, substitute
from octic_endpoint_weights import exclude_remaining_weights
from octic_plane_residues import CENTERS, CUBIC_INDEX, N, PAIRS, SHIFT, TRIPLES
from octic_projection_line import divided_cubics, scaled_model
from octic_quartic_jets import cone_at_point, monomials, quadratic_and_cubic, quartic_jets, rescale, shear
from octic_residue_slope import check_slope_line


def verify_moving_center(model):
    inclusion = np.eye(36, dtype=int)[:, [0, 2, 3, *range(4, 36)]]
    plane = substitute(model, inclusion, 256)
    digits = np.stack([(plane >> i) % 2 for i in range(5)])
    cubics = divided_cubics(digits[:4].astype(np.uint8), pairs=PAIRS, index=CUBIC_INDEX,
                            expected_count=13, ramification=1)
    jets = quartic_jets(((digits, PAIRS), (cubics, TRIPLES)), N, (0, 1, 2), 1)
    pure_width = 15
    mixed_end = pure_width + 10 * 32
    constant_digit = jets[:, pure_width:]
    # At a=1,b=c=0 the a^2 times normal pair block is first among the six such blocks.
    quadratic = constant_digit[:, mixed_end:mixed_end + 528]
    pairs = monomials(32, 2)
    xx = quadratic[:, pairs.index((0, 0))]
    xy = quadratic[:, pairs.index((0, 11))] ^ quadratic[:, pairs.index((0, 30))]
    yy = (quadratic[:, pairs.index((11, 11))] ^ quadratic[:, pairs.index((11, 30))]
          ^ quadratic[:, pairs.index((30, 30))])
    rows = row_basis(np.column_stack((constant_digit[:, :mixed_end], xx, xy, yy)))
    relations = rows[~rows[:, :mixed_end].any(axis=1), mixed_end:]
    assert len(row_basis(np.vstack((relations, [1, 1, 0])))) == len(relations)
    change = np.eye(N, dtype=int)
    for j, i in enumerate(SHIFT):
        change[CENTERS + i, j] = 1
    forms = scaled_model(digits, change, pairs=PAIRS, centers=CENTERS, expected_rank=34)
    cubics = divided_cubics(forms[:4].astype(np.uint8), pairs=PAIRS, index=CUBIC_INDEX, expected_count=149)
    sources = [(shear(f[:3], t, 14, (33,), 2), t) for f, t in ((forms, PAIRS), (cubics, TRIPLES))]
    jets = quartic_jets(sources, N, (0, 3, 14), 2, order=0)
    restrictions = row_basis(jets[:, 15:])
    # In the bounded chart h=1, h*x^3 and h*y^3 force x=y=0 in every residue field.
    for term in ((0, 1, 1, 1), (0, 2, 2, 2)):
        unit = np.eye(15, dtype=int)[monomials(3, 4).index(term)]
        assert len(row_basis(np.vstack((restrictions, unit)))) == len(restrictions)
    print('Moving first center: one bounded point and two points at infinity.', flush=True)


def initial_line(forms, endpoint):
    # Homogenized leading system after eliminating all linear normal terms.
    assert not (forms[:, 0] % 2).any()
    mixed = forms[:, 1:33] % 2
    kernel = linear_kernel(mixed)
    quadratic = substitute(forms[:, 33:], kernel, 2)
    k = kernel.shape[1]
    system = np.column_stack(((forms[:, 0] // 2) % 2, np.zeros((len(forms), k), dtype=int), quadratic))
    leaves = geometric_cover(row_basis(linear_kernel(mixed.T).T @ system % 2), k + 1)
    assert len(leaves) == 1
    space, residual = leaves[0]
    ambient = np.vstack((space[:1], (kernel @ space[1:]) % 2))
    target = np.zeros((33, 2), dtype=int)
    target[0, 0] = 1
    if endpoint == 0:
        target[24, 0] = 1
        target[[12, 31], 1] = 1
    else:
        target[28, 1] = 1
    assert not len(residual) and np.array_equal(row_basis(ambient.T), row_basis(target.T))


def first_scale(model, center, endpoint):
    forms = fiber_equations(model, center)
    initial_line(forms, endpoint)
    digits = np.stack([(forms >> i) % 2 for i in range(8)])
    scaled = rescale(digits, (0,), 2, 9)
    assert len(scaled) == 8
    sources = quadratic_and_cubic(scaled, 2, 6, 2)
    return scaled, sources


def check_first(model, a, b):
    center = np.array([1, 0, a, b])
    _, sources = first_scale(model, center, 0)
    line = []
    for digits, terms in sources:
        half = shear(digits, terms, 0, (24,), 2)
        line.append((shear(half, terms, 12, (31,), 2), terms))
    restrictions = row_basis(quartic_jets(line, 33, (0, 12), 2, order=0)[:, 5:])
    unit = np.eye(5, dtype=int)[4]  # v^4
    assert len(row_basis(np.vstack((restrictions, unit)))) == len(restrictions)
    assert not cone_at_point(sources, (0, 24), 2)
    print(f'Empty geometric fiber at [1:0:{a}:{b}].', flush=True)


def one_direction(cones, expected):
    assert len(cones) == 1
    point = cones[0]
    assert point.shape == (34, 1)
    assert list(np.flatnonzero(point[:, 0])) == [i + 1 for i in expected]


def check_second(model, a=0, b=0):
    center = np.array([a, 0, b, 1])
    forms, sources = first_scale(model, center, 3)
    check_slope_line(quartic_jets(sources, 33, (0, 28), 2))
    # Both boundary slopes force the transverse coordinates to vanish after this scaling.
    fourth = rescale(forms, (0, 28), 4, 10)
    assert len(fourth) == 9
    sources = quadratic_and_cubic(fourth, 4, 8, 4)
    assert not cone_at_point(sources, (0,), 4)
    one_direction(cone_at_point(sources, (28,), 4), (7, 21))
    eighth = rescale(fourth, (28,), 8, 12)
    assert len(eighth) == 11
    sources = quadratic_and_cubic(eighth, 8, 9, 5)
    one_direction(cone_at_point(sources, (7, 21), 8), (0,))
    exclude_remaining_weights(fiber_equations(model, center))
    print(f'Empty geometric fiber at [{a}:0:{b}:1], all twelve valuation strata checked.', flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--all-centers', action='store_true',
                        help='check all sixteen representatives modulo 8 above each remaining residue')
    args = parser.parse_args()
    model = integral_model()
    special_plane(model)
    verify_moving_center(model)
    centers = list(product(range(0, 8, 2), repeat=2)) if args.all_centers else [(0, 0)]
    for a, b in centers:
        check_first(model, a, b)
    for a, b in centers:
        check_second(model, a, b)


if __name__ == '__main__':
    main()
