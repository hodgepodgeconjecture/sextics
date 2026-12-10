"""Replay the local layer and common-numerator tests at physical mask 4902984."""

import argparse
import numpy as np
from nonic_local_factors import (
    coefficient_system,
    branch_chart,
    rational_quadrics,
    primitive_basis,
    transform_quadrics,
    physical_coordinates,
    lift_coefficients,
    physical_residue,
)
from nonic_mod_four_border import translate, border
from nonic_three_factor_lifts import kernel, echelon
from nonic_field_elimination import substitute

MASK = 4902984


def input_data():
    third, fourth, _, n, _ = coefficient_system((0,) * 5)
    embedding, chart, width = branch_chart(7)
    equations = substitute(third + fourth, embedding)
    quadrics = rational_quadrics(third + fourth, n, (6468, 1813, 28))
    local = primitive_basis(transform_quadrics(quadrics, chart))
    change = physical_coordinates(chart)
    basis = primitive_basis(transform_quadrics(local, change))
    generators = [
        (2, np.array([[v % 16 for v in row] for row in basis], np.uint8)),
        (3, lift_coefficients(basis, 3, (690, 698, 700), range(690, 700), 4)),
        (4, lift_coefficients(basis, 4, (8485, 8659, 8722), range(8485, 8722), 4)),
    ]
    assert (len(equations), width) == (1837, 256)
    return generators, equations, width, change


def slice_rows(forms, generators):
    p = physical_residue(MASK)
    anchor = np.flatnonzero(p)[0]
    i, j = np.triu_indices(25)
    mixed, squares = np.flatnonzero(i != j), np.flatnonzero(i == j)
    quadrics = generators[0][1][:, np.r_[mixed, squares]] % 2
    reduced, pivots = echelon(quadrics)
    roots = reduced[sum(j < len(mixed) for j in pivots) :, len(mixed) :]
    assert len(roots) == 9 and not (roots @ p % 2).any()
    roots = np.delete(roots, anchor, axis=1)
    jacobian = np.array([[dict(f).get((j,), 0) % 2 for j in range(24)] for f in forms], np.uint8)
    _, keep = echelon((roots @ kernel(jacobian) % 2).T)
    assert keep == [1, 3, 4, 5, 7]
    return [[((int(j),), 1) for j in np.flatnonzero(roots[i])] for i in keep]


def check_layers(generators, depth):
    from nonic_mod_four_reduced import reduced_border

    for extra, expected in (([], (8, 8)), ([((0,) * 9, 1)], (8, 1)), ([((0,) * 8, 1)], (8, 0))):
        equations = [[((0,) * 8, 1), ((), 2)]]
        if extra:
            equations.append(extra)
        history = border(equations, 1, 18)
        assert history[-2:] == [expected, expected]
    forms = translate(generators, MASK)
    history = border(forms, 24, 7)
    if depth > 7:
        longer = reduced_border(forms, 24, depth)
        assert longer[:8] == history
        expected = [30, 71, 123, 178, 243, 325, 405, 454, 470, 474, 488]
        assert [a for _, a in longer[8:19]] == expected[: min(depth, 18) - 7]
        history = longer
    assert history[:8] == [(1, 0), (11, 0), (59, 0), (210, 0), (566, 0), (1237, 0), (2277, 1), (3624, 8)]
    special = [[(m, 1) for m, c in f if c % 2] for f in forms]
    # The constant 2 makes this second run a pure binary quotient.
    sliced = border(special + slice_rows(forms, generators) + [[((), 2)]], 24, 22)
    assert sliced[-3:] == [(711, 0), (712, 0), (712, 0)]
    print(f"Full-layer bounds: {history[-1][1]} <= dim(2B/4B) <= {2**5*712}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test", choices=("both", "layer", "numerator"), default="both")
    parser.add_argument("--depth", type=int, default=7, help="lower-bound truncation (at least seven)")
    args = parser.parse_args()
    if args.depth < 7:
        parser.error("the rank-seven test requires depth at least seven")
    generators, equations, width, change = input_data()
    if args.test != "numerator":
        check_layers(generators, args.depth)
    if args.test != "layer":
        from nonic_shared_numerator import check_source

        check_source(generators, equations, width, change)
