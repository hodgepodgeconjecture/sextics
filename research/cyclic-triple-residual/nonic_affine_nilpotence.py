"""Prove that the affine scale is a generic unit at mask 4902984 and check its valuation."""

import argparse
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
import numpy as np
from nonic_binary_macaulay import monomials, bitmask, integer_products, divided_span
from nonic_dyadic_denominators import primitive_basis, transform_quadrics
from nonic_local_factors import (
    physical_residue,
    coefficient_system,
    rational_quadrics,
    branch_chart,
    physical_coordinates,
)

MASK = 4902984
SCHEDULES = {
    25: {2: (28,), 3: (690, 698, 700), 4: (8485, 8659, 8722)},
    24: {2: (28,), 3: (655, 672), 4: (7655, 8022)},
}
WITNESSES = Path(__file__).with_name("nonic-affine-quintic-witnesses.npz")


def physical_basis():
    third, fourth, _, n, _ = coefficient_system((0,) * 5)
    _, chart, _ = branch_chart(7)
    original = rational_quadrics(third + fourth, n, (6468, 1813, 28))
    restricted = primitive_basis(transform_quadrics(original, chart))
    change = physical_coordinates(chart)
    scale = change[0]
    assert {j for j, v in enumerate(scale) if v} == {0, 7} and scale[0] == -scale[7]
    return primitive_basis(transform_quadrics(restricted, change))


def add_planes(left, right):
    """Add integral coefficient vectors, one binary plane per coefficient bit."""
    carry = 0
    out = []
    for a, b in zip(left, right, strict=False):
        out.append(a ^ b ^ carry)
        carry = (a & b) | ((a ^ b) & carry)
    return out


def scale_remainder(basis, degree, bits):
    schedule = SCHEDULES[25][degree]
    raw, _ = integer_products(basis, 25, degree, bits + len(schedule) - 1)
    rows = divided_span(raw, schedule, lift_bits=bits)
    pivots = {}
    for row in rows:
        while row[0]:
            j = row[0].bit_length() - 1
            if j not in pivots:
                pivots[j] = row
                break
            row = add_planes(row, pivots[j])
    assert len(pivots) == schedule[-1]
    terms = monomials(25, degree)
    locations = {m: i for i, m in enumerate(terms)}
    power = [0] * bits
    for j in range(degree + 1):
        v = (-1) ** j * comb(degree, j)
        pos = locations[(0,) * (degree - j) + (7,) * j]
        for k in range(bits):
            power[k] |= ((v >> k) & 1) << pos
    evaluation = bitmask(physical_residue(MASK)[np.array(terms)].prod(1) % 2)
    for k in range(bits):
        while power[k] and (row := pivots.get(power[k].bit_length() - 1)) is not None:
            power[k:] = add_planes(power[k:], row)
        if power[k]:
            return k, (evaluation & power[k]).bit_count() % 2
    raise AssertionError("More coefficient precision is required.")


def denominator_generators(basis, n):
    """Retain the independent divided rows in degrees three and four."""
    bits = 3
    generators = [(2, np.array([[v % (1 << bits) for v in row] for row in basis], np.uint8))]
    for degree in (3, 4):
        schedule = SCHEDULES[n][degree]
        raw, width = integer_products(basis, n, degree, bits + len(schedule) - 1)
        lifts = divided_span(raw, schedule, lift_bits=bits)

        def unpack(x):
            data = np.frombuffer(x.to_bytes((width + 7) // 8, "little"), np.uint8)
            return np.unpackbits(data, bitorder="little")[:width]

        rows = np.array(
            [sum(unpack(x) << i for i, x in enumerate(row)) for row in lifts[schedule[0] :]], np.uint8
        )
        generators.append((degree, rows))
    return generators


def binary_insert(pivots, row):
    while row:
        j = row.bit_length() - 1
        prior = pivots.get(j)
        if prior is None:
            pivots[j] = row
            return
        row ^= prior


def check_quintics(basis, n, packed_witnesses):
    gens = denominator_generators(basis, n)
    terms = monomials(n, 5)
    positions = {m: i for i, m in enumerate(terms)}
    count = sum(len(A) * comb(n + 4 - d, 5 - d) for d, A in gens)
    witnesses = np.unpackbits(packed_witnesses, axis=1, bitorder="little")
    assert not witnesses[:, count:].any()
    witnesses = witnesses[:, :count]
    sums = np.zeros((len(witnesses), len(terms)), np.uint8)
    offset = 0
    pivots = {}
    for degree, A in gens:
        source = monomials(n, degree)
        for multiplier in combinations_with_replacement(range(n), 5 - degree):
            indices = [positions[tuple(sorted(multiplier + m))] for m in source]
            block = witnesses[:, offset : offset + len(A)]
            if block.any():
                sums[:, indices] += block @ A
            binary = np.zeros((len(A), len(terms)), np.uint8)
            binary[:, indices] = A & 1
            for packed in np.packbits(binary, axis=1, bitorder="little"):
                binary_insert(pivots, int.from_bytes(packed, "little"))
            offset += len(A)
    assert offset == count and not (sums & 1).any()
    old = len(pivots)
    added = (sums >> 1) & 1
    if n == 25:
        point = physical_residue(MASK)
        assert not (added @ (point[np.array(terms)].prod(1) % 2).astype(np.uint8) % 2).any()
    for row in added:
        binary_insert(pivots, bitmask(row))
    rank = len(pivots)
    assert (old, rank) == {25: (72446, 72450), 24: (63721, 63728)}[n]
    assert rank == 28 * comb(n + 2, 3) - comb(28, 2) * n
    print(f"{n} variables, degree 5: rank {old} before division, {rank} afterwards.", flush=True)


def check_rescaled_identities(basis):
    """Check the selected quadratic and cubic identities with unbounded integer coefficients."""
    change = np.eye(25, dtype=np.int64)
    change[0, 0], change[0, 7] = 2, 1
    quadrics = primitive_basis(transform_quadrics(basis, change))
    pairs = monomials(25, 2)
    point = physical_residue(MASK)
    assert point[0] == point[7] == 0 and point[6] == point[12] == 1

    def check(degree, target, products, residue):
        terms = monomials(25, degree)
        coefficients = dict.fromkeys(terms, 0)
        for term in target:
            coefficients[term] += 1
        for multiplier, index in products:
            for pair, value in zip(pairs, quadrics[index], strict=True):
                coefficients[tuple(sorted(multiplier + pair))] -= value
        assert all(value % 2 == 0 for value in coefficients.values())
        at_point = sum(value // 2 for m, value in coefficients.items() if all(point[i] for i in m))
        assert at_point % 2 == residue

    squares = {
        1: ([0, 1, 4, 5, 11, 12, 14, 18, 25], 1),
        2: ([0, 1, 4, 5, 18], 0),
        8: ([0, 5], 1),
        9: ([11, 17], 0),
        10: ([10], 0),
        11: ([17], 1),
        16: ([18], 0),
    }
    for i, (indices, residue) in squares.items():
        check(2, [(i, i)], [((), j) for j in indices], residue)

    def cubic(target, groups, residue):
        products = [((i,), j) for i, indices in groups.items() for j in indices]
        check(3, target, products, residue)

    cubic([(0, 6, 8), (0, 8, 12)], {8: [0, 1, 2, 3, 5, 6, 7, 8, 25], 11: [0, 5], 17: [0, 5]}, 1)
    cubic([(0, 8, 23)], {8: [1, 2, 5, 6, 9, 14, 17, 25], 23: [0, 5]}, 0)
    cubic(
        [(0, 0, i) for i in (6, 7, 12, 13)],
        {
            0: [0, 1, 5, 7, 8, 9, 10, 14, 25],
            7: [0, 5],
            8: [1, 3, 5, 10, 17, 25],
            11: [0, 5],
            13: [0, 5],
            17: [0, 5],
        },
        1,
    )
    indices = [1, 2, 5, 6, 9, 14, 17, 25]
    cubic([(0, 0, 23)], {0: indices, 8: indices, 23: [0, 5]}, 0)
    print("z8^2 = 2J and (S/2) z8 (z6+z12) = 2G, with both residues one.", flush=True)


def check_hyperplane_unit(hyperplane):
    rows, _ = integer_products(hyperplane, 24, 3, 2)
    independent = divided_span(rows, SCHEDULES[24][3], lift_bits=1)
    point = physical_residue(MASK)[1:]
    ev = bitmask(point[np.array(monomials(24, 3))].prod(1) % 2)
    indices = [j for j, (r,) in enumerate(independent[655:]) if (r & ev).bit_count() % 2]
    assert indices == [3, 4]
    print("Two of the 17 divided cubics on S=0 have unit residue.", flush=True)


def verify(basis, include_quintics=True):
    values = [scale_remainder(basis, d, 5) for d in (2, 3, 4)]
    assert values == [(1, 0), (2, 0), (4, 0)]
    print("S^4/16 is integral and has zero residue at 4902984.", flush=True)
    check_rescaled_identities(basis)
    # Impose z0=z7 over the integers before saturating the smaller coefficient lattices.
    change = np.delete(np.eye(25, dtype=np.int64), 0, axis=1)
    change[0] = change[7]
    hyperplane = primitive_basis(transform_quadrics(basis, change))
    check_hyperplane_unit(hyperplane)
    if not include_quintics:
        return
    with np.load(WITNESSES, allow_pickle=False) as witnesses:
        check_quintics(basis, 25, witnesses["ambient"])
        check_quintics(hyperplane, 24, witnesses["hyperplane"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--units-only", action="store_true", help="Skip the auxiliary degree-five rank test.")
    args = parser.parse_args()
    verify(physical_basis(), include_quintics=not args.units_only)
