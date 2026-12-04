"""Verify the weighted initial equations and the polynomial identity excluding index fourteen."""

import json
from pathlib import Path

import numpy as np
from sympy import Matrix, ilcm
from nonic_binary_macaulay import bitmask, monomials
from nonic_dyadic_denominators import transform_quadrics
from nonic_first_order_parity import first_data
from nonic_affine_nilpotence import physical_basis

INDEX = 14
WITNESS = Path(__file__).with_name("nonic-index-fourteen-witness.json")


def insert(pivots, row):
    while row:
        j = row.bit_length() - 1
        if j not in pivots:
            pivots[j] = row
            return
        row ^= pivots[j]


def remainder(pivots, row):
    while row and row.bit_length() - 1 in pivots:
        row ^= pivots[row.bit_length() - 1]
    return row


def check_bounds(basis, point, directions, chart):
    """Check each linear form's stated order in the original denominator field."""
    pairs = monomials(25, 2)
    space = {}
    for j, q in enumerate(basis):
        # High bits track coefficients modulo two; the low bits select the quadrics.
        insert(space, (bitmask(np.array([c % 2 for c in q], np.uint8)) << len(basis)) | (1 << j))
    forms = []
    for item in chart:
        a = np.array([item["form"].get(str(i), 0) for i in range(25)], dtype=int)
        forms.append(a)
        w = item["weight"]
        if w == 0:
            assert a[3] == 1 and np.count_nonzero(a) == 1
            continue
        assert int(a @ point) == 0
        if w <= 3:
            assert w == 2 or (w == 3 and not (directions @ a % 2).any())
            continue
        coeff = np.array([int(a[i] * a[j]) * (1 + (i != j)) for i, j in pairs], dtype=object)
        choices = remainder(space, bitmask(np.array(coeff % 2, np.uint8)) << len(basis))
        assert choices < 1 << len(basis)
        for i, q in enumerate(basis):
            if choices >> i & 1:
                coeff -= q
        assert not any(v % 2 for v in coeff)
        half = np.array((coeff // 2) % 2, dtype=int)
        value = sum(int(c) * int(point[i]) * int(point[j]) for c, (i, j) in zip(half, pairs))
        assert w in (7, 8, 9) and value % 2 == (w == 7)
        if w == 9:
            for d in directions:
                slope = sum(
                    int(c) * (int(point[i]) * int(d[j]) + int(point[j]) * int(d[i]))
                    for c, (i, j) in zip(half, pairs)
                )
                assert slope % 2 == 0
    return np.array(forms)


def add_pi(left, right, index=INDEX):
    # Bit planes are pi-digits. A carry crosses index planes since pi^index=2.
    carry = [0] * index
    result = []
    for j, (a, b) in enumerate(zip(left, right)):
        lane = j % index
        old = carry[lane]
        result.append(a ^ b ^ old)
        carry[lane] = (a & b) | ((a ^ b) & old)
    return result


def initial_spaces(basis, forms, weights):
    inv = Matrix(forms).inv()
    den = ilcm(*[a.q for a in inv])
    assert den % 2
    change = np.array([[int(v) for v in row] for row in (inv * den).tolist()], dtype=object)
    quadrics = transform_quadrics(basis, change)
    pairs = monomials(25, 2)
    precision = 6 * INDEX
    encoded = []
    for row in quadrics:
        first = [
            INDEX * ((a & -a).bit_length() - 1) + weights[i] + weights[j] if a else None
            for a, (i, j) in zip(row, pairs)
        ]
        low = min(v for v in first if v is not None)
        entries = []
        for i, (c, v) in enumerate(zip(row, first)):
            if c:
                coefficient = c // (c & -c)
                for power in range(v - low, precision, INDEX):
                    if coefficient & 1:
                        entries.append((i, power))
                    coefficient >>= 1
        encoded.append(entries)

    result = {}
    for degree in (2, 3):
        terms = monomials(25, degree)
        indices = {m: j for j, m in enumerate(terms)}
        active = []
        for m in monomials(25, degree - 2):
            shifts = [1 << indices[tuple(sorted(m + pair))] for pair in pairs]
            for entries in encoded:
                digits = [0] * precision
                for j, k in entries:
                    digits[k] |= shifts[j]
                active.append(digits)
        pivots = {}
        while active:
            pending = []
            for row in active:
                while row[0]:
                    j = row[0].bit_length() - 1
                    if j not in pivots:
                        pivots[j] = row
                        break
                    row = add_pi(row, pivots[j])
                else:
                    if any(row[1:]):
                        pending.append(row[1:])
            active = pending
        assert len(pivots) == {2: 28, 3: 700}[degree]
        result[degree] = indices, {j: row[0] for j, row in pivots.items()}
    return result


def parse_polynomial(text, names):
    terms = set()
    for term in text.split("+"):
        factors = []
        for token in term.split("*"):
            if token == "1":
                continue
            name, _, power = token.partition("^")
            factors.extend([names.index(name)] * int(power or "1"))
        terms.symmetric_difference_update([tuple(sorted(factors))])
    return terms


def verify(basis, point, directions):
    witness = json.loads(WITNESS.read_text())
    chart = witness["chart"]
    forms = check_bounds(basis, point, directions, chart)
    weights = [q["weight"] for q in chart]
    spaces = initial_spaces(basis, forms, weights)
    names = [q["name"] for q in chart]
    fixed = {names.index("z1"), names.index("hOne")}
    assert np.flatnonzero(forms[names.index("z1")]).tolist() == [1]
    assert np.flatnonzero(forms[names.index("hOne")]).tolist() == [3]
    total = set()
    degrees = []
    for term in witness["identity"]:
        f = parse_polynomial(term["initial"], names)
        (d,) = {len(m) for m in f}
        degrees.append(d)
        indices, pivots = spaces[d]
        assert remainder(pivots, sum(1 << indices[m] for m in f)) == 0
        g = parse_polynomial(term["multiplier"], names)
        for a in f:
            for b in g:
                total.symmetric_difference_update([tuple(sorted(j for j in a + b if j not in fixed))])
    assert sorted(degrees) == [2] * 10 + [3] * 2
    assert total == {()}
    print("Ten quadrics and two cubics sum with the supplied multipliers to 1.")
    print("There is no characteristic-zero denominator at 4902984 of ramification index 14.")


if __name__ == "__main__":
    base = physical_basis()
    p, directions = first_data(base)
    verify(base, p, directions)
