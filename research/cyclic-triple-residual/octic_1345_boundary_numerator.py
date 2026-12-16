"""Check the projective common-numerator test on the half-weight boundary graph."""
from functools import cache
from itertools import combinations_with_replacement as monomials

import numpy as np

from octic_1345_dyadic_directions import chart_basis
from octic_dyadic_model import substitute
from octic_equations import algebra, load_lift, monomial_fields, ordinary_blocks, ordinary_columns
from octic_shear_pole_tests import independent_columns

MODULUS = 2**14
LEAD = (0, 0, 6, 0, 0, 0)


@cache
def remainder(m):
    """Normal form modulo 7F, whose X2-leading coefficient is odd."""
    if m[2] < 6:
        return {m: 1}
    base = algebra.sub(m, LEAD)
    inverse = pow(algebra.polynomial[LEAD], -1, MODULUS)
    result = {}
    for term, coeff in algebra.polynomial.items():
        if term != LEAD:
            for exp, value in remainder(algebra.add(base, term)).items():
                result[exp] = (result.get(exp, 0) - inverse * coeff * value) % MODULUS
    return {exp: v for exp, v in result.items() if v}


def ordinary_rows():
    fields = [f for f in monomial_fields(3, (0, 0, 0)) if f[0] in (1, 3, 4, 5)]
    basis = chart_basis(fields)
    return ordinary_rows_on_basis(fields, basis)


def ordinary_rows_on_basis(fields, basis):
    """Original common-numerator coefficients modulo 7F in the supplied chart."""
    ds, ns, _, _ = ordinary_blocks(fields, *load_lift()[:2])
    koszul, multiples = independent_columns()
    linear, quadratic = ordinary_columns((ds, ns, koszul, multiples))
    columns = linear[len(multiples):] + quadratic
    exponents = sorted({exp for col in columns for m in col for exp in remainder(m)})
    index = {m: i for i, m in enumerate(exponents)}
    rows = np.zeros((len(index), len(columns)), np.int64)
    for j, col in enumerate(columns):
        for m, coeff in col.items():
            for exp, value in remainder(m).items():
                i = index[exp]
                rows[i, j] = (int(rows[i, j]) + coeff * value) % MODULUS
    n, k = len(basis), len(koszul)
    linear = rows[:, :n*k].reshape(-1, n, k).transpose(0, 2, 1) @ basis
    quadratic = substitute(rows[:, n*k:], basis, MODULUS)
    return np.column_stack((linear.transpose(0, 2, 1).reshape(len(rows), -1), quadratic)) % MODULUS


def leading_rows(rows, digits=18):
    """Insert weighted coefficient rows, dividing zero leading layers by rho."""
    pairs = np.array(list(monomials(range(31), 2)))
    weight = np.r_[np.repeat(np.arange(31) >= 4, 129), (pairs >= 4).sum(axis=1)]
    pivots, pending = {}, []
    assert 2**digits <= MODULUS**2

    def insert(row):
        while row[0]:
            j = row[0].bit_length() - 1
            if j not in pivots:
                pivots[j] = row
                return
            other = pivots[j]
            # rho^2 = 2, so addition carries two layers forward.
            carry = [0, 0]
            for i, left in enumerate(row):
                right, old = other[i], carry[i % 2]
                row[i] = left ^ right ^ old
                carry[i % 2] = (left & right) | ((left ^ right) & old)
        if any(row[1:]):
            pending.append(row[1:])

    for row in rows:
        planes = []
        for i in range(digits):
            shift = i - weight
            bits = (row >> (np.maximum(shift, 0) // 2)) & 1
            bits *= (shift >= 0) & (shift % 2 == 0)
            planes.append(int.from_bytes(np.packbits(bits, bitorder='little'), 'little'))
        insert(planes)
    while pending:
        batch, pending = pending, []
        for row in batch:
            insert(row)
    byte_width = (rows.shape[1] + 7) // 8
    packed = [np.frombuffer(row[0].to_bytes(byte_width, 'little'), np.uint8) for row in pivots.values()]
    return np.unpackbits(np.array(packed), axis=1, bitorder='little')[:, :rows.shape[1]]


def on_graph(rows):
    graph = np.zeros((31, 4), np.int64)
    for i, normal in enumerate((18, 19, 20, 22)):
        graph[[i, normal], i] = 1
    linear = rows[:, :31*129].reshape(-1, 31, 129).transpose(0, 2, 1) @ graph % 2
    quadratic = substitute(rows[:, 31*129:], graph, 2)
    return linear, quadratic


def relations(linear, quadratic, degree):
    """Row span of the monomial multiples of L(c)k + q(c)s in a fixed degree."""
    variables = range(4)
    k_terms = list(monomials(variables, degree-1))
    s_terms = list(monomials(variables, degree))
    k_index = {m: 129*i for i, m in enumerate(k_terms)}
    s_index = {m: 129*len(k_terms)+i for i, m in enumerate(s_terms)}
    pivots = {}

    def reduce(bits):
        while bits and (j := bits.bit_length()-1) in pivots:
            bits ^= pivots[j]
        return bits

    for multiple in monomials(variables, degree-2):
        matrix = np.zeros((len(linear), 129*len(k_terms)+len(s_terms)), np.uint8)
        for j in variables:
            offset = k_index[tuple(sorted(multiple + (j,)))]
            matrix[:, offset:offset+129] = linear[:, :, j]
        for j, pair in enumerate(monomials(variables, 2)):
            matrix[:, s_index[tuple(sorted(multiple + pair))]] = quadratic[:, j]
        for row in np.packbits(matrix, axis=1, bitorder='little'):
            bits = reduce(int.from_bytes(row, 'little'))
            if bits:
                pivots[bits.bit_length()-1] = bits
    return lambda j: reduce(1 << j) == 0, k_index, s_index


def verify():
    rows = ordinary_rows()
    assert rows.shape == (1234, 4495)
    leading = leading_rows(rows)
    assert len(leading) == 1232
    linear, quadratic = on_graph(leading)
    contains, _, s = relations(linear, quadratic, 2)
    assert all(contains(s[i, i]) for i in range(4))
    contains, k, _ = relations(linear, quadratic, 4)
    assert all(contains(k[3, 3, 3] + j) for j in range(129))
    witness = [39, 54, 67, 76, 83, 90, 111, 117, 120, 126]
    assert not np.any(linear[:, witness, :3].sum(axis=1) % 2)
    print('1232 leading rows. All four c_i^2 s and all 129 c_3^3 k_j are in the row module.')
    print('The explicit nonzero pole vector solves every leading row on the entire plane c_3=0.')


if __name__ == '__main__':
    verify()
