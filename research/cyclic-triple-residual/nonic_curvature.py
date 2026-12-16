"""Primitive Jacobian-ring quadrics at 5 for six degree-nine character blocks."""
import json
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from low_degree_corrections import algebra, monomial_fields
from octic_source_lift import hilbert

PRECISION = 8


def quotient_table(character):
    """Reduce degree-18 monomials modulo the six gradients to precision 5^8."""
    modulus = 5**PRECISION
    terms = [m for m in algebra.monomials(18) if algebra.weight(m) == character]
    index = {m: i for i, m in enumerate(terms)}
    free = [i for i, m in enumerate(terms) if max(m) < 5]
    assert len(free) == hilbert(18, character)
    standard = np.zeros((len(terms), len(free)), dtype=np.int64)
    standard[free] = np.eye(len(free), dtype=np.int64)
    substitutions = [[] for _ in algebra.units]
    for i, term in enumerate(terms):
        variable = next((j for j, e in enumerate(term) if e >= 5), None)
        if variable is not None:
            shift = list(term)
            shift[variable] -= 5
            substitutions[variable].append((i, tuple(shift)))
    blocks = []
    for j, subs in enumerate(substitutions):
        diagonal = tuple(5 * a for a in algebra.units[j])
        grad = algebra.gradient[j]
        inverse = pow(grad[diagonal], -1, modulus)
        for monomial, coefficient in grad.items():
            if monomial == diagonal or not subs:
                continue
            assert coefficient % 5 == 0
            dest = [i for i, shift in subs]
            src = [index[algebra.add(shift, monomial)] for i, shift in subs]
            blocks.append((dest, src, -coefficient * inverse % modulus))
    table = standard
    for _ in range(PRECISION):
        updated = standard.copy()
        for dest, src, coefficient in blocks:
            updated[dest] += coefficient * table[src] % modulus
        table = updated % modulus
    return index, table


def primitive_rows(matrix):
    """Compute a basis of the rational row space over Z_5, reduced modulo 5."""
    modulus = 5**PRECISION
    rows = matrix % modulus
    loss = 0
    for pivot in range(len(rows)):
        while not (rows[pivot:] % 5).any():
            assert modulus > 5
            rows[pivot:] //= 5
            modulus //= 5
            loss += 1
        i, j = np.argwhere(rows[pivot:] % 5)[0]
        i += pivot
        rows[[pivot, i]] = rows[[i, pivot]]
        rows[pivot] = rows[pivot] * pow(int(rows[pivot, j]), -1, modulus) % modulus
        factors = rows[:, j].copy()
        factors[pivot] = 0
        rows = (rows - factors[:, None] * rows[pivot]) % modulus
    return rows % 5, loss


def curvature(character):
    target = algebra.add_weight(algebra.weight(algebra.source),
                                algebra.add_weight(character, character))
    index, table = quotient_table(target)
    fields = monomial_fields(4, character, remove_euler=True)
    pairs = list(combinations_with_replacement(range(len(fields)), 2))
    entries = np.zeros((table.shape[1], len(pairs)), dtype=np.int64)
    for column, (i, j) in enumerate(pairs):
        a, m = fields[i]
        b, n = fields[j]
        shift = algebra.add(algebra.source, algebra.add(m, n))
        for t, c in algebra.derivative(algebra.gradient[a], b).items():
            entries[:, column] += c * table[index[algebra.add(shift, t)]]
    entries, loss = primitive_rows(entries)
    forms = np.zeros((len(entries), len(fields), len(fields)), dtype=np.int64)
    for k, (i, j) in enumerate(pairs):
        forms[:, i, j] = forms[:, j, i] = entries[:, k]
    return forms, loss


def residue_points():
    data = json.loads(Path(__file__).with_name('nonic-smooth-points.json').read_text())
    for key, support in data.items():
        h = tuple(map(int, key))
        v = np.zeros(len(monomial_fields(4, h, remove_euler=True)), dtype=np.int64)
        for index, value in support:
            v[index] = value
        yield h, v


def radical(form):
    reduced, pivots = algebra.echelon(form, reduced=True, prime=5)
    free = [i for i in range(len(form)) if i not in pivots]
    kernel = np.zeros((len(form), len(free)), dtype=np.int64)
    kernel[free] = np.eye(len(free), dtype=np.int64)
    kernel[pivots] = -reduced[:len(pivots), free] % 5
    return kernel


def no_zero_subspace(forms):
    """A flag of radicals exhibits a span on which the quadrics have no projective zero."""
    space = np.eye(forms.shape[1], dtype=np.int64)
    witnesses = []
    while space.shape[1]:
        restrictions = space.T @ forms @ space % 5
        nonzero = [(radical(q), q) for q in restrictions if q.any()]
        if not nonzero:
            break
        kernel, form = max(nonzero, key=lambda pair: pair[0].shape[1])
        diagonal = np.flatnonzero(form.diagonal())
        if len(diagonal):
            vector = space[:, diagonal[0]]
        else:
            i, j = np.argwhere(form)[0]
            vector = (space[:, i] + space[:, j]) % 5
        witnesses.append(vector)
        space = space @ kernel % 5
    return np.stack(witnesses, axis=1)


if __name__ == '__main__':
    expected = [(26, 2, 11), (26, 2, 14), (21, 3, 12),
                (21, 3, 13), (22, 3, 14), (22, 3, 13)]
    for (h, vector), triple in zip(residue_points(), expected, strict=True):
        forms, loss = curvature(h)
        assert not (vector @ forms @ vector % 5).any()
        rank = len(algebra.echelon(2 * (forms @ vector), prime=5)[1])
        assert rank == len(forms)
        width = no_zero_subspace(forms).shape[1]
        assert (rank, loss, width) == triple
        print(h, 'smooth rank', rank, 'precision loss', loss, 'no-zero width', width, flush=True)
