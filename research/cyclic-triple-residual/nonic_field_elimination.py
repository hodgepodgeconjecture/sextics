"""Eliminate affine numerator and denominator parameters from the common-field equation."""
from math import gcd, lcm

import numpy as np
import sympy as sp

from nonic_base_denominators import base_family
from nonic_base_fields import field_family
from nonic_sparse_corrections import algebra
from octic_equations import residual_rows


def primitive(row):
    content = gcd(*row.values())
    return {key: v // content for key, v in row.items() if v} if content else {}


def integer_vector(vector):
    denominator = lcm(*(int(sp.denom(v)) for v in vector))
    return primitive({j: int(denominator*v) for j, v in enumerate(vector) if v})


def support_chart(family, coordinates, mask):
    forbidden = [j for j, (i, _) in enumerate(coordinates) if i not in mask]
    kernel = family[:, forbidden].T.nullspace()
    anchor = next((j for j, v in enumerate(kernel) if v[0]), None)
    if anchor is None:
        return None
    origin = kernel[anchor] / kernel[anchor][0]
    return sp.Matrix.hstack(origin, *(v-v[0]*origin for j, v in enumerate(kernel) if j != anchor)).T * family


def ordinary_equations(denominators, fields, coordinates):
    """Sparse coefficient equations of d div(b)-b(d) in the affine chart."""
    equations = {}
    for j in range(fields.rows):
        entries = [(coordinates[k], v) for k, v in integer_vector(fields.row(j)).items()]
        for i, d in enumerate(denominators):
            # Both lists have an origin with homogeneous coordinate 0.
            key = (i, len(denominators)+j-1) if j else (0, i)
            for (component, t), v in entries:
                for m, c in d.items():
                    factor = t[component] - m[component]
                    if factor:
                        s = list(map(sum, zip(t, m)))
                        s[component] -= 1
                        row = equations.setdefault(tuple(s), {})
                        row[key] = row.get(key, 0) + c*v*factor
    return [r for row in equations.values() if (r := primitive(row))]


def linear_consequences(equations, n):
    columns = {}
    for j, eq in enumerate(equations):
        for key, value in eq.items():
            columns.setdefault(key, {})[j] = value
    higher = [v for (a, _), v in columns.items() if a]
    affine = [columns.get((0, b), {}) for b in range(1, n+1)]
    rows, rank = residual_rows([*higher, *affine, columns.get((0, 0), {})], len(higher))
    if not rows:
        raise RuntimeError('No affine linear consequence')
    linear, pivots = sp.Matrix(rows).rref()
    return linear[:len(pivots), :], pivots, rank


def affine_embedding(linear, pivots, n):
    free = [j for j in range(n) if j not in pivots]
    embedding = sp.zeros(n+1, len(free)+1)
    embedding[0, 0] = 1
    for i, j in enumerate(free):
        embedding[j+1, i+1] = 1
    for i, j in enumerate(pivots):
        embedding[j+1, 0] = -linear[i, -1]
        for k, f in enumerate(free):
            embedding[j+1, k+1] = -linear[i, f]
    # Each homogeneous column may be scaled independently over Q.
    rows = [{} for _ in range(n+1)]
    for k in range(embedding.cols):
        for i, v in integer_vector(embedding.col(k)).items():
            rows[i][k] = v
    return rows, len(free)


def substitute(equations, embedding):
    result = []
    for eq in equations:
        row = {}
        for (i, j), c in eq.items():
            for a, x in embedding[i].items():
                for b, y in embedding[j].items():
                    key = (min(a, b), max(a, b))
                    row[key] = row.get(key, 0) + c*x*y
        reduced = primitive(row)
        if reduced:
            result.append(reduced)
    return result


def simplest(equations):
    return sorted(equations, key=lambda r: (len(r), max(abs(v).bit_length() for v in r.values())))


def select_rows(equations):
    """Choose a manageable subset at 101. Only rational consequences enter the proof."""
    rows = simplest(equations)
    keys = sorted(set().union(*(r.keys() for r in rows)), key=lambda k: (not k[0], k == (0, 0), k))
    quadratic_count = sum(1 for a, _ in keys if a)
    matrix = np.array([[r.get(k, 0) % 101 for k in keys] for r in rows], dtype=np.int64)
    for size in sorted({min(s, len(rows)) for s in (12, 24, 40, 64, 90, 125, 160, 210, 270, 340, 420, len(rows))}):
        submatrix = matrix[:size]
        active = np.flatnonzero(np.any(submatrix, axis=0))
        pivots = algebra.echelon(submatrix[:, active])[1]
        if any(active[p] >= quadratic_count for p in pivots):
            return rows[:size]
    return []


def contradiction(equations, n, schedule=None):
    """Return True only after rational elimination produces a nonzero constant."""
    round_number = 0
    while True:
        if schedule is None:
            selected = select_rows(equations)
            if not selected:
                return False
        else:
            size = schedule[round_number]
            selected = simplest(equations)[:size] if size else equations
        linear, pivots, _ = linear_consequences(selected, n)
        if n in pivots:
            assert list(linear.row(-1)) == [0]*n + [1]
            return True
        embedding, n = affine_embedding(linear, pivots, n)
        equations = substitute(equations, embedding)
        round_number += 1


def main():
    chart, basis = base_family()
    family, coordinates = field_family(chart)
    denominators = [{m: int(v) for m, v in d.clear_denoms()[1].terms() if v} for d in basis]
    # Zero takes all rows. Other entries use the simplest coefficient equations.
    schedules = {
        (0, 1): (12, 24),
        (1, 3): (0, 0, 12, 12, 12),
        (3, 4): (12, 24, 24, 24, 40, 24, 40, 12, 12, 12),
        (0, 1, 2): (24, 12, 12, 24, 24, 24, 24, 24, 125, 12, 12, 12, 24, 12, 12),
    }
    for mask, schedule in schedules.items():
        fields = support_chart(family, coordinates, mask)
        equations = ordinary_equations(denominators, fields, coordinates)
        assert contradiction(equations, len(basis)+fields.rows-2, schedule)
        print('Rational contradiction on support', mask, 'in affine field dimension', fields.rows-1, flush=True)
    assert support_chart(family, coordinates, (1, 2, 4)) is None
    print('The first ordinary equations exclude support (1, 2, 4).', flush=True)


if __name__ == '__main__':
    main()
