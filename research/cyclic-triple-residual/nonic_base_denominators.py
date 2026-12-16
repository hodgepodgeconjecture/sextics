"""The complete X2-independent slice of the distinguished degree-nine denominator class."""
from itertools import combinations_with_replacement
from pathlib import Path
from struct import pack
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from nonic_classes import sparse_integer_rank
from nonic_global_test import BASE, F, VARIABLES, base_poly, cover, field_basis, integral_column, remainder
from nonic_sparse_corrections import A, CHARACTER, algebra, axes, explicit_lift, monomial_fields, quadratic_columns


def base_family():
    distinguished, _ = explicit_lift()
    sextic, _, _ = cover(F)
    fields = monomial_fields(4, CHARACTER, remove_euler=True)
    ds = [distinguished] + [algebra.shifted(algebra.gradient[i], t) for i, t in fields]
    columns = []
    for d in ds:
        pair = remainder(sp.Poly.from_dict(d, axes).as_expr(), sextic)
        columns.append({(k, m): c for k, part in enumerate(pair) for m, c in part.terms() if c})
    # Use the original six-exponent monomial order for reproducible nullspace coordinates.
    def order(term):
        k, m = term
        return (*m[:2], 3*k, *m[2:])
    terms = sorted(set().union(*columns), key=order)
    matrix = sp.Matrix([[c.get(key, 0) for c in columns] for key in terms])
    kernel = sp.Matrix.hstack(*matrix[[i for i, (k, m) in enumerate(terms) if k], :].nullspace())
    pivot = next(j for j in range(kernel.cols) if kernel[0, j])
    origin = kernel[:, pivot]/kernel[0, pivot]
    chart = sp.Matrix.hstack(origin, *(kernel[:, j] - kernel[0, j]*origin
                                       for j in range(kernel.cols) if j != pivot))
    result = matrix*chart
    assert chart.shape == (60, 28) and result.rank() == 28
    assert not any(result[i, j] for i, (k, m) in enumerate(terms) if k for j in range(28))
    denominators = [sp.Poly.from_dict({m: result[i, j] for i, (k, m) in enumerate(terms)
                                       if not k and result[i, j]}, VARIABLES, domain=sp.QQ)
                    for j in range(28)]
    return chart, denominators


def require_nonzero_field(denominators):
    _, c, beta = cover(F)
    columns = [integral_column((m*c.diff(VARIABLES[i]), m*beta.diff(VARIABLES[i])))
               for block, i, m in field_basis(CHARACTER) if block == 0]
    columns.extend(integral_column((base_poly(A)*d,)) for d in denominators[1:])
    rhs = integral_column((base_poly(A)*denominators[0],))
    assert len(columns) == 854
    ranks = sparse_integer_rank(columns), sparse_integer_rank([*columns, rhs])
    assert ranks == (770, 771)
    print('Ranks for a zero second field anywhere in the affine family:', *ranks, flush=True)


def field_matrices(denominators):
    fields = [(i, m) for block, i, m in field_basis(CHARACTER) if block == 1]
    h = algebra.add_weight(algebra.weight(algebra.source), algebra.add_weight(CHARACTER, CHARACTER))
    terms = [m for m in algebra.monomials(15, n=len(BASE)) if algebra.weight((*m[:2], 0, *m[2:])) == h]
    position = {m: i for i, m in enumerate(terms)}
    assert (len(terms), len(fields)) == (645, 270)
    matrices, ranks = [], []
    for d in denominators:
        # One scalar per denominator preserves the shared field coordinates in all columns.
        _, integral = d.clear_denoms()
        matrix = np.zeros((len(terms), len(fields)), dtype=np.int64)
        columns = []
        for j, (i, m) in enumerate(fields):
            x = VARIABLES[i]
            column = {t: int(v) for t, v in (integral*m.diff(x)-m*integral.diff(x)).terms() if v}
            columns.append(column)
            for t, value in column.items():
                matrix[position[t], j] = value % 101
        matrices.append(matrix)
        ranks.append(sparse_integer_rank(columns))
    assert ranks[0] == 270
    for matrix, rank in zip(matrices[1:], ranks[1:], strict=True):
        assert len(algebra.echelon(np.column_stack((matrices[0], matrix)))[1]) == 270 + rank
    print('All 27 coordinate pencils have injective field map at every finite parameter.', flush=True)
    return np.stack(matrices)


def write_rows(path, width, rows):
    with path.open('wb') as f:
        f.write(pack('=III', width, 101, width))
        for indices, values in rows:
            f.write(pack('=I', len(indices)))
            f.write((101*indices + values).astype('=u4').tobytes())


def field_rank_bound(matrices, path, binary):
    n, degree = 5, 3
    rng = np.random.default_rng(593)
    inclusion = np.zeros((n, 28), dtype=np.int64)
    inclusion[0, 0] = 1
    inclusion[1:, 1:] = rng.integers(-2, 3, (n-1, 27))
    assert len(algebra.echelon(inclusion)[1]) == n
    restricted = (inclusion @ matrices.reshape(28, -1)).reshape(n, 645, 270) % 101
    terms = list(combinations_with_replacement(range(n), degree))
    position = {m: i for i, m in enumerate(terms)}
    def rows():
        for t in combinations_with_replacement(range(n), degree-1):
            shifts = np.array([position[tuple(sorted((*t, i)))] for i in range(n)])
            for j in range(645):
                coefficients = restricted[:, j, :]
                x, b = np.nonzero(coefficients)
                yield shifts[x]*270 + b, coefficients[x, b]
    width = len(terms)*270
    write_rows(path, width, rows())
    assert int(subprocess.check_output([binary, path], text=True)) == width == 9450
    print('Projective four-plane, full cubic module rank:', width, flush=True)


def curvature_bound(chart, path, binary):
    # Restrict the scalar Jacobian quadrics to a projective 13-plane inside the base family.
    matrix, _, _ = quadratic_columns()
    reduced, pivots = algebra.echelon(matrix)
    assert len(pivots) == 21
    i, j = np.triu_indices(60)
    forms = np.zeros((21, 60, 60), dtype=np.int64)
    forms[:, i, j] = forms[:, j, i] = reduced[:21]*np.where(i == j, 1, 51) % 101
    n = 14
    inclusion = np.zeros((28, n), dtype=np.int64)
    inclusion[0, 0] = 1
    inclusion[1:, 1:] = np.random.default_rng(593).integers(-2, 3, (n-1, 27)).T
    base = np.array(chart.applyfunc(lambda q: int(q.p)*pow(int(q.q), -1, 101) % 101).tolist(), dtype=np.int64)
    restricted = base @ inclusion % 101
    assert len(algebra.echelon(restricted)[1]) == n
    forms = restricted.T @ forms @ restricted % 101
    a, b = np.triu_indices(n)
    quadrics = forms[:, a, b]*(1 + (a != b)) % 101
    pairs = list(zip(a, b))
    terms = list(combinations_with_replacement(range(n), 5))
    position = {m: i for i, m in enumerate(terms)}
    def rows():
        for t in combinations_with_replacement(range(n), 3):
            shifts = np.array([position[tuple(sorted(t + pair))] for pair in pairs])
            for row in quadrics:
                use = np.flatnonzero(row)
                yield shifts[use], row[use]
    write_rows(path, len(terms), rows())
    rank = int(subprocess.check_output([binary, path], text=True))
    print('Projective 13-plane, quintic rank and width:', rank, len(terms), flush=True)
    return rank, len(terms)


if __name__ == '__main__':
    chart, denominators = base_family()
    require_nonzero_field(denominators)
    matrices = field_matrices(denominators)
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        binary, path = directory/'rank', directory/'rows.bin'
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', binary], check=True)
        field_rank_bound(matrices, path, binary)
        assert curvature_bound(chart, path, binary) == (8568, 8568)
