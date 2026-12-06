"""Restore five common numerator coordinates on 1345 and verify a new cubic consequence."""
import argparse
import json
from itertools import combinations_with_replacement
from math import gcd, lcm
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from octic_component_support import algebra, independent_rows, integral_basis, load_lift, monomial_fields
from octic_cover_slices import cubic_forms
from octic_equations import ordinary_blocks, ordinary_columns, ordinary_equations, residual_rows


def primitive(rows):
    return [[v // content for v in row] for row in rows if (content := gcd(*row))]


def mod101(matrix):
    def reduce(value):
        num, den = sp.fraction(value)
        return int(num % 101)*pow(int(den), -1, 101) % 101
    return np.asarray([[reduce(value) for value in row] for row in matrix], dtype=np.int64)


def recovered_forms(products, multiples, quadratic, k, anchor):
    """Solve for constant numerator linear forms multiplied by one denominator coordinate."""
    start = anchor*k
    keep = products[start:start+k]
    eliminate = multiples + products[:start] + products[start+k:]
    exact, _ = residual_rows(eliminate + keep + quadratic, len(eliminate))
    rows = primitive(exact)
    coefficients = np.array([[v % 101 for v in row[:k]] for row in rows], dtype=np.int64)
    _, selected = algebra.echelon(coefficients.T, prime=101)
    _, pivots = algebra.echelon(coefficients[selected], prime=101)
    matrix = sp.Matrix([rows[i] for i in selected])
    return matrix[:, pivots].inv() * matrix, pivots


def cubic_consequences(fields):
    denominator, numerator, _ = load_lift()
    blocks = ordinary_blocks(fields, denominator, numerator)
    _, _, syzygies, multiples = blocks
    nuisance, quadratic = ordinary_columns(blocks)
    products = nuisance[len(multiples):]
    n, k = 1 + len(fields), len(syzygies)
    assert (n, k) == (31, 162)

    solved, pivots = recovered_forms(products, multiples, quadratic, k, 0)
    assert pivots == [23, 34, 49, 89, 118]
    free = sorted(set(range(k)) - set(pivots))
    rank = len(pivots)

    # In coordinates u=k_pivot+S*k_free we have t*u+P(x)=0.
    # Preserve all products x_i*u, eliminating only multiples of F and x_i*k_free.
    eliminate = list(multiples)
    retain = []
    for i in range(n):
        block = products[i*k:(i+1)*k]
        retain.extend(block[p] for p in pivots)
        for j in free:
            scales = list(solved[:, j])
            common = lcm(*(int(z.q) for z in scales))
            column = {m: common*v for m, v in block[j].items()}
            for p, scale in zip(pivots, scales, strict=True):
                if scale:
                    coeff = int(common*scale)
                    for m, v in block[p].items():
                        column[m] = column.get(m, 0) - coeff*v
            eliminate.append({m: v for m, v in column.items() if v})
    exact, _ = residual_rows(eliminate + retain + quadratic, len(eliminate))
    characteristic_zero = solved[:, k:]
    recovered = mod101(characteristic_zero.tolist())
    pairs = list(combinations_with_replacement(range(n), 2))
    terms = sorted(combinations_with_replacement(range(n), 3), key=lambda m: m[::-1])
    index = {m: j for j, m in enumerate(terms)}
    columns = [[index[tuple(sorted((i,) + m))] for m in pairs] for i in range(n)]
    cubics = []
    rows = primitive(exact)
    for row in rows:
        row = np.array([v % 101 for v in row], dtype=np.int64)
        # For B(x)+H(x)u=0 and t*u=-P(x), use t*B(x)-H(x)P(x).
        products = -(row[:n*rank].reshape(n, rank) @ recovered)
        products[0] += row[n*rank:]
        result = np.zeros(len(terms), dtype=np.int64)
        for cols, values in zip(columns, products, strict=True):
            result[cols] += values
        cubics.append(result % 101)
    def integral_cubic(j):
        row = np.array(rows[j], dtype=object)
        scale = lcm(*(int(v.q) for v in characteristic_zero))
        integral = np.array((scale*characteristic_zero).tolist(), dtype=object)
        coefficients = -(row[:n*rank].reshape(n, rank) @ integral)
        coefficients[0] += scale*row[n*rank:]
        result = np.zeros(len(terms), dtype=object)
        for cols, values in zip(columns, coefficients, strict=True):
            result[cols] += values
        result = [int(v) for v in result]
        content = gcd(*result)
        assert content % 101 and scale % 101
        return [v // content for v in result]

    return terms, np.array(cubics), integral_cubic


def chart_quadratic(terms, cubic, quadrics):
    witness = json.loads(Path(__file__).with_name('octic-1345-quadratic-witness.json').read_text())
    scale = witness['cubicScale']
    multiplier = witness['multiplier']
    weights = witness['quadraticWeights']
    assert scale and multiplier == 23 and len(weights) == 20
    pairs = list(combinations_with_replacement(range(31), 2))
    difference = {m: scale*v for m, v in zip(terms, cubic, strict=True)}
    for i, m in enumerate(pairs):
        key = tuple(sorted((multiplier,) + m))
        difference[key] -= sum(value*quadrics[j][i] for j, value in weights)
    assert all(0 in m for m, v in difference.items() if v)
    result = [difference[(0,) + m] for m in pairs]
    content = gcd(*result)
    result = [v // content for v in result]
    matrix = np.array([[v % 101 for v in row] for row in [*quadrics, result]], dtype=np.int64)
    assert len(algebra.echelon(matrix, prime=101)[1]) == 64
    return [(m, v) for m, v in zip(pairs, result, strict=True) if v]


def verify(output=None):
    fields = [f for f in monomial_fields(3, (0, 0, 0)) if f[0] in (1, 3, 4, 5)]
    terms, cubics, integral_cubic = cubic_consequences(fields)
    original = independent_rows(fields, 103)
    quadrics = integral_basis(original, 50, 1, prime=101)
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        source = Path(__file__).with_name('nonic_ordinary_rank.cpp')
        subprocess.run(['c++', '-O3', '-std=c++17', str(source), '-o', directory / 'rank'], check=True)
        reference, quotient = cubic_forms(quadrics, 31, directory, reverse_lex=True)
    assert reference == terms and (len(quadrics), quotient.shape) == (63, (5456, 3503))
    _, independent = algebra.echelon((cubics @ quotient % 101).T, prime=101)
    assert len(independent) == 1
    cubic = integral_cubic(independent[0])
    residue = np.array([v % 101 for v in cubic], dtype=np.int64)
    assert np.any(residue @ quotient % 101)
    sparse = [(term, value) for term, value in zip(terms, cubic, strict=True) if value]
    quadratic = chart_quadratic(terms, cubic, original)
    denominator, numerator, _ = load_lift()
    ds, ns, ks, multiples = ordinary_blocks(fields, denominator, numerator)
    zero_rows, _ = ordinary_equations((ds[1:], ns[1:], ks, multiples))
    zero = np.array([[v % 101 for v in row] for row in primitive(zero_rows)], dtype=np.int64)
    assert len(algebra.echelon(zero, prime=101)[1]) == len(zero) == 66
    if output is not None:
        output.write_text(json.dumps({'parameters': ['t', *fields], 'cubic': sparse,
                                      'quadratic_on_nonzero_t': quadratic}) + '\n')
    print(f'The nonzero-t chart gains a primitive {len(quadratic)}-term quadric. At t=0 there are 66 quadrics.')
    print(f'Five numerator directions yield a primitive {len(sparse)}-term cubic independent of all 1953 multiples.')

    return fields, quadrics, quadratic


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write the primitive cubic and its parameter labels as JSON.')
    verify(parser.parse_args().output)
