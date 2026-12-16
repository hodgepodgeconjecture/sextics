"""Test actual motions at a target-sensitive line of the fixed sextic.

The line has X1=i*T, X2=-S, Y1=0, Y2=e*S, with e^6=-9/7.
We work at its good reduction i=12,e=4 modulo 29.  Five equations
are solved formally, leaving two local Hilbert equations.  Fixing
the known one-dimensional motion gives a transverse two-variable test.
This is a local geometry calculation, not a certificate for the target.
"""
import argparse
import json
from pathlib import Path

import sympy as sp
import yaml
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent
P = 29
K = 5 * pow(7, -1, P) % P
C, E = 12, 4


class Jets:
    def __init__(self, degree):
        self.degree = degree

    def const(self, value):
        return {(0, 0): value % P} if value % P else {}

    def add(self, *polys):
        answer = {}
        for poly in polys:
            for exp, value in poly.items():
                answer[exp] = (answer.get(exp, 0) + value) % P
        return {exp: value for exp, value in answer.items() if value}

    def scale(self, poly, scalar):
        return {exp: value * scalar % P for exp, value in poly.items()
                if value * scalar % P}

    def mul(self, left, right):
        answer = {}
        for a, x in left.items():
            for b, y in right.items():
                exp = (a[0] + b[0], a[1] + b[1])
                if sum(exp) <= self.degree:
                    answer[exp] = (answer.get(exp, 0) + x * y) % P
        return {exp: value for exp, value in answer.items() if value}

    def power(self, poly, power):
        answer = self.const(1)
        for _ in range(power):
            answer = self.mul(answer, poly)
        return answer

    def binary_mul(self, left, right):
        answer = [{} for _ in range(len(left) + len(right) - 1)]
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                answer[i + j] = self.add(answer[i + j], self.mul(a, b))
        return answer

    def binary_power(self, poly, power):
        answer = [self.const(1)]
        for _ in range(power):
            answer = self.binary_mul(answer, poly)
        return answer


def equations(jets, pivots):
    """Original F coefficients, ascending powers of T at S=1."""
    x_shift, x_scale, w_shift, w_slope, a_slope = pivots
    one = jets.const(1)
    u, n = {(1, 0): 1}, {(0, 1): 1}
    coordinates = [
        [one, {}],
        [x_shift, jets.add(jets.const(C), x_scale)],
        [jets.add(jets.const(-1), w_shift), w_slope],
        [{}, one],
        [u, a_slope],
        [jets.const(E), n],
    ]
    answer = [{} for _ in range(7)]
    for powers, coefficient in TARGET_TERMS:
        term = [one]
        for coordinate, power in zip(coordinates, powers):
            if power:
                term = jets.binary_mul(term, jets.binary_power(coordinate, power))
        assert len(term) == 7
        answer = [jets.add(a, jets.scale(b, coefficient))
                  for a, b in zip(answer, term)]
    return answer


def encode(poly):
    return [[*exp, value] for exp, value in sorted(poly.items(),
                                                key=lambda item: (sum(item[0]), item[0]))]


def local_lengths(generators, maximum):
    """Lengths of k[[u,n]]/(g3,g4,(u,n)^(d+1)), computed exactly."""
    reports = []
    previous = 0
    for degree in range(maximum + 1):
        monomials = [(a, total - a) for total in range(degree + 1)
                     for a in range(total + 1)]
        index = {exp: i for i, exp in enumerate(monomials)}
        rows = []
        for generator in generators:
            order = min(map(sum, generator), default=maximum + 1)
            for multiplier in monomials:
                if sum(multiplier) + order > degree:
                    continue
                row = [0] * len(monomials)
                for exp, value in generator.items():
                    product = (exp[0] + multiplier[0], exp[1] + multiplier[1])
                    if sum(product) <= degree:
                        row[index[product]] = value
                rows.append(row)
        rank = nmod_mat(rows, P).rank() if rows else 0
        length = len(monomials) - rank
        reports.append({'degree': degree, 'monomials': len(monomials),
                        'relations': len(rows), 'rank': rank,
                        'length': length, 'hilbert_function': length - previous})
        previous = length
    return reports


def nilpotence_witness(generators, degree):
    """Display all identities m^degree subset (g3,g4)+m^(degree+1)."""
    monomials = [(a, total - a) for total in range(degree + 1)
                 for a in range(total + 1)]
    index = {exp: i for i, exp in enumerate(monomials)}
    columns, metadata = [], []
    for which, generator in enumerate(generators):
        order = min(map(sum, generator))
        for multiplier in monomials:
            if sum(multiplier) + order > degree:
                continue
            column = [0] * len(monomials)
            for exp, value in generator.items():
                product = (exp[0] + multiplier[0], exp[1] + multiplier[1])
                if sum(product) <= degree:
                    column[index[product]] = value
            columns.append(column)
            metadata.append([which, *multiplier])
    targets = [(a, degree - a) for a in range(degree + 1)]
    ncols = len(columns)
    matrix = nmod_mat([[column[i] for column in columns]
                       + [int(index[target] == i) for target in targets]
                       for i in range(len(monomials))], P)
    reduced, rank = matrix.rref()
    pivots = [next(j for j in range(ncols + len(targets)) if reduced[i, j])
              for i in range(rank)]
    assert all(j < ncols for j in pivots)
    combinations = []
    for t, target in enumerate(targets):
        vector = [0] * ncols
        for i, pivot in enumerate(pivots):
            vector[pivot] = int(reduced[i, ncols + t])
        assert all(sum(columns[j][i] * vector[j] for j in range(ncols)) % P
                   == int(index[target] == i) for i in range(len(monomials)))
        combinations.append({'target': target, 'multipliers':
                             [[*metadata[j], value] for j, value in enumerate(vector) if value]})
    return {'degree': degree, 'modulus': f'(u,n)^{degree + 1}',
            'identities': combinations}


def main(maximum, output, prime=29, c=12, e=4):
    global P, K, C, E
    P, C, E = prime, c, e
    K = 5 * pow(7, -1, P) % P
    global TARGET_TERMS
    zz = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    record = yaml.safe_load((ROOT.parents[1] / 'data/cyclic-triple-residual/instance.rec').read_text())
    F = sp.sympify(record['F'], locals=dict(zip(map(str, zz), zz)))
    assert record['q'] == 1 and sp.sympify(record['A']) == zz[0]**3 * zz[3]**3
    TARGET_TERMS = [(exp, int(coefficient.p) * pow(int(coefficient.q), -1, P) % P)
                    for exp, coefficient in sp.Poly(F, *zz).terms()]
    assert sp.isprime(P)
    assert pow(C, 6, P) == P - 1 and (7 * pow(E, 6, P) + 9) % P == 0
    S, T = sp.symbols('S T')
    line = [S, C * T, -S, T, 0, E * S]
    reduced = sp.Poly(7 * F.subs(dict(zip(zz, line))), S, T)
    assert all(int(value) % P == 0 for value in reduced.coeffs())

    # J for the five chosen pivots, recomputed by differentiating protected F.
    normal_coordinates = [1, 1, 2, 2, 4]
    normal_monomials = [S, T, S, T, T]
    row_indices = [0, 1, 2, 5, 6]
    columns = []
    for coordinate, monomial in zip(normal_coordinates, normal_monomials):
        derivative = sp.Poly(sp.diff(F, zz[coordinate]).subs(dict(zip(zz, line))) * monomial, S, T)
        columns.append([int(sp.numer(derivative.coeff_monomial(S**(6 - j) * T**j)))
                        * pow(int(sp.denom(derivative.coeff_monomial(S**(6 - j) * T**j))), -1, P) % P
                        for j in row_indices])
    J = nmod_mat([[columns[j][i] for j in range(5)] for i in range(5)], P)
    determinant = int(J.det())
    assert determinant
    inverse = J.inv()
    pivots = [{} for _ in range(5)]
    for degree in range(1, maximum + 1):
        jets = Jets(degree)
        residual = equations(jets, pivots)
        exponents = [(a, degree - a) for a in range(degree + 1)]
        for exp in exponents:
            rhs = [residual[row].get(exp, 0) for row in row_indices]
            for i in range(5):
                value = -sum(int(inverse[i, j]) * rhs[j] for j in range(5)) % P
                if value:
                    pivots[i][exp] = value
        check = equations(jets, pivots)
        assert all(not check[row] for row in row_indices)
    final = equations(Jets(maximum), pivots)
    remaining = [final[3], final[4]]
    lengths = local_lengths(remaining, maximum)
    result = {
        'prime': P, 'coupling': K, 'c': C, 'e': E,
        'line': ['S', 'c*T', '-S', 'T', '0', 'e*S'],
        'constant_relations': ['c^6+1=0', '7*e^6+9=0'],
        'fixed_transverse_slice': 'Y2=e*S+n*T (the coefficient of S is fixed)',
        'free_variables': ['u = Y1 coefficient of S', 'n = Y2 coefficient of T'],
        'pivot_variables': ['X1 coefficient of S', 'X1 coefficient of T minus c',
                            'X2 coefficient of S plus 1', 'X2 coefficient of T',
                            'Y1 coefficient of T'],
        'pivot_rows': row_indices, 'pivot_determinant': determinant,
        'jet_order': maximum, 'pivots': [encode(poly) for poly in pivots],
        'remaining_equation_T3': encode(remaining[0]),
        'remaining_equation_T4': encode(remaining[1]),
        'local_quotient_lengths': lengths,
        'isolated_slice_certified': any(row['hilbert_function'] == 0 for row in lengths),
        'checks': {'protected_record': 'PASS', 'original_line_incidence': 'PASS',
                   'five_equations_through_jet_order': 'PASS'},
        'scope': 'Finite-field local Hilbert-scheme computation. Interpret characteristic-zero geometry separately.'
    }
    plateau = next((row['degree'] for row in lengths if row['hilbert_function'] == 0), None)
    if plateau is not None:
        result['nilpotence_witness'] = nilpotence_witness(remaining, plateau)
    if output:
        Path(output).write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items()
                      if key not in {'pivots', 'remaining_equation_T3', 'remaining_equation_T4',
                                     'nilpotence_witness'}}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--order', type=int, default=5)
    parser.add_argument('--prime', type=int, default=29)
    parser.add_argument('--c', type=int, default=12)
    parser.add_argument('--e', type=int, default=4)
    parser.add_argument('--output')
    args = parser.parse_args()
    main(args.order, args.output, args.prime, args.c, args.e)
