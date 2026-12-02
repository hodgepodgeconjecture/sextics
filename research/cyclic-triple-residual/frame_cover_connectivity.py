"""Witnesses for geometric connectivity of the full fixed-cubic frame cover.

Uses the previously proved geometric incidence field, one irreducible cubic
fiber, and a smooth Q(i)-rational point of its root incidence. The argument
and the role of each specialization are explained in the companion note.
"""
import argparse
import json
import math
import time
from pathlib import Path
import numpy as np
import sympy as s
from source_root_chart import build
from algebraic_curve_model import model
from line_exactness import evaluate, inverse

ROOT = Path(__file__).resolve().parent


def search(raw, jac):
    p, kappa = 13, 10
    rng = np.random.default_rng(20261130)
    roots = [-1]*p
    for x in range(1, p):
        roots[x*x % p] = x
    inverses = np.array([0]+[pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    def product(a, b):
        out = np.zeros((a.shape[0], min(7, a.shape[1]+b.shape[1]-1)), dtype=np.int64)
        for i in range(a.shape[1]):
            for j in range(b.shape[1]):
                if i+j < 7:
                    out[:, i+j] += a[:, i]*b[:, j]
        return out % p
    def power(a, n):
        return np.column_stack([math.comb(n, i)*a[:, 0]**(n-i)*a[:, 1]**i
                                for i in range(n+1)]) % p
    checked = 0
    for batch in range(64):
        n = 8192
        values = rng.integers(0, p, size=(n, 6), dtype=np.int64)
        y, X, b = values[:, :2], values[:, 2:4], values[:, 4:6]
        B = power(X, 3)
        xb = product(X, b)
        B[:, 1:4] += xb
        B[:, 1:3] += y
        B %= p
        C = (power(X, 6)+power(y, 6)+power(b, 6)) % p
        C[:, 0] += 1
        C[:, 6] += 1
        term = product(power(X, 3), y)
        C[:, 1:6] += kappa*term
        term = product(product(power(X, 2), y), power(b, 2))
        C[:, 1:7] += kappa*term
        C[:, 3:6] += kappa*xb
        C %= p
        beta = kappa*B % p
        delta = (product(beta, beta)-4*C) % p
        w0 = np.array([roots[int(x)] for x in delta[:, 0]], dtype=np.int64)
        unit = w0 > 0
        reciprocal = inverses[(2*w0) % p]
        W = np.zeros((n, 4), dtype=np.int64)
        W[:, 0] = w0
        W[:, 1] = delta[:, 1]*reciprocal % p
        W[:, 2] = (delta[:, 2]-W[:, 1]**2)*reciprocal % p
        W[:, 3] = (delta[:, 3]-2*W[:, 1]*W[:, 2])*reciprocal % p
        valid = unit & np.all((product(W, W)-delta) % p == 0, axis=1)
        for row in np.flatnonzero(valid):
            for sign in [1, -1]:
                Z = (sign*W[row]-beta[row])*7 % p
                if Z[3] == 0 or any(sum(int(Z[j])*t**j for j in range(4)) % p == 0 for t in range(p)):
                    continue
                xi, a, K, slope, L, c = map(int, values[row])
                z, d, e, f = map(int, Z)
                point = [xi, a, slope, c, d, e, f, K, 1, L, z]
                assert all(evaluate(q, point, p) == 0 for q in raw)
                J = [[evaluate(q, point, p) for q in row[:7]] for row in jac]
                determinant = int(s.Matrix(J).det()) % p
                if determinant:
                    return {'prime': p, 'ordinary_samples_before_batch': checked,
                            'batch_index': batch, 'sample_index': int(row),
                            'incidence_point': point, 'cubic_ascending_coefficients': list(map(int, Z)),
                            'dependent_jacobian_determinant': determinant,
                            'all_cubic_values': [sum(int(Z[j])*t**j for j in range(4)) % p for t in range(p)],
                            'leading_coefficient': f}
        checked += n
    raise RuntimeError('No irreducible-cubic witness in the declared sample budget')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    start = time.monotonic()
    model()  # exact protected-target binding
    raw, jac, _ = build('X1')
    witness = search(raw, jac)
    t = s.Symbol('t')
    Z = sum(c*t**i for i, c in enumerate(witness['cubic_ascending_coefficients']))
    witness['discriminant_mod_13'] = int(s.discriminant(Z, t)) % 13
    assert witness['discriminant_mod_13'] != 0
    # Cubic irreducibility is independently checked by factorization.
    factors = s.factor_list(Z, modulus=13)[1]
    assert len(factors) == 1 and s.degree(factors[0][0], t) == 3 and factors[0][1] == 1
    witness['irreducible_cubic_check'] = 'PASS'

    seed = [s.I, 0, 0, s.I, 0, 0, 0, 0, 1, 0, 0]
    def exact(poly):
        return s.expand(sum(c*s.prod(v**e for v, e in zip(seed, ex)) for c, ex in poly))
    assert all(exact(q) == 0 for q in raw)
    J = s.Matrix([[exact(q) for q in row] for row in jac])
    determinant = s.simplify(J[:, :7].det())
    assert determinant != 0
    # At t=0, the additional root equation is z=0. The root incidence is
    # smooth there, with free local parameters K,L,t.
    direction = -J[:, :7].inv()*J[:, 7]
    assert direction[6] == -1  # derivative of the cubic leading coefficient f
    result = {
        'status': 'PASS', 'irreducible_cubic_witness': witness,
        'rational_root_incidence_point': {'field': 'Q(i)', 'ordinary_incidence_seed': list(map(str, seed)),
            'root_parameter_t': 0, 'eight_by_eight_root_jacobian_determinant': str(determinant),
            'leading_cubic_coefficient_derivative_in_K': str(direction[6]),
            'smooth_point_meets_the_finite_root_cover_component': 'PASS'},
        'prior_inputs': ['incidence-irreducibility.md: unique geometrically integral generic incidence component',
                         'incidence-irreducibility.md: simple discriminant divisor and degree-six Kummer extension'],
        'scope': 'The characteristic-zero connectivity conclusion also uses the normal local-ring specialization and smooth rational-point arguments in the companion note.',
        'seconds': round(time.monotonic()-start, 3)}
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
