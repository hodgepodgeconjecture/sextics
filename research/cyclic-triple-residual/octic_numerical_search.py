"""Reproduce the bounded numerical search on the invariant octic chart."""
from itertools import combinations_with_replacement

import numpy as np
from scipy.linalg import svd
from scipy.optimize import least_squares

from octic_equations import algebra, jacobian_blocks, load_lift, monomial_fields


def main():
    D, _, B = load_lift()
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    J, quadrics = jacobian_blocks(fields, D, B)
    coefficients = algebra.basis_matrix(J + quadrics).astype(float)
    left, singular, _ = svd(coefficients[:, :len(J)], full_matrices=False)
    assert singular[1423] > 1 and singular[1424] < 1e-9
    equations = left[:, 1424:].T @ coefficients[:, len(J):]
    # The affine coordinates below represent D_*/15000 + V(F).
    equations[:, 0] /= 15000 ** 2
    equations[:, 1:36] /= 15000
    _, singular, basis = svd(equations, full_matrices=False)
    assert singular[-1] > 1
    matrices = np.zeros((59, 36, 36))
    for i, (j, k) in enumerate(combinations_with_replacement(range(36), 2)):
        matrices[:, j, k] = matrices[:, k, j] = basis[:, i] / (1 + (j != k))

    def residual(z):
        v = np.r_[1, z]
        return (matrices @ v) @ v

    def jacobian(z):
        return 2 * (matrices @ np.r_[1, z])[:, 1:]

    def complex_residual(z):
        values = residual(z[:35] + 1j * z[35:])
        return np.concatenate([values.real, values.imag])

    def complex_jacobian(z):
        values = jacobian(z[:35] + 1j * z[35:])
        return np.block([[values.real, -values.imag], [values.imag, values.real]])

    rng = np.random.default_rng(7134)
    options = dict(method='lm', ftol=1e-13, xtol=1e-13, gtol=1e-13)
    best = float('inf')
    for i in range(48):
        if i < 24:
            start = rng.normal(size=35) if i else np.zeros(35)
            fit = least_squares(residual, start, jac=jacobian, max_nfev=1200, **options)
        else:
            fit = least_squares(complex_residual, rng.normal(size=70),
                                jac=complex_jacobian, max_nfev=1000, **options)
        best = min(best, np.linalg.norm(fit.fun))
        if best < 1e-10:
            print('Numerical candidate; exact verification required:', fit.x.tolist())
            break
    print('Starts:', i + 1, 'smallest observed normalized residual:', best)


if __name__ == '__main__':
    main()
