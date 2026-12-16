"""Bounded real and complex search using the full shared-numerator equations on specified invariant octic supports."""
import argparse
from functools import cache
from itertools import combinations_with_replacement

import numpy as np
from scipy import sparse
from scipy.linalg import lstsq
from scipy.optimize import least_squares

from octic_equations import algebra, load_lift, monomial_fields, ordinary_blocks, ordinary_columns
from octic_shear_pole_tests import independent_columns


@cache
def remainder(monomial):
    """Reduce by 7F, viewed as a polynomial of degree six in X2."""
    if monomial[2] < 6:
        return {monomial: 1.0}
    lead = (0, 0, 6, 0, 0, 0)
    base = algebra.sub(monomial, lead)
    out = {}
    for term, coeff in algebra.polynomial.items():
        if term != lead:
            for exp, value in remainder(algebra.add(base, term)).items():
                out[exp] = out.get(exp, 0.0) - coeff*value/algebra.polynomial[lead]
    return out


def supported_fields(support):
    return [f for f in monomial_fields(3, (0, 0, 0), remove_euler=len(support) == 6)
            if f[0] in support]


def system(support=(1, 3, 4, 5)):
    fields = supported_fields(support)
    denominator, numerator, _ = load_lift()
    ds, ns, _, _ = ordinary_blocks(fields, denominator, numerator)
    syzygies, multiples = independent_columns()
    nuisance, quadratic = ordinary_columns((ds, ns, syzygies, multiples))
    products = nuisance[len(multiples):]
    n, k = len(ds), len(syzygies)
    scale = np.ones(n)
    scale[0] = 1/15000
    pairs = list(combinations_with_replacement(range(n), 2))
    monomials = sorted({e for col in products+quadratic for m in col for e in remainder(m)})
    index = {m: i for i, m in enumerate(monomials)}
    size = len(index)
    assert k == 129
    if support == (1, 3, 4, 5):
        assert (size, n) == (1234, 31)

    def matrix(columns, scales):
        rows, cols, values = [], [], []
        for j, (col, factor) in enumerate(zip(columns, scales, strict=True)):
            for m, coeff in col.items():
                for e, v in remainder(m).items():
                    rows.append(index[e])
                    cols.append(j)
                    values.append(float(coeff)*v*factor)
        result = sparse.coo_matrix((values, (rows, cols)), shape=(size, len(columns))).tocsr()
        result.eliminate_zeros()
        return result

    M = matrix(products, np.repeat(scale, k))
    Q = matrix(quadratic, [scale[i]*scale[j] for i, j in pairs])
    rownorm = np.sqrt(np.asarray(Q.multiply(Q).sum(axis=1)).ravel())
    weights = sparse.diags(1/np.maximum(1.0, rownorm))
    M, Q = (weights @ M).tocoo(), (weights @ Q).tocoo()
    # Two indexings of M give the derivatives with respect to k and x.
    linear = sparse.coo_matrix((M.data, (M.row*k+M.col%k, M.col//k)), shape=(size*k, n)).tocsr()
    bilinear = sparse.coo_matrix((M.data, (M.row*n+M.col//k, M.col%k)), shape=(size*n, k)).tocsr()
    i, j = np.array(pairs)[Q.col].T
    symmetric = sparse.coo_matrix((np.r_[Q.data, Q.data],
                                  (np.r_[Q.row*n+i, Q.row*n+j], np.r_[j, i])),
                                 shape=(size*n, n)).tocsr()
    return linear, bilinear, symmetric


def search(support=(1, 3, 4, 5), *, zero_t=False):
    large = support != (1, 3, 4, 5)
    linear, bilinear, symmetric = system(support)
    n, k = linear.shape[1], bilinear.shape[1]
    rng = np.random.default_rng(134523)
    trials = 4 if large else 8
    if large:
        print('Support', support, 'rows', linear.shape[0] // k, 'parameters', n, flush=True)
    for trial in range(trials):
        anchor = 0 if large or trial % 2 else 23
        if zero_t:
            anchor = 1 + supported_fields(support).index((4, (0, 0, 0, 3, 0, 0)))
        free = np.delete(np.arange(n), [0, anchor] if zero_t else anchor)
        free_count = len(free)
        x0 = rng.normal(0, .15, n)
        x0[0], x0[23] = (-1)**(trial//2), 1
        if trial >= trials // 2:
            x0 = x0 + 1j*rng.normal(0, .15, n)
            x0[anchor] = 1

        if zero_t:
            x0[0], x0[anchor] = 0, 1
        elif large:
            x0[0] = 1

        def evaluate(w, derivative=False):
            x = x0.copy()
            x[free] = w[:free_count]
            v = w[free_count:]
            M = (linear @ x).reshape(-1, k)
            A = (symmetric @ x).reshape(-1, n)
            if derivative:
                return np.column_stack(((A+(bilinear @ v).reshape(-1, n))[:, free], M))
            return M @ v + 0.5*(A @ x)

        M = (linear @ x0).reshape(-1, k)
        A = (symmetric @ x0).reshape(-1, n)
        v = lstsq(M, -0.5*(A @ x0), lapack_driver='gelsy', cond=1e-12)[0]
        start = np.r_[x0[free], v]
        width = len(start)
        if np.iscomplexobj(start):
            def unpack(w):
                return w[:width] + 1j*w[width:]

            def residual(w):
                r = evaluate(unpack(w))
                return np.r_[r.real, r.imag]

            def derivative(w):
                J = evaluate(unpack(w), True)
                return np.block([[J.real, -J.imag], [J.imag, J.real]])
            start = np.r_[start.real, start.imag]
        else:
            residual = evaluate
            derivative = lambda w: evaluate(w, True)

        direction = np.cos(np.arange(len(start)))
        delta = 1e-5*direction
        assert np.allclose((residual(start+delta)-residual(start-delta))/2,
                           derivative(start) @ delta, rtol=1e-6, atol=1e-10)
        fit = least_squares(residual, start, jac=derivative, method='lm', max_nfev=100,
                            ftol=1e-12, xtol=1e-12, gtol=1e-12)
        endpoint = unpack(fit.x) if trial >= trials // 2 else fit.x
        x0[free] = endpoint[:free_count]
        print(f'Start {trial}, anchor {anchor}, evaluations {fit.nfev}, '
              f'15000*t={x0[0]}, x23={x0[23]}, residual={np.linalg.norm(fit.fun):.9g}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--support', choices=('1345', '01345', '12345', '012345'), default='1345')
    parser.add_argument('--zero-t', action='store_true',
                        help='Fix t=0 and the coefficient of Y0^3 in the Y1 component to one.')
    args = parser.parse_args()
    search(tuple(map(int, args.support)), zero_t=args.zero_t)
