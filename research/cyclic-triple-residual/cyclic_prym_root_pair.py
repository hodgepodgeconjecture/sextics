"""Test the difference of two line directions. Prepared with OpenAI Codex assistance."""
from itertools import combinations_with_replacement

import numpy as np
from flint import nmod_poly as Poly

from cyclic_prym_root_lines import array, check_input, equation, mat

P = 13
K = 5*pow(7, -1, P) % P
SEED = [12, 1, 9, 9, 0, 5, 6, 8, 4, 3, 11, 7, 0, 11, 6, 6, 5]
ORDER = 90


def incidence(y):
    return [equation([y[j]+z*y[j+i] for j in range(5)], z+z**3*y[i+5], K)
            for i in (5, 11) for z in range(1, 7)]


def base(y):
    return [equation(y[:5], 0, K)]


def coeff(values, degree):
    return np.array([int(v[degree]) for v in values], dtype=np.int64)


def jacobian(fun):
    return np.array([coeff(fun([Poly([u, int(i == j)], P)
                               for j, u in enumerate(SEED)]), 1)
                     for i in range(len(SEED))]).T


def update(values, step, n):
    for a, v in zip(values, step):
        a[n] = int(v) % P


def arc():
    def fun(y):
        return (incidence(y) + base(y) +
                [5*y[10]-11*y[16], y[1]-1, y[0]-12, y[2]-9])

    jac = mat(jacobian(fun), P)
    assert int(jac.det()) == 3
    solve = array(jac.inv())
    y = [Poly([u], P) for u in SEED]
    assert not any(fun(y))
    for n in range(1, ORDER):
        rhs = -coeff(fun(y), n)
        if n == 1:
            rhs[-2] = 1
        if n == 3:
            rhs[-1] = 1
        update(y, solve @ rhs, n)
    check = fun(y)
    t = Poly([0, 1], P)
    assert check[-2:] == [t, t**3]
    assert all(not v.truncate(ORDER) for v in check[:-2])
    return y


def interpolation(n, j):
    return array(mat([[pow(i, k, P) for k in range(n)] for i in range(n)], P).inv())[j]


LINEAR = interpolation(7, 1)
QUADRATIC = interpolation(13, 2)


def variation(fun, y, a, b):
    # Extract the coefficient in an independent variable, degree <=6 or <=12.
    if b is None:
        vals = [fun([u+i*v for u, v in zip(y, a)]) for i in range(7)]
        row = LINEAR
    else:
        vals = [fun([u+i*v+i*i*w for u, v, w in zip(y, a, b)]) for i in range(13)]
        row = QUADRATIC
    return [sum(int(c)*value[j] for c, value in zip(row, vals))
            for j in range(len(vals[0]))]


def flow(y):
    jac = mat(jacobian(incidence)[:, 5:], P)
    assert int(jac.det()) == 10
    solve = array(jac.inv())

    def fill(a, b=None):
        out = a if b is None else b
        for n in range(ORDER):
            rhs = -coeff(variation(incidence, y, a, b), n)
            update(out[5:], solve @ rhs, n)
        for fun in (incidence, base):
            assert all(not q.truncate(ORDER) for q in variation(fun, y, a, b))

    a = [y[i]-y[i+6] for i in range(5, 10)] + [Poly([], P) for _ in range(12)]
    fill(a)
    # b is the second Taylor coefficient, including the factor 1/2.
    b = [(a[i]-a[i+6])*pow(2, -1, P) for i in range(5, 10)]
    b += [Poly([], P) for _ in range(12)]
    fill(a, b)
    return a, b


def inv(a):
    return a.inverse_series_trunc(ORDER)


def cut(a):
    return a.truncate(ORDER)


def check_arc():
    y = arc()
    a, b = flow(y)
    c, g = inv(y[10]), inv(y[16])
    u, v = cut(a[10]*c), cut(a[16]*g)
    ell = v-u
    dell = cut(2*b[16]*g-v*v-2*b[10]*c+u*u)
    assert int(ell[0]) == 8 and int(dell[0]) == 3
    fac = cut((pow(6, -1, P)*u - dell*inv(ell))*inv(ell))
    columns = []
    for i in (0, 5, 11):
        for j, h in combinations_with_replacement(range(i, i+5), 2):
            poly = cut(y[j]*y[h])
            der = cut(y[j]*a[h]+y[h]*a[j])
            if i:
                poly = cut(poly*inv(y[i+5]))
                der = cut((der-a[i+5]*poly)*inv(y[i+5]))
            columns.extend([poly, cut(der*inv(ell)+fac*poly)])
    matrix = mat(np.array([coeff(columns, i) for i in range(ORDER)]), P)
    assert int(matrix.det()) == 8
    print("mod 13, arc and direction determinants 3 and 10, log derivatives 8 and 3")
    print("45 quadratic functions and their 45 transforms, determinant 8")


if __name__ == "__main__":
    check_input()
    check_arc()
