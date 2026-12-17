"""Second fundamental form of the spatial frame image at a fixed parameter.

The seed is from cyclic-prym-frame-product.md. Arithmetic modulo 13, with
an independent check by evaluating the original equation over dual jets.
Requires SymPy. Prepared with OpenAI Codex assistance.
"""

from itertools import product

import sympy as sp


P = 13
K = 5*pow(7, -1, P) % P
t = sp.Symbol("t")
h0 = sp.Matrix([12, 1, 8, 3, 10])
h1 = sp.Matrix([7, 2, 11, 12, 10])
h = h0 + t*h1


def equation(vector):
    u, v, x, y, w = vector
    cubic = 9*(1+t**3)
    return (cubic**2 + K*cubic*(u**3+u*y*w+v*x*y)
            + sum(a**6 for a in vector)
            + K*(u**3*v*x*y+u**2*x*y*w**2+u*v*y**3*w))


def reduce_matrix(m):
    return m.applyfunc(lambda x: int(x) % P)


def coeff(m, j):
    return m.applyfunc(lambda x: int(sp.Poly(x, t, modulus=P).nth(j)) % P)


def curvature():
    variables = sp.Matrix(sp.symbols("u v x y w"))
    F = equation(variables)
    line = dict(zip(variables, h))
    assert sp.Poly(F.subs(line), t, modulus=P).is_zero
    E = sp.kronecker_product(sp.eye(5), sp.Matrix([[1, t]]))
    grad = sp.Matrix([F.diff(x) for x in variables]).subs(line)
    hessian = sp.hessian(F, variables).subs(line)
    jac = sp.Matrix.vstack(*[coeff(grad.T*E, j) for j in range(7)])
    assert jac[:, :7].det() % P == 11
    inverse = jac[:, :7].inv_mod(P)
    tangent = reduce_matrix((-inverse*jac[:, 7:]).col_join(sp.eye(3)))
    assert reduce_matrix(jac*tangent).is_zero_matrix
    D = E*tangent
    M = reduce_matrix(h.row_join(D).subs(t, 1))
    normal = reduce_matrix(sp.Matrix([[
        (-1)**i*M.extract([j for j in range(5) if j != i], range(4)).det()
        for i in range(5)]]))
    assert normal == sp.Matrix([[8, 2, 10, 4, 3]])
    assert reduce_matrix(normal*M).is_zero_matrix
    speed = int((normal*h1)[0]) % P
    assert speed != 0

    rhs = [coeff(D.T*hessian*D, j) for j in range(7)]
    second = [reduce_matrix(sum((-inverse[i, j]*rhs[j] for j in range(7)),
                                sp.zeros(3))) for i in range(7)]
    second += [sp.zeros(3)]*3
    w = normal*E.subs(t, 1)
    form = reduce_matrix(sum((w[i]*second[i] for i in range(10)), sp.zeros(3)))
    assert form == sp.Matrix([[3, 3, 4], [3, 12, 2], [4, 2, 8]])
    assert form.det() % P == 8
    print("Frame minor, normal, transverse speed", 11, normal.tolist()[0], speed)
    print("Second fundamental form", form.tolist(), "determinant", int(form.det()) % P)
    check_jets(E, tangent, second, form, normal)


def check_jets(E, tangent, second, form, normal):
    # Along each tangent solve through order two, now testing by direct
    # sextic substitution. Seven values of t suffice for the binary form.
    a = sp.Symbol("a")
    for values in product(range(2), repeat=3):
        direction = sp.Matrix(values)
        acc = sp.Matrix([(direction.T*b*direction)[0] for b in second])
        delta = E*(a*tangent*direction + a**2*pow(2, -1, P)*acc)
        assert (int((normal*delta.subs(t, 1).diff(a, 2))[0])
                - int((direction.T*form*direction)[0])) % P == 0
        for j in range(7):
            polynomial = equation((h+delta).subs(t, j)).subs(t, j)
            assert sp.rem(polynomial, a**3, a, modulus=P) == 0
    print("All eight binary directions pass seven evaluations through order two")


if __name__ == "__main__":
    curvature()
