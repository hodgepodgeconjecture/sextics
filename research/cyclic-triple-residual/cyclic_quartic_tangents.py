"""Independent endpoint directions over F25 in degree two."""
from itertools import product

import numpy as np
import sympy as sp

from cyclic_quartic_planes import add, mul, power


def determinant_test():
    x, t, b, q, r = sp.symbols('x t b q r')
    y = x**2
    s0, t0 = 1 + t, x + y*t
    A = sp.Poly(s0**2 - t0**2, t).nth
    D = (s0*t0)**2 * (s0**2 + t0**2)
    E = sp.Poly(D*(b + q*t + r*t**2)**3, t).nth
    mat = sp.Matrix([[A(i) for i in range(3)],
                     [E(i) for i in range(3)],
                     [E(i) for i in range(10, 13)]])
    modulus = x**3 + x + 1
    for p in [A(0), A(2), x-y, sp.Poly(D, t).nth(0), sp.Poly(D, t).nth(6)]:
        assert not sp.Poly(p, x, modulus=5).rem(sp.Poly(modulus, x, modulus=5)).is_zero
    eqs = [E(3), E(9), mat.det()]
    # There is exactly one reduced point over the cubic field, namely st.
    gb = sp.groebner([modulus] + [f.subs(b, 1) for f in eqs], q, r, x,
                      modulus=5, order='lex')
    assert list(gb) == [q-x-1, r-x, modulus]
    gb = sp.groebner([modulus] + [f.subs({b: 0, r: 1}) for f in eqs], q, x,
                      modulus=5)
    assert list(gb) == [1]
    # b=r=0 is impossible by E(3) since D(0) is a unit.
    print('Determinant fiber at y=x^2 is the reduced point st.')


def coefficients():
    values = set()
    count = 0
    for v, x, y in product(range(1, 25), repeat=3):
        if mul(mul(v, x), y) != 4:
            continue
        if sorted(power(z, 6) for z in (v, x, y)) != [1, 4, 4]:
            continue
        count += 1
        values.add(power(mul(y, add(1, mul(v, power(y, 2)))), 3))
    assert count == 108
    assert values == {0, 1, 2, 3, 4, 5, 10, 15, 20}
    return sorted(values)


def sub(a, b):
    return add(a, mul(4, b))


def mm(a, b):
    """Product of matrices over F5[sqrt(2)] in the plane replay encoding."""
    a0, a1 = a % 5, a//5
    b0, b1 = b % 5, b//5
    return (a0@b0 + 2*(a1@b1)) % 5 + 5*((a0@b1 + a1@b0) % 5)


def invertible(M):
    for i in range(len(M)):
        idx = np.flatnonzero(M[i:, i])
        if not len(idx):
            return False
        j = i + idx[0]
        M[[i, j]] = M[[j, i]]
        mult = mul(M[i+1:, i, None], power(M[i, i], 23))
        M[i+1:] = sub(M[i+1:], mul(mult, M[i]))
    return True


def convolution(p, q):
    row = [0]*(len(p)+len(q)-1)
    for i, u in enumerate(p):
        for j, v in enumerate(q):
            row[i+j] = add(row[i+j], mul(u, v))
    return row


def resultant_test(x, y, m, di, dj):
    # m=M1(p)^3. Tensor the two endpoint algebras by Kronecker product.
    n = 6 if m else 3
    I = np.eye(n, dtype=np.int64)

    def tensor(a, b):
        return mul(a[:, None, :, None], b[None, :, None, :]).reshape(n*n, n*n)

    def endpoint(x, d, flip):
        a = sub(1, power(x, 2))
        z = add(x, power(x, 23))
        D = mul(power(x, 3), z)
        assert x and a and D
        if m:
            # (m/z)(d+d^5-2d^6) - (1-d+d^2)^3
            c = mul(m, power(z, 23))
            coeff = sub(mul(c, np.array([0, 1, 0, 0, 0, 1, 3])),
                        np.array([1, 2, 1, 3, 1, 2, 1]))
        else:
            # b0^3 + a^6/D, with d one of the two roots of 1-d+d^2
            coeff = np.array([mul(power(a, 6), power(D, 23)), 0, 0, 1])
        assert coeff[-1]
        T = np.eye(n, k=-1, dtype=np.int64)
        T[:, -1] = mul(mul(4, power(coeff[-1], 23)), coeff[:-1])
        if m:
            d = T
            b0 = mul(mul(power(a, 2), power(x, 23)), add(sub(I, T), mm(T, T)))
        else:
            d = mul(I, d)
            b0 = T
        assert invertible(b0.copy())

        def lift(w):
            return tensor(I, w) if flip else tensor(w, I)

        return a, lift(d), lift(b0), D

    a, d, b0, D0 = endpoint(x, di, False)
    b, g, b2, D6 = endpoint(y, dj, True)
    ss = [1, 2, 1]
    tt = [power(x, 2), mul(2, mul(x, y)), power(y, 2)]
    D = convolution(convolution(ss, tt), [add(i, j) for i, j in zip(ss, tt)])
    assert D[0] == D0 and D[6] == D6

    def quad(a, b, d, g, b0, b2, D):
        p5 = mm(mm(d, d), d)
        p5 = mm(p5, mm(d, d))
        t = mul(mul(mul(power(a, 5), b), m or 1), sub(add(p5, g), mul(2, mm(p5, g))))
        w = mm(b0, b0)
        return (mul(mul(3, D[0]), b0), mul(mul(3, D[1]), w),
                sub(mm(w, add(mul(D[2], b0), mul(mul(3, D[0]), b2))), t))

    A, B, C = quad(a, b, d, g, b0, b2, D)
    G, H, J = quad(b, a, g, d, b2, b0, D[::-1])
    U = sub(mm(A, J), mm(G, C))
    V = sub(mm(A, H), mm(G, B))
    W = sub(mm(B, J), mm(H, C))
    assert invertible(sub(mm(U, U), mm(V, W)))


if __name__ == '__main__':
    determinant_test()
    roots = [a for a in range(25) if add(sub(1, a), power(a, 2)) == 0]
    assert roots == [13, 18]
    for m in coefficients():
        for d, g in ([(0, 0)] if m else product(roots, repeat=2)):
            resultant_test(7, 8, m, d, g)
    print('All 8 degree-36 and 4 degree-9 resultants are units.')
