"""Evaluate the two reflected source coefficients at fixed shapes.

Python 3.10+, python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from flint import nmod, nmod_mat, nmod_poly

from cyclic_prym_wave_reflection import discriminant, hessian, polarized


def verify(prime, seed, wanted):
    def num(i):
        return nmod(i, prime)

    def poly(a, b=0):
        return nmod_poly([a, b], prime)

    def inverse(p):
        assert p[0]
        return p.inverse_series_trunc(3)

    def interpolate(length):
        return nmod_mat([[j**i for i in range(length)] for j in range(length)], prime).inv()

    def fit(matrix, values, j):
        return sum(v*matrix[j, i] for i, v in enumerate(values))

    seven = interpolate(7)
    four = interpolate(4)
    z, s0, h0, c0, d0, l0, r0 = map(num, seed)
    center = [s0, h0, c0, d0, l0, r0, num(0)]
    k = num(5)/7
    w = z*z-4
    H, n = 1+2*k/w, k*k/w
    lam = k*k/(4*(1+n))

    def evaluate(motion):
        s, h, c, d, l, r, xi = [poly(a, b) for a, b in zip(center, motion)]
        values = []
        for U in range(7):
            u, x, g = U+d, U*s+c, U**2*h+l*U+r
            values.append((-g**3*z+x*g**2*k+u*g*k+u**6+x**6+1+x**2*u**2*n).truncate(3))
        C = [fit(seven, values, j) for j in range(7)]
        D, E = h+s*H, r+c*d*H+xi
        cubics = [(C[6], C[4]+D*D*i, C[2]+D*E*(2*i), C[0]+E*E*i) for i in range(4)]
        disc = [discriminant(*coeffs).truncate(3) for coeffs in cubics]
        a, b, c2, d3 = [fit(four, disc, i)*lam**i for i in range(4)]
        q0, q1, q2, q3 = a, b-3*a, c2-2*b+3*a, d3-c2+b-a
        scale = q0*inverse(q1)
        I = q2*scale*inverse(q1)
        J = q3*scale**2*inverse(q1)
        equations = [l+(c+s*d)*H, C[1], C[3], C[5], I, J]
        return equations, cubics, D, E, scale, q0

    def coefficients(v, degree):
        return [g[degree] for g in evaluate(v)[0]]

    initial = [coefficients([int(i == j) for i in range(7)], 1) for j in range(7)]
    matrix = nmod_mat(initial[:6], prime).transpose()
    solve = matrix.inv()

    def movement(target, velocity):
        b = [x-velocity*y for x, y in zip(target, initial[6])]
        return (solve*nmod_mat(6, 1, b, prime)).entries()+[num(velocity)]

    eps = movement([0]*6, 1)
    flat, cubics, D, E, scale, q0 = evaluate(eps)
    assert not any(f[0] for f in flat[:4]) and not any(f[1] for f in flat)
    I, J = flat[4][0], flat[5][0]
    assert J and 4*I**3-I**2-18*I*J+27*J**2+4*J

    # Differentiate both shape columns in xi by polarization.
    columns = []
    for i in (4, 5):
        v = movement([int(i == j) for j in range(6)], 0)
        combined = [x+y for x, y in zip(eps, v)]
        mixed = [x+y-a for x, y, a in zip(coefficients(eps, 2),
                                           coefficients(v, 2), coefficients(combined, 2))]
        correction = movement(mixed, 0)
        columns.append([poly(a, b) for a, b in zip(v, correction)])

    s, h, _, _, l = [poly(a, b) for a, b in zip(center[:5], eps[:5])]

    def spatial(column, U):
        ds, dh, dc, dd, dl, dr = column[:6]
        return ds*U+dc-s*dd, dh*U**2+dl*U+dr-(2*h*U+l)*dd

    jac = []
    for U in range(4):
        a, b = spatial(columns[0], U)
        c, d = spatial(columns[1], U)
        jac.append(a*d-c*b)
    j1, j3 = [fit(four, jac, i) for i in (1, 3)]
    assert j3[0]
    levels = [polarized(hessian(*q), E, D, j1, j3) for q in cubics]
    assert not (levels[0]-2*levels[1]+levels[2]).truncate(2)
    R = scale**4*inverse(q0)**5*lam**4/w**3
    assert R[0]
    K = [levels[0], scale*((levels[1]-levels[0])*lam-levels[0])]
    F, G = [v[1]+v[0]*R[1]/(6*R[0]) for v in K]
    # Graph with position and z flux both initially one.
    d = -6*G/5
    e = -18*F/11+4*I*d/(11*J)-3*d
    f = (e+I*d/J)/3
    assert 2+I+J and e+f+d
    result = tuple(map(int, (I, J, K[0][0], K[1][0], F, G, e, d, e+f+d)))
    print(prime, "shape, volume, source, lift and speed", result)
    assert result == wanted


if __name__ == "__main__":
    verify(31, (3, 1, 1, 27, 9, 29, 1), (2, 30, 22, 2, 3, 9, 19, 14, 30))
    verify(67, (3, 1, 2, 17, 58, 28, 18), (28, 64, 36, 11, 65, 42, 49, 30, 2))
