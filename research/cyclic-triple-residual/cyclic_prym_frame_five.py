"""Integral frame chart and leading volume over five.

Run with Python 3, SymPy and PyYAML. Prepared with OpenAI Codex assistance.
"""
from pathlib import Path

import sympy as sp
import yaml


def equivariance():
    U, V, a, b, c, d = sp.symbols('U V a b c d')
    left, right = a*U + b*V, c*U + d*V

    def phi(p):
        f = sp.Poly(p, U, V)
        return (U**2*f.nth(4, 2) + 3*U*V*f.nth(3, 3)
                + V**2*f.nth(2, 4))

    def zero(p):
        assert sp.Poly(p, a, b, c, d, U, V, modulus=5).is_zero

    for j in range(7):
        q = phi(U**(6-j)*V**j)
        change = q.subs({U: left, V: right}, simultaneous=True)
        zero(phi(left**(6-j)*right**j) - (a*d-b*c)**2*change)
    cubic = a*U**3 + b*U**2*V + c*U*V**2 + d*V**3
    H = (3*a*c-b**2)*U**2 + (9*a*d-b*c)*U*V + (3*b*d-c**2)*V**2
    zero(phi(cubic**2) + H)
    print('binary quotient and Hessian checked')


def system():
    xs = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    loc = dict(zip(map(str, xs), xs))
    root = Path(__file__).resolve().parents[2]
    record = yaml.safe_load((root/'data/cyclic-triple-residual/instance.rec').read_text())
    assert record['q'] == 1 and sp.sympify(record['A'], locals=loc) == xs[0]**3*xs[3]**3
    F = sp.sympify(record['F'], locals=loc)
    u, v, T, x, y, w = xs
    spatial = (u, v, x, y, w)
    L = u**3 + u*y*w + v*x*y
    M = F.subs(T, 0)
    assert sp.expand(F - M - T**6 - 5*L*T**3/7) == 0
    t, e = sp.symbols("t e")  # e^2 = 5
    a, b = sp.symbols('a0:5'), sp.symbols('b0:5')
    Z = 9*(1+t**3)
    sub = dict(zip(spatial, (i+t*j for i, j in zip(a, b))))
    G = M + 5*Z**2 + 5*e*Z*L/7
    raw = sp.Poly(G.subs(sub), t)
    eq = [raw.nth(i)/(5 if 2 <= i <= 4 else 1) for i in range(7)]
    jac = sp.Matrix(eq).jacobian(a+b)
    Q = [sp.Poly(G.diff(xi).subs(sub), t) for xi in spatial]
    C = sp.Poly(2*Z + e*L.subs(sub)/7, t)
    W = sp.Matrix(6, 6, lambda i, j: (C.nth(i-1) if i else 0) if not j
                  else Q[j-1].nth(i)/(5 if 1 <= i <= 4 else 1))
    return a+b+(e,), eq, jac, W


def at(values, variables, modulus):
    """Evaluate on integer pairs modulo 5^k with second coordinate multiplying e."""
    def evaluate(f):
        A = B = 0
        for powers, c in sp.Poly(f, *variables, domain=sp.QQ).terms():
            assert c.q % 5 != 0
            x, y = int(c.p)*pow(int(c.q), -1, modulus), 0
            for (a, b), n in zip(values, powers):
                for _ in range(n):
                    x, y = (x*a+5*y*b) % modulus, (x*b+y*a) % modulus
            A, B = A+x, B+y
        return A % modulus, B % modulus

    return evaluate


def lifting():
    variables, equations, jac, W = system()
    a = [0, 1, 2, 2, 1]
    b = [4, 2, 2, 0, 4]
    assert (a[1]*b[3]-a[3]*b[1]) % 5 != 0
    vx = (a[1]*b[2]+a[2]*b[1]) % 5
    assert vx == 1
    vals = [[x, 0] for x in a+b] + [[0, 1]]
    test = at(vals, variables, 5)
    assert all(test(f)[0] == 0 for f in equations)
    J0 = jac[:, :7].applyfunc(lambda f: test(f)[0])
    assert J0.det() % 5 == 4
    inv = J0.inv_mod(5)
    W0 = W.applyfunc(lambda f: test(f)[0])
    parts = [int(W0[j, 0]*W0.cofactor(j, 0)) % 5 for j in (1, 4)]
    assert parts == [3, 1] and W0.det() % 5 == 4
    assert (-729*vx*W0.det()) % 5 == 4
    print('seed minor 4, torus determinant terms', parts, 'rescaled volume 4')

    mod = 5**4
    value = at(vals, variables, mod)
    for level in range(1, 8):
        scale, digit = 5**(level//2), level % 2
        residual = [value(f)[digit] for f in equations]
        assert all(r % scale == 0 for r in residual)
        step = -inv*sp.Matrix([r//scale for r in residual])
        for i in range(7):
            vals[i][digit] += scale*(int(step[i]) % 5)
    assert all(value(f) == (0, 0) for f in equations)

    # Compare the original incidence determinant and its divided version.
    e = variables[-1]

    def scalar(f):
        x, y = value(f)
        return x + e*y

    def reduce(f):
        return tuple(int(k) % mod for k in
                     sp.Poly(f, e, domain=sp.ZZ).rem(sp.Poly(e**2-5, e)).all_coeffs())

    first = sp.Matrix(10, 2, lambda i, j: scalar(variables[i+5*j]) if i < 5 else 0)
    last = sp.zeros(5, 5).col_join(sp.eye(5))
    block = jac.applyfunc(scalar)*first.row_join(last)
    left = block.det(method='domain-ge')
    right = 135**2*scalar(W[1, 0])*W.applyfunc(scalar).det(method='domain-ge')
    assert not any(reduce(left-right))
    residue = 729*test(W[1, 0])[0]*int(W0.det()) % 5
    assert residue == 3 and reduce(left)[-1] % 125 == 25*residue
    print('lift and determinant checked modulo', mod, 'constant divided residue', residue)


if __name__ == '__main__':
    equivariance()
    lifting()
