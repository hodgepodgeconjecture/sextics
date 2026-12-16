"""The totally ramified infinity cases of cyclic-elliptic-separate.md."""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import sympy as sp

from cyclic_elliptic_drop import check_identity
from cyclic_elliptic_separate import serialize

y, z, a, b, c, d, r, v, s, t, l, u = sp.symbols("y z a b c d r v s t l u")
x = y-s


def part(f, g):
    return sp.div(f, g, y)[0].expand()


def coeff(f, i):
    return sp.Poly(f, y).nth(i)


def red(f):
    return sp.Poly(f, a, b, c, d, r, v, s, t, l, u, modulus=5).as_expr()


def multiplication():
    U, p, C, D, E = sp.symbols("U p C D E")
    cubic = z**3+D*z-E
    N = U**2+2*E*p*C
    X = 2*U*p-2*D*p*C+E*C**2
    J = p**2+2*U*C-D*C**2
    assert sp.rem((U+p*z+C*z**2)**2-N-X*z-J*z**2, cubic, z).expand() == 0
    assert (C*X-p*J-(E*C**3-D*p*C**2-p**3)).expand() == 0


def separate(o):
    # The scalar, z and z^2 coefficients have bounds 3, 2, 2.
    # Use the full quadratic leading coefficient of z^2 in the frame.
    x, K, P, G = sp.symbols("x K P G")
    def part(f, g):
        return sp.div(f, g, x)[0].expand()

    def coeff(f, i):
        return sp.Poly(f, x).nth(i)

    order = (s, t, K, P, G, d, b, a)
    n = x-o
    m = part(x**3-x, n)
    Q, D = x*x+s*x+t, d*x+b
    p = P*Q+D
    H = G*x+K
    E = x*x+r*x+v
    A = a*part(x**4, n)-part(p*p, Q)-Q*H
    J = n*(A*Q+p*p+H*Q**2)-x**4*a*Q
    X = n*(A*p+2*H*p*Q+E*Q**2)-x**4*a*p-m*x**5
    N = (n*(A*A+8*E*p*Q)-2*a*x**4*A+4*a*a*m*x**3
         -(G**2-a*a+8*P)*m*x**5)
    assert sp.degree(J, x) <= 2 and sp.degree(X, x) <= 6 and sp.degree(N, x) <= 6
    r0 = r-coeff(X, 6)
    v0 = (v-coeff(X, 5)).subs(r, r0)

    def reduced(g):
        return sp.Poly(g.subs(v, v0).subs(r, r0), *order, modulus=5)

    assert reduced(coeff(X, 6)).is_zero and reduced(coeff(X, 5)).is_zero
    L = A+2*Q*(H-P**2)-4*P*D
    B = 2*Q*E-P*A
    eq = []
    for g in (Q*L-2*D**2, Q*B-D*A):
        h = sp.rem(g, m, x)
        eq.extend([coeff(h, 1), coeff(h, 0)])
    eq.extend(coeff(X, i) for i in (4, 3))
    eq.extend(coeff(N, i) for i in (6, 5, 4))
    eq.extend((A*L-2*D*B).subs(x, i) for i in (1, -1, 0) if i != o)
    assert (A*(Q*L-2*D**2)-2*D*(Q*B-D*A)-Q*(A*L-2*D*B)).expand() == 0
    return list(map(reduced, eq))


def repeated(j):
    m = x-j
    n = part(x**3-x, m)
    assert (m*n-x**3+x).expand() == 0
    p = b*y+t
    D = d*y+u
    E = y**2+r*y+v
    A = a*part(x**4, n)-part(p**2, y)+D*y
    J = n*(A*y+p**2-D*y**2)-a*x**4*y
    assert sp.degree(J, y) <= 2 and red(coeff(J, 2)-t**2-j*a) == 0
    phi = y**3*E-y**2*D*p-p**3-y*part(m*x**5, n)
    assert sp.degree(phi, y) <= 4
    r0, v0 = red(r-coeff(phi, 4)), red(v-coeff(phi, 3))
    assert not (r0.free_symbols | v0.free_symbols) & {r, v}
    eq = [red(coeff(phi, j)) for j in (2, 1)]
    if j == 0:
        f, g = [p.subs(t, 0) for p in eq]
        assert sp.gcd(f, g, s, modulus=5) == 1
        print("Repeated zero has no reduction with the imposed vanishing.")
        return
    b0 = red(2*t*t*b-eq[1])*3/t**2
    u0 = sp.cancel((u*t+eq[0]).subs(b, b0)/t)
    for g in eq:
        num, _ = sp.fraction(sp.cancel(g.subs(u, u0).subs(b, b0)))
        assert red(num) == 0
    assert red(eq[1].coeff(b)-2*t*t) == red(eq[0].coeff(u)+t) == 0
    scalar = (n*(A**2+8*E*p*y)-2*a*x**4*A+4*a**2*m*x**3
              -(d**2-a**2+8*b)*m*x**5)
    assert sp.degree(scalar, y) <= 5
    data = []
    for i in (5, 4, 3):
        g = red(coeff(scalar, i).subs({r: r0, v: v0}))
        g = sp.cancel(g.subs(a, -t**2).subs(u, u0).subs(b, b0))
        num, den = sp.fraction(g)
        assert den == t**sp.degree(den, t)
        data.append(red(num))
    assert red(data[0].subs(d, 0)+2*t**5) == 0
    resultants = [red(sp.resultant(data[0], g, d)) for g in data[1:]]
    assert sp.gcd(*resultants, t, s, modulus=5) == t**16
    print("Repeated sign has resultant gcd t^16 with t nonzero.")


if __name__ == "__main__":
    check_identity()
    multiplication()
    src = Path(__file__).with_name("cyclic_elliptic_separate.cpp")
    with TemporaryDirectory() as folder:
        exe = str(Path(folder)/"eliminate")
        subprocess.run(["g++", "-O3", "-std=c++17", "-DTOTAL", str(src), "-o", exe],
                       check=True)
        for i in (0, 1):
            data = serialize(separate(i))
            check = subprocess.run([exe], input=data, capture_output=True,
                                   text=True, check=True)
            assert check.stdout.splitlines()[-1] == "6 3003 0"
            print("Separate marks, omitted", i, "unit ideal through degree six.")
            repeated(i)
