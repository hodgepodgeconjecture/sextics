"""Checks for cyclic-prym-logarithm.md.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""

import sympy as sy


def zero(f):
    assert sy.cancel(f) == 0, f


def symbolic():
    a, b, j = sy.symbols("a b j")
    k = sy.Rational(5, 7)
    c = 1/k-a-b
    shape = sy.Matrix([b**6*j**3/(a**2*c**3), a**2+k*(a*c+b*c/j+b**2*j),
                       c**3*(j**3+j**(-3))])
    J = shape.jacobian((a, b, j)).subs({a: 1, b: 1, j: 1})
    assert J.det() == sy.Rational(760, 7)

    h = sy.Symbol("h")
    t = -4*h**3*(h**3+1)
    A, B1 = 18*t*(t-1), 15*t-6
    w = 1/(3*h**2*(2*h**3+1))

    def dot(f):
        return f.diff(h)/t.diff(h)

    G = h**2
    zero(A*dot(dot(G))+B1*dot(G)-G)
    zero(dot(dot(A*w))-dot(B1*w)-w)
    zero(A*w-24*h*(h**3+1)*(2*h**3+1))
    zero(B1*w-dot(A*w)-4*h)
    zero((B1*w-dot(A*w))*G+A*w*dot(G)+4)
    # Divide the complementary value by 4 H_0 G and set H_0^3=-1-h^3.
    zero(1+6*(-h**3)*(-1-2*h**3)*dot(G)/G)

    v, l, B, C, N = sy.symbols("v l B C N")
    t = 4*(v**6+B*v**3+C+N/v**3)
    D = t.diff(v)
    s = t.subs(v, l)
    A, B1 = 18*t*(t-1), 15*t-6
    zero((21*t-12)*(t-s)-A+18*s*(s-1)-(3*t-18*s+6)*(t-s))
    q = (t-s)/(v-l)
    ds = sy.Matrix([s.diff(x) for x in (B, C, N, l)])
    u = (sy.Matrix([4*v**3, 4, 4/v**3, D])-ds)/(v-l)

    def project(f):
        R = sy.Poly(sy.cancel(v**4*f), v)
        return sum(r*v**(i-4) for (i,), r in R.terms() if (i-4) % 3 == 1)

    zero(project(q)-4*(-N*v**(-2)/l**2+(l**4+B*l)*v+l*v**4))
    for f, goal in zip(u, (l*v, 0, -v**(-2)/l**2,
                           3*N*v**(-2)/l**3+(6*l**3+3*B)*v+6*v**4)):
        zero(project(f)-4*goal)
    for i in (-2, 1, 4):
        f = v**i
        F = v*f/(i+1)
        zero(D*(A*(F.diff(v)/D).diff(v)/D+B1*F.diff(v)/D-F)
             - (A*f/D).diff(v)-(12-21*t)*f+D*F)
    print("Jacobian 760/7, adjoint, residues, projections and regular correction")


p = 1009
B, C, N = 2, 3, 5
exponents = (-5, -2, 1, 4, 7, 10)
points = [(44, 481), (45, 918), (53, 804), (57, 974), (58, 591), (59, 519)]


def inv(n):
    return pow(int(n), -1, p)


def pencil(v):
    a = 4*(pow(v, 6, p)+B*pow(v, 3, p)+C+N*pow(v, -3, p)) % p
    d = 4*(6*pow(v, 5, p)+3*B*pow(v, 2, p)-3*N*pow(v, -4, p)) % p
    e = 4*(30*pow(v, 4, p)+6*B*v+12*N*pow(v, -5, p)) % p
    return a, d, e


def correction(v, row):
    t, D, _ = pencil(v)
    f = sum(r*pow(v, i, p) for r, i in zip(row, (-2, 1, 4)))
    F = sum(r*pow(v, i, p)*inv(i) for r, i in zip(row, (-1, 2, 5)))
    return ((12-21*t)*f-D*F) % p


def target():
    # Normalize cj to one. Check the displayed critical solution and all
    # six output coefficients by a Laurent identity after clearing D^2.
    v = sy.Symbol("v")
    t = 4*(v**6+B*v**3+C+N/v**3)
    D = t.diff(v)
    row = (263, 61, 387)
    r = sum(u*v**i for u, i in zip(row, (-2, 1, 4)))
    f = 18*t*(t-1)*r+18*v**(-2)
    assert sy.Poly(sy.expand(f*v**8), v, modulus=p).rem(
        sy.Poly(sy.expand(D*v**4), v, modulus=p)).is_zero
    coeff = (0, 91, 826, 288, 590, 978)
    for x in range(1, 44):
        _, d, e = pencil(x)
        left = (int((f.diff(v)*v**9).expand().subs(v, x))*pow(x, -9, p)*d
                - int((f*v**8).expand().subs(v, x))*pow(x, -8, p)*e)
        right = sum(u*pow(x, i, p) for u, i in zip(coeff, exponents))
        assert (left-d**2*(right-correction(x, row))) % p == 0
    print("Normalized target", coeff)


def motion(l, h, i, dl):
    s, D0, _ = pencil(l)
    assert s not in (0, 1) and D0 and (s+4*h**3*(h**3+1)) % p == 0
    ds = (4*pow(l, 3-3*i, p)+D0*dl) % p
    G = h**2 % p
    G1 = -inv(6*h*(2*h**3+1)) % p
    G2 = (G-(15*s-6)*G1)*inv(18*s*(s-1)) % p

    # Directly use (4), including the two derivatives of log(v-l).
    def raw(x):
        t, D, D1 = pencil(x)
        A = 18*t*(t-1)
        L = -(4*pow(x, 3-3*i, p)*inv(D)+dl)*inv(x-l)
        kappa = inv(D*(x-l))
        kappa1 = -D1*inv(D**3*(x-l))-kappa**2
        K1 = ((14*t+s-6)*G1-G)*L-G2*ds*((2*A+(15*t-6)*(t-s))*kappa
                                            +A*(t-s)*kappa1)
        return D*K1 % p

    Q = [-4*N*inv(l**2), 4*(l**4+B*l), 4*l]
    U = [12*N*inv(l**3)*dl-4*inv(l**2)*(i == 2),
         4*((6*l**3+3*B)*dl+l*(i == 0)), 24*dl]
    R = [G2*ds*q % p for q in Q]
    P = [((G+(6-s)*G1)*u+((6-18*s)*G2-14*G1)*q*ds) % p for u, q in zip(U, Q)]
    J = [(-14*G1*u+3*r) % p for u, r in zip(U, R)]

    def value(x):
        t, D, D1 = pencil(x)
        f = sum((u+t*w)*pow(x, k, p) for u, w, k in zip(P, J, (-2, 1, 4)))
        z = sum(r*pow(x, k, p) for r, k in zip(R, (-2, 1, 4)))
        z1 = sum(k*r*pow(x, k-1, p) for r, k in zip(R, (-2, 1, 4)))
        derivative = ((36*t-18)*z+18*t*(t-1)*(z1*D-z*D1)*inv(D**2)) % p
        check = sum(inv(e)*raw(x*e % p) for e in (1, 374, 634))*inv(3)
        assert (check+derivative-f) % p == 0
        return (f+correction(x, R)) % p

    Y = sy.Matrix([[pow(x, k, p) for k in exponents] for x in range(1, 7)])
    data = sy.Matrix([value(x) for x in range(1, 7)])
    co = (Y.inv_mod(p)*data) % p
    for x in range(7, 44):
        assert (sum(u*pow(x, k, p) for u, k in zip(co, exponents))-value(x)) % p == 0
    return co


def cross(a):
    x, y, z = a
    return sy.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def interpolation():
    assert all(pow(e, 3, p) == 1 for e in (1, 374, 634))
    maps = []
    for n, (l, h) in enumerate(points):
        dl = (0, 0, 0) if n < 4 else (1, n, n**2)
        maps.append(sy.Matrix.hstack(*(motion(l, h, i, dl[i]) for i in range(3))))
    first = sy.Matrix.hstack(*maps[:2])
    second = sy.Matrix.hstack(*(sy.Matrix.vstack(*(cross(M.row(i)) for i in range(6)))
                                for M in maps))
    assert first.det() % p == 1003
    assert second.det() % p == 911
    print("Sizes 6 and 18, determinants modulo 1009", first.det() % p, second.det() % p)


if __name__ == "__main__":
    symbolic()
    target()
    interpolation()
