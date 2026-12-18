"""Three moving positions in the projected wave system.

Python 3.10+, SymPy. Prepared with OpenAI Codex assistance.
"""
import sympy as s


A, B, C, v, l, n, m, M, chi = s.symbols("A B C v l n m M chi")
a, b, c, d = (s.symbols(t) for t in ("a0:3", "b0:3", "c0:3", "d0:6"))


def polynomial(values):
    return sum(x*v**r for r, x in enumerate(values))


def coefficients(f, length):
    g = s.Poly(f, v)
    assert g.degree() < length
    return [g.nth(i) for i in range(length)]


def check(f):
    assert s.cancel(f) == 0


def system():
    i = A**2 + 3*B*v
    j = 2*A**3 + 9*A*B*v + 27*(v**6 + C*v**2 + 1)
    p = (4*i**3-j**2)/27
    H = i*(2*i*j.diff(v)-3*i.diff(v)*j)
    h = v**3 + l*v**2 + n*v + m
    u = list(map(polynomial, (a, b, c, d)))
    V = u[-1]
    P = 12*polynomial(d[1:]) - 8*C*d[5]
    zeta = -27*chi*(v**2 + l*v + n)

    def change(f):
        return sum(t*f.diff(x) for t, x in zip(u, (A, B, C, v)))

    first = change(i) - P*i/3 - 9*chi*h*j.diff(v)/2 - zeta*j
    second = change(j) - P*j/2 - 81*chi*h*i*i.diff(v)/2 - 6*zeta*i**2
    check(change(p) - P*p - chi*h*H - (12*i**2*first-2*j*second)/27)
    check(v*zeta - 27*chi*m + 27*chi*h)
    equations = coefficients(first, 6) + coefficients(second, 6)
    equations.append(l*d[5]-d[4]-M)
    mat, rhs = s.linear_eq_to_matrix(equations, a+b+d+(chi,))
    delta = 4*A**2*m + 6*B*C + 9*B*l*m
    check(mat.det(method="domain-ge") + 1464114717117504*A*B**2*C*delta)
    leading = {d[5]: -81*m*chi/B, d[4]: 18*(2*A**2*m+3*B*C)*chi/B**2}
    for index in (4, 5):
        check(equations[index].subs(leading))
    check(equations[-1].subs(leading).subs(chi, -M*B**2/(9*delta)))
    print("Determinant and highest coefficients verified")
    return mat, rhs, (p, H, h, V, P)


def initial_jet(mat, rhs, data):
    # In this jet alone take constant input M = 1 near (1,2,3).
    seed = {A: 1, B: 2, C: 3, l: -6, n: 11, m: -6,
            c[0]: 0, c[1]: 0, c[2]: 1, M: 1}
    inverse = mat.subs(seed).inv()
    x = inverse*rhs.subs(seed)

    def partial(variable):
        return inverse*(rhs.diff(variable)-mat.diff(variable)*x).subs(seed)

    seed.update(dict(zip(a+b+d+(chi,), x)))
    p, H, h, V, P = (f.subs(seed).expand() for f in data)
    assert s.gcd(h, p) == 1 and x[-1] == -s.Rational(1, 1485)
    dx, dy = partial(A), partial(B)
    speeds = [V.subs(v, t)/t**2 for t in (1, 2, 3)]
    assert speeds == [-s.Rational(31, 180), -s.Rational(493, 495),
                      -s.Rational(7867, 1980)]
    print("Initial C speeds", speeds, "chi", x[-1])

    hc = s.rem(-V*h.diff(v)*s.invert(v**2, h), h, v)
    dh, remainder = s.div(v**2*hc+V*h.diff(v), h, v)
    assert remainder == 0
    du = polynomial(dx[:3]) + polynomial(dy[3:6])
    uc_c = (dh + P/6 + h - du - V.diff(v)).expand()
    assert s.degree(uc_c, v) <= 2
    # Check each pole separately, including the motion of h' in its residue.
    result = 0
    moments = [0, 0, 0]
    for t, speed in zip((1, 2, 3), speeds):
        def at(f):
            return f.subs(v, t)

        r = at(h.diff(v))
        check(at(hc) + speed*r)
        div = at(du+uc_c+2*v*speed)/r - t**2*at(hc.diff(v)+speed*h.diff(v, 2))/r**2
        check(6*div - at(P)/r)
        change = (sum(polynomial(g).subs(seed).subs(v, t)*data[0].diff(z).subs(seed)
                      for g, z in zip((a, b, c), (A, B, C))) + at(V)*p.diff(v))/r
        check(6*div*at(p) - at(change))
        result += (6*div*p - change)/(6*(v-t))
        for k in range(3):
            moments[k] += 27*x[-1]*seed[m]*t**k/(r*t)
    assert moments == [-27*x[-1], 0, 0]
    u = s.quo(V, h, v)
    check(result - p + u.diff(v)*p - u*p.diff(v)/6 + x[-1]*H/6)
    print("Three closed residues and projected polynomial identity at the initial jet")


if __name__ == "__main__":
    initial_jet(*system())
