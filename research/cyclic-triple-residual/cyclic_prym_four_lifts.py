"""Exact checks for four lifts of a line on a cyclic cover.

The weights use the marked root Z from the first sheet.  The trace here
is internal to the correspondence, before choosing a physical position.
Prepared with OpenAI Codex assistance.
"""

from itertools import product

import sympy as s

u = s.Symbol("u")


def at(f, a):
    return f.subs(u, a)


def inverse(g, line, points, lifts):
    """Interpolate a quadratic and a monic linear denominator."""
    h3 = [h**3 for h in lifts]
    mat = s.Matrix([[1, v, v*v, y] for v, y in zip(points, h3)])
    a0, a1, a2, c = mat.inv() * s.Matrix([v*y for v, y in zip(points, h3)])
    b = a0+a1*u+a2*u**2
    k = g-u*line**3
    num = b**2-(u-c)**2*line**3
    p = s.expand(u-s.exquo(num, k, u))
    d = p-2*c
    q = -c**2/d
    assert not p.has(u) and d*q*p*(p-q)*(c-q)*at(g, p)*at(g, q)
    assert a2*s.discriminant(b, u)*s.resultant(b, line, u)
    assert s.resultant(k, (u-c)*b, u)*at(k, p)
    f = (u-p)*g
    assert s.expand(b**2-f-d*(u-q)*line**3) == 0
    r = s.solve(line, u)[0]
    assert at(f, r)*at(b, q)*(r-q)
    y = at(b, r)
    # The Taylor polynomial of the quartic square root at r.
    first = at(f.diff(u), r)/(2*y)
    second = (at(f.diff(u, 2), r)/2-first**2)/(2*y)
    assert s.expand(b-y-first*(u-r)-second*(u-r)**2) == 0

    vectors = []
    for m in [u, s.Integer(1)]:
        # Differentiate the actual four lifted positions with g fixed.
        velocities, rhs = [], []
        for v, h in zip(points, lifts):
            dv = 3*v*h**4*at(m, v)/at(k.diff(u), v)
            dh = (at(line.diff(u), v)*dv+at(m, v))/(2*h)
            velocities.append(dv/(v*h))
            rhs.append(3*h*h*dh*(v-c)+(h**3-at(b.diff(u), v))*dv)
        t0, t1, t2, dc = mat.inv() * s.Matrix(rhs)
        db = t0+t1*u+t2*u**2
        dk = -3*u*line**2*m
        dn = 2*b*db+2*(u-c)*dc*line**3-3*(u-c)**2*line**2*m
        dp = -s.exquo(dn-(u-p)*dk, k, u)
        assert not dp.has(u)
        dq = (-2*c*dc-q*(dp-2*dc))/d
        def ratio(v):
            return at(line, v)/at(b, v)

        predicted = -ratio(p)*dp+(c-p)/(c-q)*ratio(q)*dq
        assert sum(velocities) == predicted
        # Check the interpolated differential before the trace.
        dl = 3*m+line*(dp-2*dc)/d
        rhs = ((ratio(p)*b-line)*dp/(u-p)+(line-ratio(q)*b)*dq/(u-q))
        assert s.cancel(dl-rhs) == 0
        vectors.append([dp, dq, predicted])
    mat2 = s.Matrix(vectors)
    assert mat2[:, :2].det()
    return mat2[:, 2]


def check_line():
    lifts = (1, 2, 3, 4)
    shift = sum(h*h for h in lifts)-1
    line = u+shift
    points = [s.Integer(h*h-shift) for h in lifts]
    g = s.expand(u*line**3-s.prod(u-v for v in points))
    assert g == u**3-186*u**2-12491*u-182000
    assert s.discriminant(g, u)*at(g, 0)
    values = {}
    for signs in product((1, -1), repeat=4):
        hs = [i*j for i, j in zip(lifts, signs)]
        values[signs] = inverse(g, line, points, hs)
    for signs in values:
        assert values[signs] == -values[tuple(-a for a in signs)]
    joint = sum((v for k, v in values.items() if k[0] == 1), s.zeros(2, 1))
    assert joint == s.Matrix([-28, 1])/15
    print("All 16 inversions, signed trace", list(joint))


def check_cusp():
    """Leading coefficients with the branch at infinity already removed."""
    h, d, c, a, y = s.symbols("h d c a y")
    i = s.I
    f = (u-h**3)*u*(u-1)
    r = d*h**2
    # y denotes the square root at r divided by h^2.
    assert s.cancel(at(f, r)/h**4-d*(d-h)*(d*h**2-1)) == 0
    root = i*d
    dy = at(f, r).expand().coeff(h, 5)/(2*root)
    first = s.cancel(at(f.diff(u), r)/(2*h**2*y))
    first0 = first.subs({h: 0, y: root})
    first1 = (first.diff(h)+dy*first.diff(y)).subs({h: 0, y: root})
    assert first0 == i and s.simplify(first1) == 0
    jet = s.expand(2*f.diff(u, 2)*f-f.diff(u)**2)
    c0 = s.cancel(at(jet, r)/(8*h**6*y**3)).subs({h: 0, y: root})
    assert s.simplify(c0-(4*d**3+1)/(8*i*d**3)) == 0
    assert dy+i == i/2
    # The limiting quadratic is i*u+c*u^2.  Its fourth contact value is q.
    q0 = (1-2*i*c)/c**2
    assert s.expand((i*u+c*u**2)**2-f.subs(h, 0)
                    -c**2*u**3*(u-q0)) == 0
    assert s.simplify((q0*c**2).subs(c, c0)*d**3+s.Rational(1, 4)) == 0
    # The leading coefficient of h times R(p) has a nonzero cube.
    cube = (-2*a*d/i)**3
    assert s.cancel(cube.subs(a**3, c**2).subs(c, c0)
                    -2*i/q0.subs(c, c0)) == 0
    print("Taylor limit and residue cube verified")


if __name__ == "__main__":
    check_line()
    check_cusp()
