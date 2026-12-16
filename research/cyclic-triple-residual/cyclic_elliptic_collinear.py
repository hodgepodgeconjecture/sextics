"""Three collinear marks with an unramified mark at infinity.

Check the cubic identity, the change of variables and the finite ideals
in cyclic-elliptic-separate.md. Everything here is in characteristic five.
"""
import sympy as sp

from cyclic_elliptic_drop import check_identity

t, z, a, b, d, f, r, h, k, l, u, c, g, v, w = sp.symbols("t z a b d f r h k l u c g v w")
variables = (t, z, a, b, d, f, r, h, k, l, u, c, g, v, w)


def red(p):
    return sp.Poly(p, *variables, modulus=5).as_expr()


def coeff(p, j):
    return sp.Poly(p, t).nth(j)


def sections(o):
    n = 1-o*t
    m = sp.div(1-t*t, n, t)[0]
    assert (n*m-1+t**2).expand() == 0
    Y = 1-t**2
    B = f+r*t
    V = 1+b*t+d*t**2
    D = 1+h*t+k*t**2
    H = l+u*t
    T = sp.div(n*V**2-1, t, t)[0]
    return n, m, Y, V, B, D, H, T


def raw(o):
    n, m, Y, _, B, D, H, _ = sections(o)
    U = a+b*t+d*t**2
    L = D+z*H+c*z**2
    V = U+z*B+c*g*z**2
    correction = -a**2*(m+z*H+c*z**2)+o*v*t*(1+t)
    # The free tz coefficient in 2A changes only [t^0] in the middle row.
    original = n*L*V**2+t*V-z*t**3+correction
    T = sp.div(n*U**2-a**2, t, t)[0]
    C0 = (sp.div(n*U**2*D-a**2*m, t, t)[0]+o*v*(1+t)
          -Y*(2*U*B-c*g**2*t*m)+U)
    C1 = T*H-Y*(2*U*c*g+B**2-c*g**2*D)+B-t**2
    C2 = T-Y*(2*g*B-g**2*H)+g
    diff = original-t*(C0+C1*z+c*C2*z**2)
    assert sp.rem(diff, t*m+z*L, z).expand() == 0
    # In the g=0 case the unit condition a != 0 already suffices.
    eq = [coeff(p, i).subs(g, 0) for p, start in ((C0, 0), (C1, 1), (C2, 0))
          for i in range(start, 4)]
    assert list(sp.groebner(eq+[w*a-1], w, h, k, c, l, u, d, b, a, f, r, v,
                            modulus=5)) == [1]
    return C0, C1, C2


def normalized(o):
    n, m, Y, V, B, _, _, T = sections(o)
    D = a+h*t+k*t**2
    H = l+u*t
    C0 = (sp.div(n*V**2*D-a*m, t, t)[0]+o*v*(1+t)
          -Y*(2*V*B-c*t*m)+V)
    C1 = T*H-Y*(2*V*c*w+B**2-c*D)+B-t**2
    C2 = T-Y*(2*B/w-H/w**2)+1/w
    change = {b: a*b, d: a*d, h: h/a, k: k/a, l: l/a**2, u: u/a**2,
              g: a**2/w, c: c*w**2/a**3, v: a*v}
    for orig, target in zip(raw(o), (a*C0, C1, a**2*C2)):
        assert sp.cancel(orig.subs(change, simultaneous=True)-target) == 0
    T0, T1, T2, T3 = (coeff(T, j) for j in range(4))
    G = -T0-T2
    # Elimination from C2, then the sum of the odd terms of C1.
    assert sp.cancel(coeff(C2, 0)+coeff(C2, 2)+G-1/w) == 0
    assert sp.cancel(coeff(C2, 1)+coeff(C2, 3)-T1-T3) == 0
    odd = coeff(C1, 1)+coeff(C1, 3)
    assert sp.expand(odd-((T1+T3)*l-G*u+r)) == 0
    H0 = 2*w*B-w-w**2*(T0+T1*t)
    for j in (0, 1):
        assert sp.cancel(coeff(C2.subs({l: coeff(H0, 0), u: coeff(H0, 1)}), j)) == 0
    assert (coeff(H0, 1).subs(r, w*T1)-w**2*T1).expand() == 0
    C1 = (C1-T*H+T*H0).subs(r, w*T1)
    C0 = C0.subs(r, w*T1)
    assert red(coeff(C1, 1)-c*(h-2*b*w)) == 0
    return [red(q) for q in [w*G-1, T1+T3, *(coeff(C0, j) for j in range(4)),
                             h-2*b*w, coeff(C1, 2)]]


def check(o):
    eq = normalized(o)
    order = (v, h, f, k, a, c, w, b, d)
    if o:
        assert red(eq[1]-(b-d)*(b-d-2)) == 0
        cases = [(i, sign) for i in (0, 2) for sign in (1, -1)]
    else:
        cases = [(None, None)]
    for i, sign in cases:
        extra = [b-d-i, a**4-2*sign*v*k**2] if o else [v]
        gb = sp.groebner(eq+extra, *order, modulus=5, order="grevlex")
        assert gb.is_zero_dimensional
        print("Omitted", o, "b-d", i, "sign", sign, "finite ideal, basis size", len(gb))


if __name__ == "__main__":
    check_identity()
    check(0)
    check(1)
