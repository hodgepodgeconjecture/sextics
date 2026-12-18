"""First normal motion tests. Prepared with OpenAI Codex assistance."""

from itertools import product
from math import comb


def plane(d):
    return comb(d+2, 2) if d >= 0 else 0


def curve(d):
    # A smooth plane sextic. The canonical bundle is O(3).
    return plane(d)-plane(d-6), plane(3-d)-plane(-3-d)


def bundle(n, a, b):
    # H^0, H^1, H^2 on the join resolution for n nonnegative.
    assert n >= 0
    h0 = h1 = h2 = 0
    for i in range(n+1):
        x, y = curve(a+i)
        z, t = curve(b+n-i)
        h0 += x*z
        h1 += x*t+y*z
        h2 += y*t
    return h0, h1, h2


def join():
    assert bundle(0, 0, 0)[2] == 100
    assert bundle(2, 2, 2)[2] == 1
    assert bundle(4, 4, 4)[2] == 0
    # The (3,3) piece of the equation is the only possible contributor
    # to H^2(O) from H^2(L). In a dual basis it picks out u^3 x^3.
    cubics = list(product(range(4), repeat=3))
    cubics = [t for t in cubics if sum(t) == 3]
    products = list(product(cubics, repeat=2))
    row = [int(a == b == (3, 0, 0)) for a, b in products]
    assert len(row) == 100 and sum(row) == 1
    # G_n = Q_0^vee K_Y L^n. For n >= 3 all base degrees exceed 3,
    # and all relative degrees are nonnegative, increasing with n.
    for n in range(2, 7):
        pieces = [(2*n+2, 2*n-1, 2*n-1)]
        pieces += [(2*n-3, 2*n+3+i, 2*n+7-i) for i in (0, 4)]
        for piece in pieces:
            _, h1, h2 = bundle(*piece)
            assert h2 == 0
            if n >= 3:
                assert min(piece[1:]) > 3 and h1 == 0
    print("Split H^2 dimensions 100 1 0. First restriction rank 99, second 100.")


def fixed():
    # Line (u,v,T,x,y,w)=(s,ct,-s,t,0,es).
    # Integer exponent pairs on the line, retaining c and e formally.
    from sympy import QQ, Poly, diff, expand, groebner, symbols

    u, v, T, x, y, w, s, t, c, e = symbols('u v T x y w s t c e')
    k = QQ(5, 7)
    F = sum(z**6 for z in (u, v, T, x, y, w)) + k*(
        (u**3+u*y*w+v*x*y)*T**3+u**3*v*x*y+u**2*w**2*x*y+u*v*y**3*w)
    line = {u:s, v:c*t, T:-s, x:t, y:0, w:e*s}
    ideal = groebner([c**6+1, e**6+QQ(9, 7)], c, e, s, t, domain=QQ)

    def on_line(z):
        return expand(ideal.reduce(expand(z.subs(line)))[1])

    assert on_line(F) == 0
    normal = [on_line(diff(F, z)) for z in (v, T, y, w)]
    assert normal == [6*c**5*t**5, -QQ(27, 7)*s**5,
                      expand(k*(e**2*s**4*t-e*s**5)), 6*e**5*s**5]
    # The first two columns generate the pure powers, the third adds
    # s^4 t. The coefficients used are units for every choice of roots.
    assert on_line(c*(-c**5)) == 1 and on_line(e*(-QQ(7, 9)*e**5)) == 1
    basis = [t**5, s**5, s**4*t]
    shifts = {expand(z*b) for z in (s, t) for b in basis}
    assert len(shifts) == 5 and on_line(u**3*x**3) not in shifts
    assert all(Poly(m, s, t).coeff_monomial(s**3*t**3) == 0 for m in shifts)
    assert on_line(u**3*x**3) == s**3*t**3
    # The plane binary part on y=w-eu=0 has simple roots.
    h = Poly(7*T**6+5*u**3*T**3-2*u**6, T)
    assert h.gcd(h.diff()).degree() == 0
    print("Protected line image rank 5, augmented rank 6.")


if __name__ == "__main__":
    join()
    fixed()
