"""Check the integer intersection test. Prepared with OpenAI Codex assistance."""

from itertools import product
from sympy import Poly, expand, series, symbols


def check_characters():
    a, b, z = symbols("a b z")

    def reduce_e(value):
        return Poly(value, z).rem(Poly(z**2+z+1, z)).as_expr().expand()

    # The generator of K uses a primitive sixth root, taken here as -z**2.
    z6 = -z**2
    assert reduce_e(z6**3) == -1
    assert reduce_e(z6**2) == z
    for i, j in product(range(6), range(3)):
        orbit_sum = reduce_e(sum(z6**(i*k) for k in range(6)))
        assert orbit_sum == (6 if i == 0 else 0)
        projection = reduce_e(orbit_sum * (2-z**j-z**(2*j)))
        assert projection == (18 if i == 0 and j else 0)

    traces = []
    for j in range(3):
        value = (a+b*z)*z**j
        traces.append(reduce_e(value + value.subs(z, z**2)))
    assert traces == [2*a-b, -a-b, -a+2*b]
    assert expand(6*186*(traces[0]-traces[1])) == 3348*a
    assert expand(6*186*(traces[2]-traces[1])) == 3348*b
    assert reduce_e((a+b*z)*(a+b*z**2)) == a**2 - a*b + b**2
    print("18 diagonal characters, mixed traces and norm passed")
    print("self test S1 - S0 = 3348 m, S2 = S1")


def check_intersections():
    t, h, k, u, v = symbols("t h k u v")
    tangent = series((1+t*h)**6/(1+6*t*h), t, 0, 4).removeO().expand()
    assert tangent == 1+15*h**2*t**2-70*h**3*t**3
    normal = series(tangent/(1-k*t+u*t**2+v*t**3), t, 0, 4)
    third = normal.removeO().expand().coeff(t, 3)
    assert third == k**3+15*k*h**2-70*h**3-2*k*u-v

    # Q dual is the relative dualizing sheaf minus its restriction to
    # the node locus. Here z = [Z] and w = i_* c1(N_{Z/M}).
    z, w = symbols("z w")
    qdual = 1+k*t+(k**2-2*u)*t**2/2+(k**3-3*k*u-3*v)*t**3/6
    expected = 1+k*t+k**2*t**2/2+k**3*t**3/6-z*t**2-(k*z-w/2)*t**3
    nodal = {u: z, v: k*z-w}
    assert expand(qdual.subs(nodal)-expected) == 0
    assert expand(third.subs(nodal)-third.subs({u: 0, v: 0})) == -3*k*z+w

    e, eta, beta, delta = symbols("e eta beta delta")
    ruled = third.subs({u: 0, v: 0, k: -2*eta, h: e*eta+beta})
    reduced = Poly(ruled, eta).rem(Poly(eta**2-delta, eta)).as_expr()
    pushed = expand(reduced).coeff(eta, 1)
    target = -(8+30*e**2+70*e**3)*delta-(30+210*e)*beta**2
    assert expand(pushed-target) == 0
    print("normal class, nodal correction and projective bundle formula passed")


if __name__ == "__main__":
    check_characters()
    check_intersections()
