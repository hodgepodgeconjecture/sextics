"""Direct K3 switch and curve ranks. Prepared with OpenAI Codex assistance."""
from math import gcd

import sympy as sp

B, L, C, D, a, t = sp.symbols("B L C D a t")
k = sp.Rational(5, 7)


def coefficients(c, d, v, scale=k):
    return (1+v*scale**2, scale*c*d+2*v*scale**2*(1+c)*d,
            scale*(c*d+d**3)+v*scale**2*(1+c)**2*d**2, c**6+d**6)


def octic(A, E, J, N):
    S, M = L**2+N, L**2+A
    return (J**2*E**2*L**2-4*S*E**3*L-4*J**3*M*L**2
            - 27*S**2*M**2+18*S*E*J*M*L)


def correspondence(args):
    A, E, J, N = args
    G = L**3+B**3*L**2+(A+E*B+J*B**2)*L+N*B**3

    def covariants(x):
        U = sp.expand(G.diff(x)**2-sp.Rational(3, 2)*G*G.diff(x, 2))
        V = sp.expand(2*G.diff(x)*U-3*G*U.diff(x))
        delta = sp.discriminant(G, x).expand()
        assert sp.expand(V**2-4*U**3+27*delta*G**2) == 0
        return U, V, delta

    U, V, d = covariants(L)
    H, I, e = covariants(B)
    assert sp.expand(e-L**2*octic(*args)) == 0
    T = sp.Poly(sp.cancel((U**3*e-H**3*d)/L**2), B, L, domain=sp.QQ)
    assert T.degree_list() == (18, 14)
    return G, U, V, d, H, I, e, T.as_expr()


def trace(data, direction, point):
    G, U, V, d, H, I, e, T = data
    if direction == 0:
        x, y = B, L
    else:
        x, y = L, B
        U, H, V, I = H, U, I, V

    def pol(q):
        return sp.Poly(q.subs(x, point), y, domain=sp.QQ)

    F = pol(T)
    assert F.degree() == (14, 18)[direction]
    Fx, Fy = pol(T.diff(x)), F.diff()
    for u in [Fy]+[pol(q) for q in (d, e, G, U, V, H, I, x, y)]:
        assert F.gcd(u).degree() == 0
    h = -Fx*pol(H)*pol(V)*sp.invert(Fy*pol(U)*pol(I), F) % F
    value = (h*Fy % F).nth(F.degree()-1)/F.LC()
    assert value == 6
    print(x, "=", point, "degree", F.degree(), "trace", value)


def second_minor():
    p = 1009
    args = coefficients(1, 2, 1+t, 5*pow(7, -1, p) % p)
    Q = sp.Poly(octic(*args), L, t, modulus=p)
    q = sp.Poly(Q.as_expr().subs(t, 0), L, modulus=p)
    b = sp.Poly(L, L, modulus=p)
    inv = sp.invert(b*q.diff(), q)
    numerator = sp.Poly(1, L, t, modulus=p)
    rows = []
    for j in range(8):
        F = sp.Poly(numerator.as_expr().subs(t, 0), L, modulus=p)
        for i in range(j, 0, -1):
            U = F*inv % q
            V = (F-b*U*q.diff()).exquo(q)
            correction = (b*U.diff()).mul_ground(6)+U.mul_ground(4)
            F = V+correction.mul_ground(pow(6*i-5, -1, p))
        assert F.degree() <= 7
        rows.append([int(F.nth(i)) % p for i in range(8)])
        numerator = (numerator.diff(t)*Q
                     - numerator*Q.diff(t).mul_ground((6*j+1)*pow(6, -1, p)))
    m = int(sp.Matrix(rows).det()) % p
    assert m == 170
    print("Independent degree-eight reduction minor", m)


def characters():
    for mult, genus, opposite in [([1]*12, 25, 9), ([1]*8+[2, 2], 19, 7)]:
        assert 2*genus-2 == -12+sum(6-gcd(6, x) for x in mult)
        assert sum(mult)//6-1 == 1
        assert sum(6-x for x in mult)//6-1 == opposite
    X = sp.Matrix([1/B, C/B, D/B])
    assert X.jacobian([B, C, D]).det() == -B**-4
    assert -B**-4*B**3*B**-4*B**6 == -B
    A, E, J, N = sp.symbols("A E J N")
    S, M = L**2+N, L**2+A
    expected = 2*E*J**2*L**2-12*S*E**2*L+18*S*J*M*L
    assert sp.expand(octic(A, E, J, N).diff(E)-expected) == 0
    print("Genera 25 and 19, character ranks 10 and 8, label u^4 T w")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    for example in (coefficients(1, 2, 1), (1, 2, 3, 4)):
        data = correspondence(example)
        for mark in (2, 3):
            for side in (0, 1):
                trace(data, side, mark)
    second_minor()
    characters()
