"""A second quartic pencil, three elliptic quotients and seven derivatives.

Python 3.10+, SymPy, NumPy, PyYAML and python-flint.
Prepared with OpenAI Codex assistance.
"""
from functools import lru_cache
from itertools import combinations_with_replacement

import sympy as s
from flint import nmod_mat, nmod_poly
from sympy.polys.rings import ring

from cyclic_prym_wave_targets import labels
from small_denominator_bound import polynomial


def check_pencil():
    u, v, T, x, w, Z, r, c = s.symbols("u v T x w Z r c")
    n, d, t, R, L, f, z = s.symbols("n d t R L f z")
    k = s.Rational(5, 7)
    old = sum(s.Rational(h, 7)*u**i*v**j*T**l*x**p*w**a
              for (i, j, l, p, _, a), h in polynomial.items())
    assert all((0, 0, 1, i, 5-i, 0) in labels for i in range(1, 5))
    jac = s.Matrix([u*w, w**2/u]).jacobian([u, w])
    assert s.cancel(jac.det()-3*w**2/u) == 0
    C0 = v**6+T**6+n+k*v*x*T**3
    m = -k*(v+T**3)/(2*c)
    q = (Z**3+(k*x+c**2)*Z+k*(T**3+v*x))/2
    Q = r**2/Z+q-c*r-m
    H = q**2-m**2-C0
    F = s.cancel(Q*(r**2/Z+q+c*r+m)-H)
    assert s.cancel(F.subs({r: u*w, Z: w**2/u, n: 1+x**6})-old) == 0
    assert s.cancel(H.diff(c)-2*c*Z*Q.subs(r, -m/c)) == 0
    assert s.cancel(F.diff(r)-2*Q.diff(r)*(c*r+m)-4*r*Q/Z) == 0

    # Set t = v/Z, L = T/Z and rho = 1/Z^2.
    P = k*x+d
    g = (k-2)*x-k/d
    A = k**2*(1-1/d)-4
    B = 2*k*(1+(P+g*t)*R)
    C = (1+(P+k*x*t)*R)**2-k*k/d*t*t*R**2-4*(t**6+n*R**3)
    G = A*L**6+B*L**3+C
    assert s.cancel(4*H.subs({v: Z*t, T: L*Z})/Z**6
                    - G.subs({R: Z**-2, d: c**2})) == 0
    assert s.cancel(Z*Z/Z**5+s.diff(Z**-2, Z)/2) == 0
    R0 = -1/(P+g*t)
    G0 = C.subs(R, R0)
    h0 = G0/C.diff(R).subs(R, R0)
    params = s.Matrix([B.diff(R)**2*h0**2/(G0*A),
                       C.diff(R, 2).subs(R, R0)*h0**2/(2*G0),
                       C.diff(R, 3)*h0**3/(6*G0)]).subs(n, 1+x**6)
    det = params.jacobian([x, d, t]).subs({x: 1, d: 1, t: 1}).det()
    assert int(det.p)*pow(int(det.q), -1, prime) % prime == 927

    lam = (f-1)/(4*k**2)
    chi = f-(4/k**2+1/d)*(f-1)
    assert s.cancel(1+4*A*lam-chi) == 0
    h = k*x+(f-1)*g
    j = k**2*(x**2-1/d)+(f-1)*g**2
    cubic = (f*(1+P*R)**2+2*h*t*R*(1+P*R)+j*t**2*R**2
             - 4*(n*R**3+t**6))
    assert s.cancel(cubic-C-lam*B**2) == 0
    scale = s.Matrix([4*n/(f*P**3), h/(P*f), j/(P**2*f)])
    a, b, e = scale
    norm = -a*r**3+(1+r)**2+2*z*b*v*r*(1+r)+e*z**2*v**2*r**2-v**6
    assert s.cancel((cubic.subs({R: r/P, t: z*v})/f-norm).subs(f, 4*z**6)) == 0
    assert s.cancel(norm.diff(n)+a*r**3/n) == 0
    scale = scale.subs(n, 1+x**6)
    M = scale.jacobian([x, d, f])
    M[:, 2] += s.diag(0, 1, 2)*scale/(6*f)
    assert M.subs({x: 1, d: 1, f: 4}).det() == -s.Rational(2642815, 84934656)
    print("Quartic pairs, four velocities and two dominant normalizations OK")


def sections():
    # Eliminate C and c, then use D^2 = B^3+1.
    A, B, b, D, v = s.symbols("A B b D v")
    c = b**2+3*A**2*B*(B**3+4)/(4*(B**3+1))
    C = 3*A*B**2/(2*D)-b
    X, Y = 1-D*v**3, C*v-1
    Q = (A**3*X**3+(Y+X)**2*Y+2*b*v*X*(Y+X)*Y
         + c*v**2*X**2*Y-v**6*Y**3)
    num = s.cancel(Q-(A*X+B*v**2*Y)**3).as_numer_denom()[0]
    assert s.rem(num, D**2-B**3-1, D) == 0
    print("Additional cube identities OK")


prime = 1009
S, a, b, c, v = ring("a,b,c,v", s.GF(prime))
l, m, d, o = -a, 1+2*b*v+c*v**2, 2*(1+b*v), 1-v**6
p = m*m*d*d-4*l*d**3-4*m**3*o+18*l*m*d*o-27*l*l*o*o
base = a, b, c
slots = [(), (0,), (1,), (2,), (0, 0), (0, 1), (0, 2)]


@lru_cache(None)
def jet(word):
    """6^i p^i times the derivative divided by the original differential."""
    if not word:
        return S.one
    g, u = jet(word[:-1]), base[word[-1]]
    return 6*g.diff(u)*p-(6*len(word)-5)*g*p.diff(u)


def at(h):
    for i, z in [(2, 3), (1, 5), (0, 8)]:
        h = h.evaluate(i, z)
    return nmod_poly([int(h.get((i,), 0)) for i in range(h.degree()+1)], prime)


def rows(polys, size):
    return nmod_mat([[int(h[i]) for i in range(size)] for h in polys], prime)


def binary(coeffs, X, Y):
    return sum(g*X**i*Y**(len(coeffs)-1-i) for i, g in enumerate(coeffs))


def elliptic():
    l0, m0, d0, o0, P = map(at, (l, m, d, o, p))
    assert P.degree() == 12 and P.gcd(P.derivative()) == 1
    H = [d0**2-3*o0*m0, m0*d0-9*o0*l0, m0**2-3*l0*d0]
    J = [2*d0*H[0]-3*o0*H[1], 4*m0*H[0]-d0*H[1]-6*o0*H[2],
         6*l0*H[0]+m0*H[1]-4*d0*H[2], 3*l0*H[1]-2*m0*H[2]]
    t = at(v)
    A = 261
    assert (A**3+8) % prime == 0
    points = [(t**0, t*0, A*t**0)]
    for B, D in [(186, 257), (307, 37)]:
        C = (3*A*B**2*pow(2*D, -1, prime)-5) % prime
        assert (D**2-B**3-1) % prime == 0
        assert (3*A**2*B*(B**3+4)-4*(3-25)*(B**3+1)) % prime == 0
        assert (12*A**2*(B**3+1)-12*(3-25)*B**2) % prime
        X, Y = 1-D*t**3, C*t-1
        points.append((X, Y, A*X+B*t**2*Y))

    gs, opposite = [], []
    for X, Y, Z in points:
        assert X.gcd(Y) == 1 and P.gcd(Z) == 1
        assert binary([o0, d0, m0, l0], X, Y) == Z**3
        h, j = binary(H, X, Y), binary(J, X, Y)
        assert j and j**2 == 4*h**3-27*P*Z**6
        g, rem = divmod((Z*h.derivative()-2*Z.derivative()*h)*P
                        - Z*h*P.derivative()/3, j)
        assert not rem and g.degree() <= 8
        gs.append(g)
        # Subtract d(u/(Z*Y_curve)) to remove the extra poles.
        u = t*0
        if Z.degree():
            assert Z.degree() == 3
            delta, inv, _ = (P*Z.derivative()).xgcd(Z)
            assert delta == 1
            u = (-g*h*inv) % Z
        h0, rem = divmod(g*h-P*(u.derivative()*Z-u*Z.derivative())
                         + u*Z*P.derivative()/6, Z**2)
        assert not rem and h0.degree() <= 12
        opposite.append(h0)
    assert rows(gs, 9).rank() == 3
    print("Three elliptic maps, minor", rows(gs, 3).det())
    return opposite


def basis(n, opposite):
    P, t = at(p), at(v)
    exact = [6*(t**i).derivative()*P-(6*n-5)*t**i*P.derivative()
             for i in range(12*n-9)]
    derivs = [at(jet(w))*P**(n-len(w)) for w in slots]
    extra = [h*P**(n-1) for h in opposite]
    all_rows = exact+derivs+extra
    assert all(h.degree() <= 12*n for h in all_rows)
    mat = rows(all_rows, 12*n+1)
    assert mat.det()
    more = [at(jet(w))*P**(n-len(w)) for i in range(n+1)
            for w in combinations_with_replacement(range(3), i) if w not in slots]
    assert rows(exact+derivs+more, 12*n+1).rank() == len(exact)+7
    print("Order", n, "basis determinant", mat.det(), "derivative rank 7")


if __name__ == "__main__":
    check_pencil()
    sections()
    extra = elliptic()
    for n in (2, 3):
        basis(n, extra)
