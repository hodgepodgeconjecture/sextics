"""Three shared zeros in one fiber, cyclic-elliptic-fiber.md.

All elimination is over F_5 or its indicated quadratic extension. The
sextic reduction is checked against the original instance on entry.
"""
from itertools import combinations

import numpy as np
import sympy as sp

from cyclic_elliptic_drop import check_identity, solve


s, t, z, u, q, v, a, b, c = sp.symbols("s t z u q v a b c")
R = s*t*(s**2-t**2)
G = u**3*q**3-u**4*v*q+u*q*(u**2-q**2)*v**2
DIRECTIONS = [(s,c), (t,a), (s-t,a+b+c), (s+t,a-b+c)]


def coeff(f, n):
    F = sp.Poly(f, s, t)
    return [F.nth(i, n-i) for i in range(n+1)]


def reduction(f):
    return sp.Poly(f, a,b,c, modulus=5).as_expr()


def cubic_family():
    # Shift z so v = z^2 + P. Here H is the coefficient of z^2 in the cubic.
    h, r, l, p, k = sp.symbols("h r l p k")
    H = h*s+b*t
    Z = p*s**2+r*s*t+k*t**2
    P = Z-H**2
    E = s**2+t**2
    f = (z+H)*(z**2+H**2+2*P-E)-2*l*s*E
    V = z**2+P
    L = (p**2-p)*s+(2*p*r-r)*t+2*l*(z-H)   # twice the linear form
    B = (-z**2+(k**2-r**2-2*p*k)*s**2-2*r*k*s*t-k**2*t**2
         + H**2-2*l*s*(z-H))                 # twice the quadratic
    rhs = (V-s**2)*((s**2-t**2)*V-s**2*t**2)
    rem = sp.rem(rhs-s**5*L-t**4*B, f, z)
    assert sp.expand(rem-(r**2+2*p*k-p**2-k+1)*s**4*t**2-2*r*(k-p)*s**3*t**3) == 0

    # Two explicit smooth reductions, one on each branch.
    g = sp.Symbol("g")
    for P0, R0, K0 in [(2,2*g,2), (g,0,4*g+2)]:
        mapping = {h:0,b:1,l:1,p:P0,r:R0,k:K0}
        F = sp.expand(f.subs(mapping))
        W = sp.expand(V.subs(mapping))
        def unit(polys, variables):
            return list(sp.groebner([g**2-3,*polys],*variables,g,modulus=5)) == [1]
        for X in [s,t]:
            assert unit([F.diff(i).subs(X,1) for i in (s,t,z)],
                        [i for i in (s,t,z) if i != X])
        line = F.subs({s:0,t:1})
        assert unit([line,line.diff(z)], [z])
        assert unit([line,W.subs({s:0,t:1})], [z])
        assert sp.Poly(sp.rem(rem.subs(mapping),g**2-3,g),s,t,g,modulus=5).is_zero
    print("Two four-dimensional branches, with smooth examples over F_25.")

    # The z^2 equation at the three complementary values.
    for d, _ in DIRECTIONS:
        rows = []
        for x,y in [(0,1),(1,0),(1,1),(-1,1)]:
            if d.subs({s:x,t:y}):
                rows.append([x**5, y**5, -x**4*y])
        mat = np.array(rows, dtype=int)
        assert solve(mat[:,:2])[0] == 2
        assert solve(mat)[0] == (2 if d == s else 3)


def conic(d):
    V = a*s**2+b*s*t+c*t**2
    rhs = sp.cancel(R/d)*V**2-s**4*t*V+d*s**3*t**3
    conditions = coeff(rhs,7)[3:5]
    cols = [G.diff(i).subs({u:d*s,q:d*t,v:V}) for i in (u,q,v)]
    # Project out the multiples of s^10, s^5 t^5, t^10.
    JJ = sp.Matrix([coeff(f*i,11) for f in cols for i in (t,s)]).T
    KK = sp.Matrix([coeff(f,10) for f in cols]).T
    return conditions, JJ[[2,3,4,7,8,9],:], KK[[1,2,3,4,6,7,8,9],:]


def exceptional(d, J, K):
    x = sp.Symbol("x")
    if d == s:
        values, poly, direction = (x,0,x), x**2-x+1, s
    else:
        values, poly, direction = (-2*x,1,x), x**2+2, s-x*t
    f = sp.Poly(poly,x,modulus=5)
    assert f.is_irreducible

    def block(entry):
        e = entry.subs(dict(zip((a,b,c),values)))
        col = [sp.Poly(y,x,modulus=5).rem(f) for y in (e,x*e)]
        return np.array([[int(y.nth(i)) % 5 for y in col] for i in (0,1)])

    def expand(matrix):
        return np.block([[block(e) for e in row] for row in matrix.tolist()])

    # Ranks in the base field are twice the ranks over the extension.
    assert solve(expand(J))[0] == 6
    assert solve(expand(K))[0] == 6
    V = a*s**2+b*s*t+c*t**2
    linear = G.diff(v).subs({u:d*s,q:d*t,v:V})*direction
    assert not expand(sp.Matrix(coeff(linear,11))[[2,3,4,7,8,9],:]).any()
    quad = d**4*s*t*(s**2-t**2)*direction**2
    rhs = sp.Matrix(coeff(quad,10))[[1,2,3,4,6,7,8,9],:]
    assert solve(expand(K.row_join(rhs)))[0] == 8
    print("Exceptional", d, "ranks 3, 3, 4. Nonzero quadratic obstruction.")


def conic_test(d, value):
    eq, J, K = conic(d)
    e = sp.Symbol("e")
    # Adjoin the inverse of the value at the shared fiber.
    ideal = eq+[e*value-1]
    def basis(gens):
        return list(sp.groebner(gens,e,a,b,c,modulus=5,order="grevlex"))
    for I in combinations(range(6),4):
        sub = J[list(I),:].applyfunc(reduction)
        if any(not any(row) for row in sub.tolist()):
            continue
        for H in combinations(range(6),4):
            minor = reduction(sub[:,list(H)].det(method="domain-ge"))
            if minor != 0:
                ideal = basis(ideal+[minor])
                if ideal == [1]:
                    break
        if ideal == [1]:
            break
    expected = {s:[a-c,b,c**2-c+1,e+c-1],
                t:[a+2*c,b-1,c**2+2,e+c]}.get(d,[1])
    assert basis(ideal) == basis(expected)
    print("Rank drop at", d, basis(ideal))
    if d in (s,t):
        exceptional(d,J,K)


if __name__ == "__main__":
    check_identity()
    cubic_family()
    for d, value in DIRECTIONS:
        conic_test(d, value)
