"""Exact coefficient and rank checks for the plane covers.

Use Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""

from flint import nmod_mat
import sympy as sp

from cyclic_prym_fibers import data, k

x, v, y, J, Z, a = sp.symbols("x v y J Z a")
prime = 1009
point = {Z: sp.Integer(2), a: sp.Integer(1)}


def plane():
    b, c, d, _, _ = data(Z, a)
    A = (k*x+b*y)*y/Z**2
    U = A**2 + 3*v*y**2*(k*y+2*c*x)/Z
    W = 3*U*A-A**3 + 27*(x**6+v**6+y**6+d*v**2*x**2*y**2)
    return U, W


def limits():
    z, R, w, D = sp.symbols("z R w D")
    term = v**6+x**6+y**6-z*R**3+k*x*y*R**2+k*v*y**3*R
    quad = w*(R+x*v)**2+4*k*x*v*(R+x*v)
    Q = D*term+k**2*y**2*(v**2*x**2+(w-D)*quad/(4*k**2))
    disc = sp.Poly(sp.discriminant(Q, R), D)
    assert disc.nth(0) == 0 and disc.degree() == 4
    # At D=0 differentiate the cubic discriminant at the double root.
    r0 = -(w+2*k)*x*v/w
    assert sp.cancel(disc.nth(1)+4*(y**2*w**2/4)**3*Q.diff(D).subs(R, r0)) == 0
    lead = sp.Poly(disc.nth(1), w)
    assert lead.terms()[-1][0] == (3,)
    assert lead.nth(3) == -k**3*v**3*x**3*y**6*z/2
    assert disc.nth(2).subs(w, 0) == -27*k**4*v**4*x**4*y**4*z**2
    P = sum(disc.nth(i+1)*(w-4*a*k**2)**i for i in range(4))
    coeff = sp.Poly(P.subs(w, z**2-4), z, a)
    assert coeff.degree(z) == 8 and coeff.degree(a) == 3
    top = sum(coeff.nth(8, j)*a**j for j in range(4))
    assert sp.expand(top+27*(x**6+v**6+y**6+a*k**2*v**2*x**2*y**2)**2) == 0
    assert coeff.nth(7, 3) == -4*k**6*v**3*x**3*y**6
    print("Limits at the two finite base points and at double infinity checked")


def quintic(Z, a):
    b, _, d, h, ell = data(Z, a)
    m, e = -(Z**2*h+b*y)/k, k*y/Z**2
    U = e**2*J**2-h**2*y**2+ell*y**3
    F = (e*(2*e**2*J**2-6*h**2*y**2+3*ell*y**3)
         + 54*m*(3*m**4+10*m**2*J**2+3*J**4+d*y**2))
    W = (4*h**3*y**3-3*ell*h*y**4
         + 27*(1+y**6+m**6+15*m**4*J**2+15*m**2*J**4+J**6
               + d*y**2*(m**2+J**2)))
    return F, 4*U**3-W**2


def check_opposites():
    e, m, h, ell, d = sp.symbols("e m h ell d")
    U = e**2*J**2-h**2*y**2+ell*y**3
    A = e*J-h*y
    W = sp.expand(3*U*A-A**3+27*(1+(m+J)**6+y**6+d*y**2*(m+J)**2))
    R = W.subs(J, -J)
    F = sp.cancel((W-R)/(2*J))
    assert sp.expand(F-e*(2*e**2*J**2-6*h**2*y**2+3*ell*y**3)
                     -54*m*(3*m**4+10*m**2*J**2+3*J**4+d*y**2)) == 0
    b0, _, d0, h0, l0 = data(point[Z], point[a])
    values = {e: k*y/point[Z]**2, m: -(point[Z]**2*h0+b0*y)/k,
              h: h0, ell: l0, d: d0}
    f, g = quintic(point[Z], point[a])
    assert sp.expand(F.subs(values)-f) == 0
    assert sp.expand((4*U**3-((W+R)/2)**2).subs(values)-g) == 0


def reduce_mod(g, *variables):
    den, h = sp.Poly(g, *variables, domain=sp.QQ).clear_denoms(convert=True)
    return h.set_modulus(prime).mul_ground(pow(int(den), -1, prime))


def quintic_data():
    result = []
    for g in quintic(point[Z], point[a]):
        h = reduce_mod(g, y, J)
        result.append([h, h.diff(y), h.diff(J)])
    for t in (Z, a):
        args = point.copy()
        args[t] = t
        for i, g in enumerate(quintic(args[Z], args[a])):
            result[i].append(reduce_mod(g.diff(t).subs(point), y, J))
    return result


def mons(d):
    return [(i, j-i) for j in range(d+1) for i in range(j+1)]


def columns(equations, terms):
    # Each term is a list of entries and the degree bound on its multiplier.
    idx = [{m: i for i, m in enumerate(mons(d))} for d in equations]
    rows = []
    for vec, bound in terms:
        for i, j in mons(bound):
            row = []
            for g, indices in zip(vec, idx, strict=True):
                coeff = [0]*len(indices)
                if g is not None:
                    for (a0, b0), c in g.terms():
                        coeff[indices[a0+i, b0+j]] = int(c)
                row.extend(coeff)
            rows.append(row)
    return nmod_mat(rows, prime)


def ranks():
    F, G = quintic_data()
    assert (F[0].total_degree(), G[0].total_degree()) == (5, 12)
    ft = 5*F[0]-reduce_mod(y, y, J)*F[1]-reduce_mod(J, y, J)*F[2]
    smooth = columns([10], [([g], 6) for g in (F[1], F[2], ft)])
    assert smooth.rank() == 66
    f, g = [h[0].as_expr().subs(y, y+J) for h in (F, G)]
    assert sp.degree(f, J) == 5 and sp.degree(g, J) == 12
    r = sp.Poly(sp.resultant(f, g, J), y, modulus=prime)
    assert r.degree() == 60 and r.gcd(r.diff()).degree() == 0
    assert int(r.LC()) % prime == 417
    print("Smooth quintic, 60 simple affine intersections, leading coefficient 417")
    terms = [([F[i], G[i]], d) for i, d in enumerate((6, 6, 4, 4), 1)]
    terms += [([F[0], None], 5), ([None, F[0]], 12), ([None, G[0]], 5)]
    M = columns([10, 17], terms)
    stats = (M.nrows(), M.ncols(), M.rank())
    print("Regularity matrix (unknowns, equations, rank)", stats)
    assert stats == (219, 237, 212)


if __name__ == "__main__":
    limits()
    check_opposites()
    ranks()
