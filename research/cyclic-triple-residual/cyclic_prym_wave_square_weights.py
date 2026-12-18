"""The two exact tangent spaces for cyclic-prym-wave-square-weights.md.

Independent verification of the regularity test supplied by
hodgepodgeconjecture. Prepared with OpenAI Codex assistance.
"""
from itertools import product
from math import gcd, lcm
import sympy as sp
from flint import fmpz_mat


x, r, d = sp.symbols("x rho d")
k = sp.Rational(5, 7)
z = r**-3
w = z**2-4
B = (1+2*k/w)*x
M = k*x-3*z*d
C = k**2*x**2/w+3*r*z*d**2
D = C+B**2*M-k*B
f = k**2-4*M*C
ell = k**2*w*D+(k**2+w)*f
E = 1+x**6+2*z*d**3
labels = [(i, a, b) for i, (h, j) in enumerate(((5, 3), (4, 3), (4, 5)))
          for a, b in product(range(h+1), range(j+1))]


def primitive(row):
    denom = lcm(*(int(t.q) for t in row))
    v = [int(denom*t) for t in row]
    g = gcd(*v) or 1
    return [t//g for t in v]


def rows(poly, degree):
    # Take the three derivatives before specializing rho.
    p, *grad = [sp.Poly(a.subs(r, 2), x, d, domain=sp.QQ)
                for a in (poly, poly.diff(x), poly.diff(r), poly.diff(d))]
    assert p.degree(x) == degree and p.degree(d) == 3
    assert p.coeff_monomial(x**degree) and p.coeff_monomial(d**3)
    assert p.total_degree() == degree
    result = []
    for point in range(1, 11):
        h = p.eval(d, point)
        assert h.degree() == degree
        powers = []
        for partial in grad:
            t = partial.eval(d, point)
            powers.append([(t*sp.Poly(x**a, x, domain=sp.QQ)).rem(h)
                           for a in range(6)])
        for j in range(degree):
            result.append(primitive([point**b*powers[i][a].nth(j) for i, a, b in labels]))
    return result


def check():
    assert len(labels) == 74
    g = (f*ell*E).subs(r, 2)
    for axis, fixed, degree in [(x, d, 12), (d, x, 9)]:
        h = sp.Poly(g.subs(fixed, 1), axis, domain=sp.QQ)
        assert h.degree() == degree and h.gcd(h.diff()).degree() == 0
    assert sp.expand(r*E.diff(r)+d*E.diff(d)) == 0
    a, b, c = rows(f, 3), rows(ell, 3), rows(E, 6)
    assert [len(A) for A in (a, b, c)] == [30, 30, 60]
    for name, m, s in [("f", f, a), ("ell", ell, b)]:
        mat = fmpz_mat(s+c)
        assert mat.rank() == 72
        for j in (0, 1):
            field = (0, 2*x**j, d*x**j)
            polys = [sp.Poly(t*m.subs(r, 2), x, d, domain=sp.QQ) for t in field]
            v = primitive([polys[i].nth(u, l) for i, u, l in labels])
            assert all(t == 0 for t in (mat*fmpz_mat(74, 1, v)).entries())
        print("E with", name, "rank 72, both scaling fields verified")

    # Take all ordinates 1 through 8 for f and ell and 26 rows from E.
    det = fmpz_mat(a[:24]+b[:24]+c[:26]).det()
    assert det and len(str(abs(det))) == 1002 and det % 10007 == 3617
    print("Combined rank 74, integer minor mod 10007", det % 10007)


if __name__ == "__main__":
    check()
