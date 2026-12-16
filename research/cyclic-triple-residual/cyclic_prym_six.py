"""Six inverse sheets, moving graph labels and the symmetric pair.

Standalone exact checks with SymPy. Prepared with OpenAI Codex assistance.
"""
from collections import Counter
from itertools import product

import sympy as sp

r, R, c, d, a, p, n, x, v = sp.symbols("r R c d a p n x v")
k = sp.Rational(5, 7)
ell = k*(r**3 + r*d + c*d)
m = r**6 + k*(r**3*c*d + r**2*c*d + r*d**3)
P = sp.expand(m + a*ell**2)
D = p**2 - 4*p**3 - 4*n + 18*n*p - 27*n**2
alpha, beta = 1 + a*k**2, 2*a*k**2*d


def branch():
    A = P.subs({a: 1, c: 1, d: 1})
    Q = sp.Poly(sp.discriminant(A-p, r), p)
    assert Q.degree() == 5 and Q.gcd(Q.diff()).degree() == 0
    assert Q.gcd(sp.Poly(D.subs(n, 2), p)).degree() == 0
    assert P.coeff(r, 6) == sp.expand(alpha)
    assert P.coeff(r, 5) == 0 and P.coeff(r, 4) == sp.expand(beta)
    print("Five simple finite branch values, disjoint from the cubic")


def labels():
    counts = Counter()
    exceptions = set()
    for i, j, t, b, e, f in product(range(5), repeat=6):
        if i+j+t+b+e+f != 6 or (i+2*f) % 3 or (b+e+f) % 2 != 1 or t == 2:
            continue
        h = r**i*c**b*d**e
        power, rem = divmod(3 + 2*i + 3*b + 3*e + f, 6)
        assert rem == 0
        counts[power, t] += 1
        H = sp.Poly(h*ell if t in (0, 4) else h, r)
        assert H.degree() <= (7 if t == 0 else 4)
        q = sp.cancel(H.nth(5)/alpha - beta*H.nth(7)/alpha**2)
        if q != 0:
            exceptions.add((power, t, h))
    assert dict(counts) == {(1, 0): 2, (2, 0): 18, (3, 0): 13,
                            (1, 3): 4, (2, 3): 4, (1, 1): 4,
                            (2, 1): 15, (3, 1): 4, (1, 4): 3}
    assert exceptions == {(2, 0, h) for h in (r**2*c, r**2*d, r**4)}
    # Check the coefficient of T^5 after reduction against P(T)-p.
    for j in range(8):
        H = sp.rem(r**j, P-p, r)
        residue = sp.expand(H).coeff(r, 5)/alpha
        expected = int(j == 5)/alpha - int(j == 7)*beta/alpha**2
        assert sp.cancel(residue-expected) == 0
    print("67 labels, 64 zero traces and 3 relative derivatives")


def pair():
    S = x**2-v
    A = (alpha*x*S*(x*x-3*v) + beta*x*(x*x-2*v)
         + a*k**2*d**2*x + k*d**3)
    B = k*d*((1+2*a*k)*S + x + 2*a*k*d)
    p0 = (a*k**2*c**2*d**2
          - v*(k*c*d+a*k**2*d**2+k*(1+2*a*k)*c*d*x
               + beta*S + alpha*(x**4-3*x*x*v+v**2)))
    assert sp.expand(sp.rem(P, r**2-x*r+v, r) - ((A+B*c)*r+p0)) == 0
    subs = {x: r+R, v: r*R}
    assert sp.expand(((A+B*c)*(r-R)).subs(subs)-P+P.subs(r, R)) == 0
    assert sp.expand((x*x-4*v).subs(subs)-(r-R)**2) == 0
    assert sp.det(sp.Matrix([r+R, r*R]).jacobian([r, R])) == r-R
    H = [sp.Integer(2), x]
    for j in range(2, 9):
        H.append(sp.expand(x*H[-1] - v*H[-2]))
    cx, cv = sp.symbols("cx cv")
    for j in range(8):
        T = (H[j]*cx + H[j+1]*cv).subs(subs)
        assert sp.expand(T - r**j*(cx+r*cv) - R**j*(cx+R*cv)) == 0
    print("Linear elimination, symmetric remainder and both Jacobian signs")


def lift():
    L, M = sp.symbols("L M")
    b = M - L**2/4
    Lam = 1/(p-b) + 2/(p-M)
    assert sp.cancel(L**2*Lam.subs(p, M+a*L**2) - 1/(a+sp.Rational(1, 4)) - 2/a) == 0
    assert sp.cancel((p-b).subs(p, M+a*L**2) - (a+sp.Rational(1, 4))*L**2) == 0
    assert sp.cancel((a**2*(a+sp.Rational(1, 4))*D**5)
                     * (a**4*(a+sp.Rational(1, 4))**5*D)
                     - (a*(a+sp.Rational(1, 4))*D)**6) == 0
    print("Moving graph logarithmic derivative and reciprocal twists")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    branch()
    labels()
    pair()
    lift()
