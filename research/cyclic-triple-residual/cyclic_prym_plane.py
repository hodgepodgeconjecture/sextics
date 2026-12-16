"""Exact checks for the arithmetic-plane Prym transfer.

Run beside cyclic_two_parameter_simplicity.py and its dependencies.
Prepared with OpenAI Codex assistance.
"""

from collections import Counter

import sympy as sy

from cyclic_two_parameter_simplicity import MIXED, SECOND, layers
from small_denominator_bound import polynomial, source


s, a = sy.symbols("s a")
A, B, C, E = sy.symbols("A B C E")
P = A*s**3+B*s**2+C*s+E
delta = sy.discriminant(P, s)
l0, l1, j0, j1, j2 = sy.symbols("l0 l1 j0 j1 j2")
L = l0+l1*s
J = j0+j1*s+j2*s**2


def zero(value):
    assert sy.cancel(value) == 0


def moment(R):
    k = sy.expand(R).coeff
    return (2*(B**2-3*A*C)*k(s, 0)+(9*A*E-B*C)*k(s, 1)
            + 2*(C**2-3*B*E)*k(s, 2))


def direction(H, U):
    return sum(H.diff(p)*U.expand().coeff(s, i)
               for i, p in enumerate((E, C, B, A)))


def twisted(R, U):
    return 6*delta*direction(moment(R), U)-5*moment(R)*direction(delta, U)


def moments():
    h, i, j = roots = sy.symbols("h i j")
    data = {B: -A*(h+i+j), C: A*(h*i+i*j+j*h), E: -A*h*i*j}
    for k in range(3):
        zero(moment(s**k).subs(data)
             - A**2*sum(u**k*(roots[t-1]-roots[t-2])**2
                        for t, u in enumerate(roots)))
    # Every entry of the twisted derivative is a coefficient of the
    # product of the two classical covariants. This also checks symmetry.
    H = (B**2-3*A*C)*s**2+(B*C-9*A*E)*s+C**2-3*B*E
    W = sy.expand(H*(2*P.diff(s)*H-3*P*H.diff(s)))
    assert sy.degree(W, s) == 5
    for i in range(3):
        for j in range(4):
            k = i+j
            zero(sy.binomial(5, k)*twisted(s**i, s**j)
                 + 20*(-1)**k*W.coeff(s, 5-k))
    zero(twisted(L, L*J)-twisted(J, L**2))
    # Subtract the a derivative of 2a times the J moment.
    zero(1-2+2*a*(2/a+1/(a+sy.Rational(1, 4)))/6
         + 1/(12*(a+sy.Rational(1, 4))))
    print("Three moments, twelve quintic entries and integration by parts OK")


def changes():
    # Affine substitution s = b+q*t, T = tau*W.
    b, q, tau = sy.symbols("b q tau")
    coeffs = (P.subs(s, b+q*s)/tau**6).expand()
    data = {k: coeffs.coeff(s, i) for i, k in enumerate((E, C, B, A))}
    zero(delta.subs(data, simultaneous=True)-q**6/tau**24*delta)
    R = J.subs(s, b+q*s)/tau**3
    zero(moment(R).subs(data, simultaneous=True)-q**4/tau**15*moment(J))
    zero(q/tau**5 * q**4/tau**15 / (q**5/tau**20)-1)

    # First-order variations under s = t/(1+epsilon*h*t).
    h = sy.Symbol("h")
    dP = h*s*(3*P-s*P.diff(s))
    dL = J+h*s*(3*L/2-s*L.diff(s))
    dg = h*s/2
    zero(dL.expand().coeff(s, 2).subs(h, -2*j2/l1))
    zero(direction(delta, dP))
    zero(direction(moment(L), dP)+moment(dL+L*dg)-moment(J))
    zero((dP + 2*a*L*J) - (h*s*(3*(P-a*L**2)-s*(P-a*L**2).diff(s))
                              + 2*a*L*dL))
    print("Affine scaling and quadratic first variation OK")


def plane():
    r, c, d, T, w, alpha, beta = sy.symbols("r c d T w alpha beta")
    variables = (r*w**2, 1, T, c*w**3, d*w**3, w)

    def evaluate(m):
        return sy.prod(b**k for b, k in zip(variables, m))

    def combine(coefficients):
        return sum(v*evaluate(m) for m, v in coefficients.items())

    F0 = sum(v**6 for v in variables)
    F = F0+alpha*combine(MIXED)+beta*combine(SECOND)
    zero(F.subs({alpha: sy.Rational(5, 7), beta: 0})-combine(polynomial)/7)
    ell = alpha*(r**3+r*d+c*d)+beta*c**2
    m = r**6+alpha*(r**3*c*d+r**2*c*d+r*d**3)-beta*(c**3+c**4+r**2*c*d)
    n = c**6+d**6
    L0 = beta+ell*s
    M = 1+(1+beta*r*c)*s+m*s**2+n*s**3
    zero(F-(T**6+L0*T**3+M).subs(s, w**6))
    jac = sy.Matrix(variables[0:1]+variables[2:]).jacobian((r, T, c, d, w)).det()
    zero(jac/w**5-w**3)

    def label(z):
        i, _, k, j, h, l = z
        power, rem = divmod(3+2*i+3*j+3*h+l, 6)
        assert not rem and k in (0, 3)
        coeff = r**i*c**j*d**h*s**power
        zero(coeff.subs(s, w**6)*T**k-evaluate(z)*w**3)
        return k, power, coeff

    first = layers()[0]
    assert len(first) == 41 and source in first
    counts = Counter(label(v)[:2] for v in first)
    assert counts == {(0, 1): 2, (0, 2): 18, (0, 3): 13, (3, 1): 4, (3, 2): 4}
    assert label(source) == (0, 3, r**3*c**3*s**3)
    assert label((0, 0, 3, 0, 0, 3)) == (3, 1, s)
    assert label((0, 0, 3, 3, 0, 0)) == (3, 2, c**3*s**2)
    print("Arithmetic plane, protected member and all 41 densities", sorted(counts.items()))


def fixed():
    n, p, ell = sy.symbols("n p ell")
    coeffs = {A: n, B: p, C: 1, E: 1}
    D = delta.subs(coeffs)
    zero(twisted(ell*s, s**3).subs(coeffs)
         - ell*(54*D-5*(9*n-p)*D.diff(n)))
    zero(moment(s).subs(coeffs)-(9*n-p))
    zero(moment(s**2).subs(coeffs)-2*(1-3*p))
    # p = m+a*ell^2 gives the two branch factors.
    zero((a*ell**2)**2*(a*ell**2+ell**2/4)-ell**6*a**2*(a+sy.Rational(1, 4)))
    print("Fixed n derivative, two cubic labels and branch twist OK")


if __name__ == "__main__":
    plane()
    moments()
    changes()
    fixed()
