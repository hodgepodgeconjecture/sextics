"""Tests for the local integral inversion in cyclic-prym-radon.md.

Prepared with OpenAI Codex assistance. The finite computations concern
local periods and do not test the existence of a correspondence.
"""
from functools import cache
from math import factorial
from flint import nmod_mat, nmod_mpoly_ctx
import sympy as sp


v, x, b, k, m = sp.symbols("v x b k m")
variables = v, x, b
c = v*x*b
e = v**6+x**6+b**6+k*(x*b+v*b**3)
ell = k*(b+c)-m
p = e-m*c
q = p-ell**2/4


def elliptic_maps():
    L, M, d, h, V, tau, E, y = sp.symbols("L M d h V tau E y")
    N = M-L**2/4
    J = M+d*L+d**2
    B = 2*M+d*L
    xi = -4*d**2*N/B**2
    assert sp.cancel(1-xi-4*J*M/B**2) == 0
    # h^3=d and y^6=M*N^2*J
    W = 8*h**4*M*N*J/(y*B**3)
    assert sp.cancel(W**6*y**6*d**8/h**24-M*N**2*J*xi**4*(1-xi)**5) == 0
    numerator = L**2+d*L-2*M
    assert sp.cancel(-xi.diff(M)-4*d**2*numerator/B**3) == 0
    term = numerator/(2*d+L)
    assert sp.cancel(term+term.subs(d, -L-d)-L) == 0
    # On a line M=A-d*L. The slope differentiates with negative sign.
    assert sp.cancel(xi.diff(L)-d*xi.diff(M)-4*d**2*J*L/B**3) == 0
    # w^6=(V-tau)/(E-tau)
    H = V-tau
    J0 = E-tau
    ratio = H/J0
    assert sp.cancel(ratio.diff(tau)/ratio/(ratio-1)-1/H) == 0
    print("Both elliptic pullbacks, the sum and the line factorization")


def identities():
    # Critical section for the whole coefficient line
    sub = {v: 1, x: 1, b: -1, m: -6-2*k}
    assert all(sp.expand(q.diff(i).subs(sub)) == 0 for i in variables)
    assert sp.expand(q.subs(sub)+12+4*k) == 0
    assert sp.expand(-q.diff(m).subs(sub)+4) == 0
    assert ell.subs(sub) == 6
    h = sp.hessian(q, variables).subs(sub)
    y = sp.Matrix([q.diff(i, m).subs(sub) for i in variables])
    a = k**4+54*k**3-1935*k**2-2808*k+11664
    d = k**3+39*k**2-2088*k+3888
    assert sp.expand(h.det()-2*a) == 0
    assert sp.cancel(q.diff(m, m).subs(sub)-(y.T*h.inv()*y)[0]+2*d/a) == 0
    assert (a*d).subs(k, sp.Rational(5, 7)) != 0

    # Transformation through a fixed elliptic curve and a harmonic kernel
    P, L = sp.symbols("P L", positive=True)
    Q = P-L**2/4
    K = L/(P**sp.Rational(5, 6)*Q**sp.Rational(2, 3))
    assert sp.cancel((K.diff(L, L)+L*K.diff(L, P)/2+K.diff(P)/6)/K) == 0
    u = L**2/(4*P)
    assert sp.cancel((-u.diff(P))**6/(u**3*(1-u)**4*K**6)-sp.Rational(1, 64)) == 0

    # Invert the cubic branch T^3+T^6=h and expand the quadratic branch
    w = sp.Symbol("w")
    for i in (1, 2):
        if i == 1:
            t = ((-1+sp.sqrt(1+4*w))/(2*w))**sp.Rational(1, 3)
        else:
            t = ((1+2*w)**sp.Rational(1, 3)-(1-2*w)**sp.Rational(1, 3))*3/(4*w)
        series = sp.series(t, w, 0, 14).removeO()
        r = sp.Rational(1, 3) if i == 1 else sp.Rational(1, 2)
        mu = sp.Rational(6-i, 6)
        for j in range(7):
            # Normalized derivative of the inverse branch, then Abel derivative
            a0 = series.coeff(w, i*j)*(r+j)/r
            b0 = a0*sp.rf(r, j)/sp.rf(1-mu, j)
            assert b0 == ((-1)**i*4)**j*sp.rf(sp.Rational(3+i, 6), j)/factorial(j)
    print("Critical section, harmonic kernel and inverse powers through 6")


def check(prime, sample, kind):
    n = 3
    i = 1 if kind == "p" else 2
    Z = p if i == 1 else q
    sub = dict(zip((v, x, b, m), sample))
    sub[k] = sp.Rational(5, 7)

    def red(u):
        a, d = sp.fraction(sp.cancel(u))
        return int(a)*pow(int(d), -1, prime) % prime

    def at(u):
        return red(u.subs(sub))

    assert all(at(Z.diff(j)) == 0 for j in variables)
    hess = nmod_mat([[at(Z.diff(j, l)) for j in variables] for l in variables], prime)
    hinv = hess.inv()
    y = nmod_mat([[at(Z.diff(j, m)) for j in variables]], prime)
    assert at(Z.diff(m, m)) != (y*hinv*y.transpose())[0, 0]
    assert all(at(u) for u in (x, c, ell, m, Z.diff(m)))
    if i == 2:
        assert at(ell) == 6 and at(-Z.diff(m)) == prime-4

    @cache
    def moment(monomial):
        # Centered Gaussian with inverse Hessian as covariance
        if not sum(monomial):
            return 1
        if sum(monomial) % 2:
            return 0
        a = list(monomial)
        l = next(j for j, r in enumerate(a) if r)
        a[l] -= 1
        val = 0
        for j, r in enumerate(a):
            if r:
                a[j] -= 1
                val += int(hinv[l, j])*r*moment(tuple(a))
                a[j] += 1
        return val % prime

    ctx = nmod_mpoly_ctx.get(("v", "x", "b"), prime)
    one = ctx.constant(1)
    zero = ctx.constant(0)
    N = 2*n

    def homogeneous(f):
        sub1 = {j: j+sub[j] for j in variables}
        g = f.subs({k: sub[k], m: sub[m]}).subs(sub1, simultaneous=True)
        terms = sp.Poly(g, *variables).terms()
        return [ctx.from_dict({a: red(z) for a, z in terms if sum(a) == l})
                for l in range(N+3)]

    def mul(a, b0):
        return [sum((a[j]*b0[l-j] for j in range(l+1)), zero) for l in range(N+1)]

    def power(a, t):
        assert a[0] == one
        # b' a = t a' b
        out = [one]
        for j in range(1, N+1):
            out.append(sum((a[l]*out[j-l]*red(((1+t)*l-j)/sp.Integer(j))
                            for l in range(1, j+1)), zero))
        return out

    jet = homogeneous(Z)
    assert jet[1] == zero
    exponential = [one]
    for j in range(1, N+1):
        exponential.append(sum((jet[l+2]*exponential[j-l]*(-l)
                                for l in range(1, j+1)), zero)*pow(j, -1, prime))
    X = homogeneous(x**3)
    X = [a*pow(at(x**3), -1, prime) for a in X]
    L = [a*pow(at(ell), -1, prime) for a in homogeneous(ell)]
    series = mul(exponential, X)
    terms = [zero]*(N+1)
    for j in range(n+1):
        r = sp.Rational(i, 3)
        z = (-1)**(i*j)*sp.rf(r, 2*j)/factorial(j)
        scalar = red(z)*pow(at(ell), -2*j, prime) % prime
        factor = power(L, -r-2*j)
        for l in range(N+1-2*j):
            terms[l+2*j] = terms[l+2*j]+factor[l]*scalar
    total = mul(series, terms)
    mu = sp.Rational(6-i, 6)
    norm = []
    for j in range(n+1):
        val = sum(int(d)*moment(a) for a, d in total[2*j].to_dict().items())
        norm.append(val*pow(red(sp.rf(sp.Rational(3, 2)-mu, j)), -1, prime) % prime)
    assert norm[0] == 1
    inverse = [1]
    for j in range(1, n+1):
        val = sum((-5*l-j)*norm[l]*inverse[j-l] for l in range(1, j+1))
        inverse.append(val*pow(j, -1, prime) % prime)
    print(prime, kind, "amplitude", norm, "inverse sixth power", inverse)
    expected = {
        (43, "p"): ([1, 30, 30, 6], [1, 35, 15, 19]),
        (43, "q"): ([1, 27, 11, 12], [1, 10, 21, 32]),
        (109, "p"): ([1, 14, 101, 86], [1, 25, 22, 38]),
        (109, "q"): ([1, 82, 12, 44], [1, 53, 86, 11]),
    }
    assert (norm, inverse) == expected[prime, kind]


if __name__ == "__main__":
    elliptic_maps()
    identities()
    for prime, sample in [(43, (1, 5, 21, 9)), (109, (2, 2, 1, 73))]:
        check(prime, sample, "p")
        check(prime, (1, 1, -1, -6-2*sp.Rational(5, 7)), "q")
