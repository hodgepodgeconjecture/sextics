"""Exact checks for cyclic-prym-residues.md. Requires SymPy."""

import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0


p, b, m, n = sp.symbols("p b m n")
coords = (b, m, n)
D = p**2 - 4*p**3 - 4*n + 18*n*p - 27*n**2
D_p = D.diff(p)
D_n = D.diff(n)
ab, am = sp.Rational(5, 6), sp.Rational(2, 3)
mu = ab*b + am*m + sp.Rational(1, 24)
log_y = ab/(p-b) + am/(p-m) + D_p/(6*D)
base_log_y = (-ab/(p-b), -am/(p-m), D_n/(6*D))


def polynomial_part():
    a, e, g = sp.symbols("a e g")
    Q = a*p**2 + e*p + g
    # The numerator for sum Q(c)/(p-c) is Q D' modulo D.
    rem = sp.rem(Q * D_p, D, p)
    lhs = ab*Q.subs(p, b)/(p-b) + am*Q.subs(p, m)/(p-m) + rem/(6*D)
    zero(lhs + Q.diff(p) - Q*log_y + e + a*mu)
    print("quadratic interpolation identity verified")


def moving_pole():
    # Isolate one simple pole and one branch term in E.
    t, u, v, c = sp.symbols("t velocity branch_velocity c")
    # u = sum g_i partial_i t, v = sum g_i partial_i c.
    # After the double poles cancel, subtract the simple coefficient at t.
    zero((v-u)/((p-t)*(p-c)) - (v-u)/(t-c)/(p-t) - (v-u)/(c-t)/(p-c))
    # The infinity correction contributes constant -sum a_c k(c).
    z = sp.symbols("k_c")
    zero(-p*z/(p-c) + z + c*z/(p-c))
    print("moving and infinite pole identities verified")


def quadratic_example():
    # Use H = p^2 - n with t^2 = n. For g take d log f(t) wedge db.
    # This checks transport of a nonzero velocity, without assuming
    # a nonzero correction modulo the adjoint equations.
    t = sp.symbols("t")
    Dt = D.subs({n: t**2, p: t})
    log_n = (5/(t-b) + 4/(t-m) + Dt.diff(t)/Dt)/(2*t)
    log_m = -4/(t-m)
    g = (sp.S.Zero, log_n, -log_m)
    zero(g[1].diff(m) + g[2].diff(t)/(2*t))
    zero(g[1]*log_m + g[2]*log_n)
    H = p**2-n

    def trace_numerator(u):
        rem = sp.cancel((p+t)*u + (p-t)*u.subs(t, -t))
        assert rem.subs(t, -t) == rem
        rem = rem.subs(t**2, n)
        assert t not in rem.free_symbols
        return rem

    R = [trace_numerator(u) for u in g]
    A = trace_numerator(g[2]/(2*t))
    assert A != 0
    zero(sp.rem(sp.cancel(2*p*A-R[2]), H, p))
    k = (b, m, -2*n)
    L = [u/H-p*v for u, v in zip(R, k)]
    M = A/H

    # Differentiate before specialization, including the denominator.
    derivatives = [u.diff(x) for u, x in zip(L, coords)]
    for data in [(1, 3, 2), (2, -1, 5), (-2, 4, 3)]:
        point = dict(zip(coords, data))

        def ev(x):
            return sp.cancel(x.subs(point))

        D0 = ev(D)
        assert sp.gcd(ev(H), D0) == 1
        E = ev(M.diff(p)) - ev(M*log_y)
        for u, v, du in zip(L, base_log_y, derivatives):
            E += ev(du) - ev(u*v)
        E = sp.cancel(E)
        assert sp.gcd(E.as_numer_denom()[1], ev(H)) == 1

        def mod_D(expr):
            num, den = ev(expr).as_numer_denom()
            return sp.rem(num * sp.invert(den, D0, p), D0, p)

        Q = mod_D(-L[2]*D_n/D_p - M)
        a, e = (Q.coeff(p, i) for i in (2, 1))
        rhs = ev(-ab*k[0]-am*k[1]-e-a*mu-Q.diff(p)+Q*log_y)
        for i, exponent in enumerate((ab, am)):
            x = data[i]
            h = ev(L[i]-M-Q).subs(p, x)
            rhs += h*exponent/(p-x)
        zero(E-rhs)
    print("quadratic moving root and infinity checked at three exact fibers")


def single_root():
    t, G, w, hb, hm = sp.symbols("t G w hb hm")
    R = 2*n*(27*n-1)
    P = 4*p**2+(36*n-1)*p-15*n
    B = G*P+w*D
    Q = sp.cancel((B-B.subs(p, t))/(p-t))
    assert sp.Poly(Q, p).degree() == 2
    zero(G*R*D_n+B*D_p-(G*(12*p+108*n-2)+w*D_p)*D)
    zero(-Q.coeff(p, 1)-Q.coeff(p, 2)*mu+4*G-(4*t+4*mu-1)*w)
    for i, h in [(b, hb), (m, hm)]:
        V = B.subs(p, i)+(i-p)*h
        zero((V.subs(p, t)-V)/(p-t)-h)
        zero((V.subs(p, t)-B.subs(p, t))/(i-t)-Q.subs(p, i)-h)
    print("tangent field and single-root correction checked")


if __name__ == "__main__":
    polynomial_part()
    moving_pole()
    quadratic_example()
    single_root()
