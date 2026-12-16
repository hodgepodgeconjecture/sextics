"""Local polynomial checks for cyclic-elliptic-triple-infinity.md."""
import sympy as sp

from small_denominator_bound import polynomial

e, u, q, v, A, B, C = sp.symbols("e u q v A B C")
j, k = sp.symbols("j k")  # k is K^3
Z, U, Q, V, a, M, N, t = sp.symbols("Z U Q V a M N t")


def check(poly, *xs):
    assert sp.Poly(sp.expand(poly), *xs, modulus=5).is_zero


def original():
    mixed = 0
    for (i0, i1, i2, i3, i4, i5), coefficient in polynomial.items():
        if coefficient == 7:
            assert max(i0, i1, i2, i3, i4, i5) == 6
            continue
        assert coefficient == 5 and i2 % 3 == 0
        mixed += (u**i0*v**i1*k**(i2//3)*(u+e*A)**i2
                  * (j*(v+e*C))**i3*q**i4*(j*(q+e*B))**i5)
    # Compute 2 Psi after removing (7+7K^6+5K^3)u^6.
    pure = (k**2*((u+e*A)**6-u**6)-((q+e*B)**6-q**6)-((v+e*C)**6-v**6))
    F = sp.expand(mixed-k*u**6+7*sp.cancel(pure/e))
    assert len(polynomial) == 12
    return F


def initial(F, weights, through):
    # Scale u,q,v,A,B,C by the given powers of t with 5=t^weights[0].
    # For the two comparisons the leading divisibility is term by term.
    subs = {x: y*t**w for x, y, w in zip(
        (e, u, q, v, A, B, C), (1, U, Q, V, a, M, N), weights)}
    H = sp.Poly(F.subs(subs), t)
    assert min(z[0] for z in H.monoms()) >= through
    return sp.expand(3*H.as_expr().subs({j: 2, k: 3})/t**through)


def infinity(F):
    # u=eU, q=e^2 Q. The polynomial displayed here is Psi/e^5.
    H = initial(F, [1, 1, 2, 0, 0, 0, 5], 5).coeff(t, 0)
    model = (V**2*Q*(U**3+3*(U+a)**3)-a*U**5-a**5*U-a**6-M**6-V**5*N)
    check(H-model, U, Q, V, a, M, N)
    c, d, h, l, b = sp.symbols("c d h l b")
    H = model.subs(N, c*Q+d*U+h).subs(Q, U**2+l*U+b).expand()
    check(H.coeff(U, 5)+V**2+a, V, a)
    check(H.coeff(U, 4)+V**2*(l+a), V, a, l)
    check(H.coeff(U, 3).subs(l, -a)+V**2*b, V, a, b)
    H = H.subs({l: -a, b: 0}).subs(a, -V**2).expand()
    check(H.coeff(U, 2)-V**5*(V**3-c), V, c)
    check(H.coeff(U, 1).subs(c, V**3)-V**5*(2*V**5-d), V, d)
    print("Infinity coefficients five through one verified.")


def zero_weights(F):
    # At zero, u has weight 1 and q has weight r, with 1/2 <= r <= 1.
    # Check the comparison through weight 3+r modulo q^4. Track pure
    # q powers with the actual binomial coefficients (some contain 5).
    lead = (v**2*q*(u**3+3*(u+e*A)**3)-v**5*C-v*u**2*q**3+v*u*q**3*e*B)
    E = sp.Poly(F-2*lead, u, q, e, A, B, C, v, j, k)
    for exps, coeff in E.terms():
        i, l, m, _, _, n, *_ = exps
        if l >= 4:
            continue
        while coeff % 5 == 0:
            m += 1
            coeff //= 5
        for r in [sp.Rational(1, 2), 1]:
            # C has weight >= 3+r. The j,k coefficients can cause
            # cancellations after reduction, so collect by monomial below.
            assert i+l*r+m+(3+r)*n >= 3+r
    # Replacing j,k by their residues only changes terms of weight
    # >= 3+r by terms of strictly higher weight.
    L = sp.Poly((F-2*lead).subs({j: 2, k: 3}), u, q, e, A, B, C, v)
    for (i, l, m, _, _, n, _), coeff in L.terms():
        while coeff % 5 == 0:
            m += 1
            coeff //= 5
        for r in [sp.Rational(1, 2), 1]:
            order = i+l*r+m+(3+r)*n
            if l < 4:
                assert order > 3+r
    # In larger q powers through weight 1+4r only two terms remain.
    extra = v*u*q**4-q**5*B
    L = sp.Poly((F-2*extra).subs({j: 2, k: 3}), u, q, e, A, B, C, v)
    for (i, l, m, _, _, n, _), coeff in L.terms():
        if l < 4:
            continue
        while coeff % 5 == 0:
            m += 1
            coeff //= 5
        for r in [sp.Rational(1, 2), sp.Rational(2, 3)]:
            assert i+l*r+m+(3+r)*n > 1+4*r
    print("Low q powers and endpoint weights verified.")


def double_point(F):
    H = initial(F, [3, 3, 2, 0, 0, 1, 11], 11)
    model = (V**2*Q*(U**3+3*(U+a)**3)+V*U*Q**4-M*Q**5-V**5*N-t*V*U**2*Q**3)
    for power in [0, 1]:
        check((H-model).expand().coeff(t, power), U, Q, V, a, M, N)

    b, h, g, l, m, c, p, D, E = sp.symbols("b h g l m c p D E")
    J = sp.cancel(model.subs(N, c*Q)/Q).subs({
        U: Z**3+l*Z**2+g*Z+b, Q: Z**2-h,
        M: (V-V**2)*Z+m+t*E*Z**2, V: V+t*p*Z, a: a+t*D*Z
    }, simultaneous=True).expand()
    origin = {h: 0, g: 0, l: 0, m: 0, t: 0}
    phi = b**3+3*(b+a)**3
    J0 = J.subs(origin)
    desired = (V**2*phi-V**5*c + V**2*sp.diff(phi, b)*Z**3
               + (V**2*(2*b-a)+V*b)*Z**6)
    check(J0-desired, Z, V, a, b, c)
    block = sp.Matrix([J.coeff(Z, k0) for k0 in [4, 7, 5, 8]])
    mat = block.jacobian([h, g, l, m]).subs(origin).subs(a, (2+1/V)*b)
    check(sp.cancel(mat.det()-4*V**3*b**2*(3*V+2)), V, b)
    check(J.coeff(Z, 1).diff(t).subs(origin)
          - (2*V*p*phi+V**2*D*sp.diff(phi, a)), V, b, a, D, p, c)
    check(a*sp.diff(phi, a)+b*sp.diff(phi, b)-3*phi, a, b)
    # a/b=3 at V=1, inconsistent with criticality.
    check(sp.diff(phi, b).subs(a, 3*b)-2*b**2, b)
    k0 = sp.Symbol("k0")
    assert sp.gcd(sp.Poly((1+k0)**2-3, k0, modulus=5),
                  sp.Poly(k0**2-3, k0, modulus=5)).degree() == 0
    print("Double point, four pivots, linear coefficient and final gcd verified.")


if __name__ == "__main__":
    form = original()
    infinity(form)
    zero_weights(form)
    double_point(form)
