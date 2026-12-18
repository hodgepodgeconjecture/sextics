"""Exact checks for cyclic-prym-darboux.md.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""

import sympy as sy


def zero(f):
    assert sy.cancel(f) == 0, f


def pencil():
    v, ell, B, C, N, z = sy.symbols("v ell B C N z")
    t = 4*(v**6+B*v**3+C+N/v**3)
    D = t.diff(v)
    m = ell**3
    s = t.subs(v, ell)
    P = ell*v/(v**3-m)
    Q = 4*(-N/ell**2/v**2+(ell**4+B*ell)*v+ell*v**4)
    L = v**2/(v**3-m)
    zero(P*(t-s)-Q)
    zero(P.diff(ell)+L.diff(v))
    beta, n = B/m, N/m**3
    for a in (B, C, N, ell):
        de = ell.diff(a)
        U = P*(t.diff(a)-s.diff(a))+L*D*de
        zero(U-Q.diff(a)-(v*Q/ell).diff(v)*de)
        r = 2*m.diff(a)/m
        zero(U-4*ell*(-m**2*(n.diff(a)+r*n)/v**2
                       +m*(beta.diff(a)+r*(1+beta))*v+r*v**4))

    h, H, w, dw = sy.symbols("h H w dw")
    u = -4*h**3*(h**3+1)
    G = h**2
    G1 = G.diff(h)/u.diff(h)
    J = 18*u*(u-1)*G1
    zero(J.diff(h)/u.diff(h)-G-(21*u-12)*G1)
    zero(J/G+12*(h**3+1)*(2*h**3+1))
    zero(18*(u-1)-6*G/G1+18*(2*h**3+1))
    # The two expressions in (6) divided by P G w_0.
    zero(12*H**3*(2*H**3+1)+6*(-4*H**3*(H**3+1)-u)+J/G
         +12*(H**3+h**3+1))

    # Differentiate (6) directly. Check the relative exact term before
    # passing to cohomology. The position and sheet lie over the shapes.
    g1 = -1/(6*z*(2*z+1))
    j = -12*(z+1)*(2*z+1)
    eta = 4*P*H+(6*Q+P*j)*w
    for a in (B, C, N, ell):
        de = ell.diff(a)
        dt, ds = t.diff(a), s.diff(a)
        dg = g1*ds
        U = sy.cancel(P*(dt-ds)+L*D*de)
        # G is divided out after differentiation.
        raw = -(eta.diff(a)+eta*dg-eta.diff(z)*ds/(4*(2*z+1))
                +dt*(-P*w+(6*Q+P*j)*dw))
        exact = (L*(4*H+j*w)+6*v*Q*w/ell)*de
        derivative = exact.diff(v)+D*(-w*exact.diff(H)/4+dw*exact.diff(w))
        target = ((-5*w+(12*(z+1)-6*t)*dw)*U
                  -3*(-5*w+(12*z+6-6*t)*dw)*Q*dg)
        test = (raw-derivative-target).subs(H, ((12-21*t)*w-18*t*(t-1)*dw)/4)
        numerator = sy.cancel(test).as_numer_denom()[0]
        zero(numerator.subs(C, -z*(z+1)-m**2-B*m-N/m))
    print("Compact lift, moving derivative and matrix pencil")


def weights():
    p, q, l, r = sy.symbols("p q l r")
    t = p-q
    s = p/t
    d = (l/3-r/6)/t
    # Units ell^2 d beta ^ dp ^ dq. Use l_q = r_p = d.
    def wedge(f, a, b):
        return f.diff(q)*a-f.diff(p)*b

    a, b = -l/2, -r
    logx = -sy.log(t)/2
    dx = 2*wedge(logx, l, r)/3
    dy = 2*wedge(logx, a, b)/3+d/2
    sx, sy0 = wedge(s, l, r), wedge(s, a, b)
    zero(dx-2*(sy0+(1-s/2)*sx)/(3*s*(1-s)))
    zero(dy+5*(2*sy0+sx)/(12*(1-s)))
    zero(2*wedge(logx, l, r)-3*dx)
    zero(2*wedge(logx, a, b)-6*dy/5+3*dx/2)
    zero(r*a-l*b-l*r/2)

    # Independent inversion of the two sheet weights, with dz_i/ds
    # determined by the defining equation. Remove a common ell^2.
    z, level = sy.symbols("z level")
    c = 2*z+1
    f, g = (a+(1+z)*l)/c, (b+(1+z)*r)/c
    dg = -1/(6*z*c)

    def deriv(x, key):
        return (x.diff(key)-s.diff(key)*(x.diff(z)/(4*c)+dg*x)
                +d*(x.diff(l) if key == q else x.diff(r)))

    # Here z can be either cube. Impose s = -4z(z+1) after differentiating.
    test = deriv(f, q)-deriv(g, p)+2*wedge(logx, f, g)/3
    zero(test.subs({p: -4*z*(z+1)*level, q: -c**2*level}))
    pair = [expr.subs(z, -1-z) for expr in (f, g)]
    for left, right, u, v in zip((f, g), pair, (l, r), (a, b)):
        zero(left+right-u)
        zero(z*left-(1+z)*right-v)
    print("Two sheet equations and cancellations")


def example():
    p, q = sy.symbols("p q")
    g = (p-1)**(-sy.Rational(1, 6))*(q-1)**(-sy.Rational(1, 3))
    zero(((p-q)*g.diff(p, q)-g.diff(p)/3+g.diff(q)/6)/g)

    B, C, N, y = sy.symbols("B C N y")
    p = 4*(1+B*y+C*y**2+N*y**3)
    q = p-y**2
    beta, n = B*y, N*y**3
    volume = sy.Matrix([beta, n, p, q]).jacobian((B, C, N, y))
    zero(volume.det(method="berkowitz")-8*y**7)
    R = n**6*(p-1)*(q-1)**2-1
    test = {B: 2, C: 3, N: 5}
    f = sy.Poly(R.subs(test), y, modulus=1009)
    assert f.degree() == 27 and f.gcd(f.diff()).degree() == 0
    for u in (y, p, q, 2+B*y-N*y**3):
        assert f.gcd(sy.Poly(u.subs(test), y, modulus=1009)).degree() == 0
    H = 8*N*y**6*n**6*(q-1)/(3*B)
    F = sy.QQ.frac_field(B, C, N)
    h = sy.Poly(H, y, domain=F)
    r = sy.Poly(R, y, domain=F)
    trace = sy.cancel(h.rem(r).nth(26)/r.LC())
    zero(trace+(8*C-1)/(24*B*N**2))
    print("27 ordinary positions, trace", trace)

    k = sy.Rational(5, 7)
    a, b, j = sy.symbols("a b j")
    c = 1/k-a-b
    shape = sy.Matrix([b**6*j**3/(a**2*c**3), a**2+k*(a*c+b*c/j+b**2*j),
                       c**3*(j**3+j**(-3))])
    point = {a: 1, b: 1, j: 1}
    J = shape.jacobian((a, b, j)).subs(point).det()
    out = trace.subs(dict(zip((B, C, N), shape.subs(point))))*J
    goal = (3*c*j/4).subs(point)
    assert (out, goal) == (sy.Rational(486875, 15876), -sy.Rational(9, 20))
    print("Example and protected coefficient at (1,1,1)", out, goal)
    point[j] = 2
    J = shape.jacobian((a, b, j)).subs(point).det()
    out2 = trace.subs(dict(zip((B, C, N), shape.subs(point))))*J
    goal2 = (3*c*j/4).subs(point)
    assert (out2, goal2) == (sy.Rational(1142815, 447174), -sy.Rational(9, 10))
    assert out*goal2 != goal*out2


if __name__ == "__main__":
    pencil()
    weights()
    example()
