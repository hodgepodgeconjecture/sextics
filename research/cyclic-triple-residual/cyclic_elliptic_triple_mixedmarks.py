"""Exact checks for cyclic-elliptic-triple-mixed-marks.md."""
import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_infinity import original, A, B, C, e, j, k, q, u, v
from cyclic_elliptic_triple_branched import minimum_order, infinity


def weights():
    F = original()  # 2 Psi
    phi = u**3+3*(u+e*A)**3
    finite = (2*q*(v**2*phi+v*u*q**2*(q+e*B)-B*q**4-e**4*B**5)
              -7*e**5*B**6-42*v**5*C)
    # Use weight 9 lambda on C. Take out the exact linear term.
    for t in [0, sp.Rational(1, 3), 1]:
        w = {e: 1, u: 3*t, q: 2*t, A: max(0, 3*t-1),
             B: t, C: 9*t, v: 0, j: 0, k: 0}
        assert minimum_order(F-finite, w) >= 11*t
        m = minimum_order((F-finite).subs({j: 2, k: 3}), w)
        assert m > 11*t or (not t and m == 0)
    pole = (2*(v**2*q*phi-A*u**5-e**4*A**5*u-e**5*A**6)
            -7*e**5*B**6-42*v**5*C)
    for s in [1, 2]:
        w = {e: 1, u: s, q: 3*s-1, A: s-1, B: s-1,
             C: 6*s-1, v: 0, j: 0, k: 0}
        assert minimum_order(F-pole, w) >= 6*s-1
        assert minimum_order((F-pole).subs({j: 2, k: 3}), w) > 6*s-1
    print("Original polynomial verified on the finite and infinity intervals.")


def simple_point():
    # With c_* nonzero and lambda <= 1/2, measure in units of lambda.
    # Thus 2 <= nu(5) < 3. Write D=eA. Drop C, treated in the note.
    X = sp.Symbol("X")
    Us, Ds, Ms = [sp.symbols(name+"0:4") for name in ("u", "D", "B")]
    U, L, M = [sum(y*X**i for i, y in enumerate(row)) for row in (Us, Ds, Ms)]
    gens = (e, k, j, *Us, *Ds, *Ms)
    # Multiplication by e clears the single denominator after using D.
    raw = sp.expand(e*original().subs({u: U, q: X, v: 1, A: L/e, B: M, C: 0}))
    for degree in (2, 3):
        low = []
        for powers, coeff in sp.Poly(raw.coeff(X, degree), *gens).terms():
            n, unit = -1, coeff
            while unit % 5 == 0:
                n += 1
                unit //= 5

            def gap(p, h):
                bounds = (p, 0, 0, 3, h, 0, 0, 3, p, p, p, 1, 0, 0, 0)
                val = p*n+sum(i*w for i, w in zip(powers, bounds))
                return val-6-(h if degree == 2 else 0)

            hs = (1, 2) if degree == 2 else (2,)
            gaps = [gap(p, h) for p in (2, 3) for h in hs]
            assert min(gaps) >= 0
            # U0 and B0 are strict, as are p<3 and (in degree 2) 1<h<2.
            if powers[3] or powers[11] or any(gap(2, h) for h in hs):
                continue
            low.append(coeff*sp.prod(y**i for y, i in zip(gens, powers)))
        assert low == [3*e*k*j*Us[degree-1]*Ds[0]**2]
    print("Simple mark verified in degrees two and three.")


def finite_projection():
    R, Z, g, h, r, d, a, b, m, S = ring("Z,g,h,r,d,a,b,m,S", sp.GF(5))
    U = Z**3+g*Z+h
    Q = Z**2+r*Z+d
    L = S*Z**2+a*Z+b
    G = U**3+3*(U+L)**3+U*Q**3-m*Q**4
    assert G.degree(Z) <= 8
    xs = [a, b, h, r, d, g, m]
    # S=0 gives the top parts at fixed sigma. When m=0 keep sigma
    # and normalize it to one to test that additional case.
    for x in xs[:-1]+[S]:
        sub = {x: R.one, S: R.zero} if x != S else {S: R.one, m: R.zero}
        equations = [G.coeff_wrt(Z, i).compose(sub).as_expr() for i in range(8, 0, -1)]
        variables = [y.as_expr() for y in xs if y not in sub]
        gb = sp.groebner(equations, *variables, modulus=5, order="grevlex")
        assert [p.as_expr() for p in gb.polys] == [1]
    assert G.compose({x: R.zero for x in xs[:-1]+[S]}) == -m*Z**8
    print("Six weighted charts and the nonzero sigma, zero m test give unit ideals.")


def global_rows():
    R, x, y, a, b, D, C2, L, N = ring("x,y,a,b,D,C2,L,N", sp.GF(5))
    P = 3*x+2*x**2
    assert 6*P+3*x**2+2*x == R.zero
    assert 3*(P+x*y)**2+(3*x**2+2*x)*(P+x*y) == 3*(x**2*y**2-P**2)
    f = 4+D*x+C2*x**2-2*x**5+L*x**6+N*x**7
    G = x*f.diff(x)-2*f
    assert G == 2-D*x-x**5-L*x**6
    assert not any((G.diff(x)+D+L*x**5).values())
    p = a*b
    K = p*(a-b)**4
    assert b*G.compose(x, a)-a*G.compose(x, b) == (
        -(a-b)*(2+p*(a+b)*(a**2+b**2)+L*K))
    # Linear remainder including coincident roots.
    assert not (x**6+K-x*(a**4+a**3*b+a**2*b**2+a*b**3+b**4)*(a+b)
                +x*a*b*(a+b)*(a**2+b**2)) % ((x-a)*(x-b))
    print("Even polynomial, root constraints and odd remainder verified.")


if __name__ == "__main__":
    weights()
    infinity()
    simple_point()
    finite_projection()
    global_rows()
