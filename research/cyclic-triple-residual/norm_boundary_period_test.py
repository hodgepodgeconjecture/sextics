"""Exact critical points of the period map on the genus-25 norm boundary."""
import sympy as sp

from norm_global_bad_locus import C, S, T, beta, coords, k

c, e, D, G, h2, eps = sp.symbols('c e D G h2 eps')
A, P, Q, v, slope, z = sp.symbols('A P Q v slope z')
m, V = sp.symbols('m V')


def plane_coefficients():
    # eps=t^2. The chart has no t term, so t^3 and higher can be discarded.
    line = (S, (-e**2 + eps*D)*S, T, (c+eps*h2)*S + eps*G*T, e*S)
    sub = dict(zip(coords, line))
    H = c**6 - k*c**3*e**3 + e**12 + e**6 + 1
    endpoint = C.subs(sub, simultaneous=True).subs({S: 1, T: 0})
    assert sp.expand(endpoint.subs(eps,0)-H) == 0
    assert sp.expand(endpoint.diff(eps).subs(eps,0)-H.diff(c)*h2-(-6*e**10+k*c**3*e)*D) == 0
    b = beta.subs(sub, simultaneous=True)
    assert sp.expand(b.subs(eps,0)-k*((1+c*e)*S**3-c*e**2*S**2*T)) == 0
    second = k*(e*h2*S**3 + (e*G+D*c-e**2*h2)*S**2*T-e**2*G*S*T**2)
    assert sp.expand(b.diff(eps).subs(eps,0)-second) == 0
    return H


def moduli_differential():
    # Project from (S,T,z)=(0,1,0) along z=slope*S. The induced binary
    # quartic is the discriminant of the residual quadratic in S,T.
    quartic = sp.Poly(P**2-4*(slope**3+A)*(Q-3*v*slope),slope)
    a,b,c,d,e = quartic.all_coeffs()
    I = 12*a*e-3*b*d+c*c
    J = 72*a*c*e-27*a*d*d-27*b*b*e+9*b*c*d-2*c**3
    invariant = J**2/I**3
    value = 729*v**3*A**4/P**6
    assert sp.factor(invariant.subs(Q,0)-value) == 0
    a2,p2,q2=sp.symbols('a2 p2 q2')
    direction = (a2,p2,q2)
    derivative = sum(invariant.diff(u)*du for u,du in zip((A,P,Q),direction))
    normal = 4*P**2*a2-6*A*P*p2+9*A**2*q2
    assert sp.factor(derivative.subs(Q,0)-value*normal/(A*P**2)) == 0
    cubic = z**3-3*v*T**2*z+A*S**3+P*S**2*T
    xyz = (S,T,z)
    mons = [S**i*T**j*z**(3-i-j) for i in range(4) for j in range(4-i)]
    def row(expr):
        poly = sp.Poly(expr,*xyz)
        return [poly.coeff_monomial(mon) for mon in mons]
    orbit = [row(x*cubic.diff(y)) for x in xyz for y in xyz]
    orbit.append(row(a2*S**3+p2*S**2*T+q2*S*T**2))
    assert sp.factor(sp.Matrix(orbit).det()-17496*A*v**4*normal) == 0


def critical_points():
    H = m**6-k*m**3*V+V**3+V**2+V
    K = m*(1+m)*H.diff(m)-2*(m+3)*V*H.diff(V)
    chain = sp.subresultants(H,K,V)
    eliminant = sp.Poly(chain[-1],m).exquo(sp.Poly(m**6,m)).monic()
    assert eliminant.degree()==15 and sp.gcd(eliminant,eliminant.diff()).degree()==0
    def rem(expr):
        n,d=sp.cancel(expr).as_numer_denom()
        a,b=(sp.Poly(f,m,domain=sp.QQ) for f in (n,d))
        return ((a*sp.invert(b,eliminant))%eliminant).as_expr()
    def unit(expr):
        return sp.gcd(sp.Poly(rem(expr),m,domain=sp.QQ),eliminant).degree()==0
    linear=sp.Poly(chain[-2],V)
    assert linear.degree()==1
    vv=rem(-linear.nth(0)/linear.nth(1))
    at=lambda f: rem(f.subs(V,vv))
    assert at(H)==at(K)==0
    assert all(unit(at(f)) for f in (m,1+m,V, H.diff(V), 2*m**3-k*V,11*m**3-k*V,
            729*(1+m)**4-4*k**2*m**6*V,H.diff(m)*K.diff(V)-H.diff(V)*K.diff(m)))
    # Write G=e^2*g, D=d/e^2, h2=e*h in the norm chart. Eliminate
    # e^6=V and c=m/e before taking remainders to keep the field small.
    g = rem(-k*m/(11*m**3-k*vv))
    d = rem((-6*m**4/k+3*m*vv)*g)
    h = rem((6*vv**2-k*m**3)*d/(3*m**2*(2*m**3-k*vv)))
    aa=k*(1+m)
    normal = rem(4*k**3*m**2*h+6*aa*k**2*m*(g+rem(d*m/vv)-h)-9*aa**2*k*g)
    assert unit(normal)
    columns=[sp.Poly(rem(f),m) for f in (vv,m,m*vv,m**2,m**3)]
    rank=sp.Matrix([[p.nth(i) for p in columns] for i in range(15)]).rank()
    assert rank==5
    # The full evaluation algebra is free on 1,e,...,e^5 over the
    # degree-15 algebra, with e^6=vv. Verify injectivity for all the
    # compact two-forms as well as the character-selected five.
    blocks=[[] for _ in range(6)]
    for i in range(6):
        for j in range(11-2*i):
            power,residue=divmod(j-i,6)
            blocks[residue].append(sp.Poly(rem(m**i*vv**power),m))
    ranks=[sp.Matrix([[p.nth(i) for p in block] for i in range(15)]).rank() for block in blocks]
    assert ranks==[len(block) for block in blocks] and sum(ranks)==36
    print('Full evaluation ranks by e-exponent modulo six:',ranks)
    print('15 simple critical (m,V) pairs; 6 distinct lifts each; transverse jet a unit.')
    print('Degree of the restriction line = 60; target evaluation rank =',rank)


if __name__=='__main__':
    plane_coefficients()
    moduli_differential()
    critical_points()
