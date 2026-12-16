"""Exact exceptional-secant tests on three one-parameter chord families."""
import sympy as sp

from paired_plane_audit import F, coords

T, rho, s, z, t, d, r, k = sp.symbols('T rho s z t d r k')
X, x, w, y, a, b = coords
diag = sum(i**6 for i in coords)
F0 = diag + k * (F/7 - diag) * sp.Rational(7, 5)
plane = dict(zip(coords, (s, z, d*s, r*z, 0, t)))

def derivative(*args):
    return sp.diff(F0, *args).subs(plane).expand()

assert sp.expand(derivative(w) - 3*d**2*(2*d**3+k)*s**5) == 0
assert sp.expand(derivative(a) - k*(r*(1+d**3)*s**3*z**2 +
                                    r*z*s**2*t**2+d**3*s**4*t)) == 0
assert sp.expand(derivative(w, a) - 3*k*d**2*(r*z**2*s**2+s**3*t)) == 0
assert sp.degree(derivative(w, w), z) == 0 and derivative(a, a) == 0

# When rho has exact order six, it suffices to compute the nonzero difference
# at both roots in a single good residue field. The monic cyclotomic equation
# and the denominators below have unit reduction.
for ratio in (4, 10):
    P = lambda f: sp.Poly(f, T, modulus=13)
    g = P((T-1)*(T-ratio))
    h = P(T**6-1).exquo(g)
    scale = pow(int(h.eval(1)), -1, 13)
    v = (P(T**2) - h*scale).exquo(g)
    assert int(v.eval(1) - v.eval(ratio)) % 13 != 0
    assert (ratio**2-ratio+1) % 13 == 0

# Horizontal chords B=c and chords through the affine origin B=e*u give a
# binary cubic in u^3 after restricting the sextic. On the ordinary chart
# write u=x*T with x the first root and rho=y/x. Both x and y are nonzero:
# a zero root is multiple. Distinct cubes require rho^3 != 1.
g = (T-1)*(T-rho)
h = (T*T+T+1)*(T*T+rho*T+rho**2)
k0 = sp.Rational(5, 7)

def exceptional_gcd(x_cubed):
    f1 = 1 + x_cubed*T**3
    vals = [sp.factor(h.subs(T,v)/f1.subs(T,v)) for v in (1,rho)]
    slope = (vals[1]-vals[0])/(rho-1)
    polys = []
    for v,ell in zip((1,rho), vals):
        error = sp.factor((sp.diff(f1,T)*ell + f1*slope - sp.diff(h,T)).subs(T,v))
        polys.append(sp.Poly(sp.fraction(error)[0],rho,domain=sp.QQ))
    return sp.factor(sp.gcd(*polys).monic().as_expr())

for name, x_cubed in [('horizontal', -k0/(1+rho**3)),
                      ('through origin', -(1+rho**3)/(k0*rho**3))]:
    gcd = exceptional_gcd(x_cubed)
    print(name, 'gcd over Q =', gcd)
    # Remove only the collisions and zero endpoints already outside the chart.
    bad = sp.Poly(rho*(rho**3-1)*(rho**3+1), rho, domain=sp.QQ)
    rem = sp.Poly(gcd, rho, domain=sp.QQ)
    while rem.degree() and sp.gcd(bad, rem).degree():
        rem = rem.exquo(sp.gcd(bad, rem))
    assert rem.degree() == 0

# If one endpoint has u=0, its B-value b0 satisfies b0^6=-1. Use T=u/y
# at the other endpoint, U=y^3 and m=B(y)/b0.
U,m = sp.symbols('U m')
q = T*(T-1)
f = 1+k0*U*T**3+U**2*T**6-(1+(m-1)*T)**6
h,remainder = sp.div(f,q,T)
f1 = 1+U*T**3
v0,v1 = h.subs(T,0),h.subs(T,1)/(1+U)
eqs = [f.subs(T,1)]
for i,v in enumerate((v0,v1)):
    error = ((sp.diff(f1,T)*v + f1*(v1-v0)-sp.diff(h,T)).subs(T,i))
    eqs.append(sp.fraction(sp.factor(error))[0])
basis = sp.groebner(eqs,U,m,domain=sp.QQ)
assert basis.reduce((m-1)**2)[1] == basis.reduce(U-sp.Rational(42,5)*(m-1))[1] == 0
print('PASS: constant-slope derivatives, primitive sixth-root obstruction, and three rational eliminations.')
