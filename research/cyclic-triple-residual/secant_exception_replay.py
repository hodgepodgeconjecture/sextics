"""Replay exceptional chords by polynomial division and test their Hensel Jacobians."""
from collections import Counter
import sys

import sympy as sp

x, b, y, c = coords = sp.symbols('x b y c')
k = sp.Symbol('k')
slope = (b-c)/(x-y)

def jet(t, v, diff):
    h = (6*t**5 + 3*k*t**2 + 6*slope*v**5)/diff
    hp = (15*t**4 + 3*k*t + 15*slope**2*v**4-h)/diff
    return 1+t**3, h, hp

f, h, hp = jet(x, b, x-y)
g, j, jp = jet(y, c, y-x)
L1, L2 = h/f, j/g
D = (L1-L2)/(x-y)
eq = sp.Matrix([1+x**6+k*x**3+b**6, 1+y**6+k*y**3+c**6,
                3*x**2*L1+f*D-hp, 3*y**2*L2+g*D-jp])
jac = eq.jacobian(coords)
# The symbolic coefficient k keeps all numeric literals integral. Passing field
# elements to the evaluator makes division and negative powers exact modulo p.
evaluate = sp.lambdify((k,*coords), list(eq)+list(jac), modules='math', cse=True)

T = sp.Symbol('T')
totals, by_prime = Counter(), Counter()
for line in sys.stdin:
    p, x0, b0, y0, c0, mixed, diagonal = map(int,line.split())
    K = 5*pow(7,-1,p)%p
    P = lambda f: sp.Poly(f,T,modulus=p)
    B = P(b0+(c0-b0)*pow(y0-x0,-1,p)*(T-x0))
    F = P(1+T**6+K*T**3)+B**6
    f1, q = P(1+T**3), P((T-x0)*(T-y0))
    H = F.exquo(q)
    ell = (H*sp.invert(f1,q))%q
    assert not (f1*ell-H)%(q**2)
    def can_absorb(N):
        u = (N*sp.invert(H,q))%q
        m = (N-u*H).exquo(q)
        return ((m*sp.invert(f1,q))%q).degree() <= 0
    assert can_absorb(6*B**5) == bool(mixed)
    assert can_absorb(B**2*ell) == bool(diagonal)
    field = sp.GF(p)
    v = [int(t)%p for t in evaluate(*(field(n) for n in (K,x0,b0,y0,c0)))]
    assert not any(v[:4])
    simple = bool(int(sp.Matrix(4,4,v[4:]).det())%p)
    totals[simple,mixed,diagonal]+=1
    if simple:by_prime[p]+=1
print('simple, mixed, diagonal:', sorted(totals.items()))
print('simple exceptional records by prime:',sorted(by_prime.items()))
