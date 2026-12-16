"""Weighted incidence elimination through degree six at the selected mixed seed."""
import sympy as sp
from selected_cubic_seed_audit import (
    S, Z, T, p, k, r, red, monomials, coefficients, matrix, rref, ROOT, HASH)
import hashlib
import yaml

alpha, u, v, c = params = sp.symbols('alpha u v c')
six, three = monomials(6), monomials(3)
gb = [m for m in three if m != Z**3]
g = red(sp.prod(Z-i*S for i in (7,21,56)))
h = red(sp.prod(Z-i*S for i in (10,22,30)))
ell, qg, qh = S+9*Z, 56*S+18*Z, 13*S+64*Z
L = u*S+v*Z
B = L+c*T
dg, dh = [k*r*T**2*f for f in (qg,qh)]
linear = [S,Z,T]
# Factor columns first: cancel pure factor multiples without plane motion.
cols = [-h*m for m in gb]+[-g*m for m in three]
cols += [6*r**5*T**5*m for m in linear]+[k*r*T**2*(S**3+Z**3)*m for m in (Z,T)]
J = sp.Matrix(matrix(cols,six))
pivots = rref(J.T.tolist())[1]
assert len(cols)==len(pivots)==24
# Choose rows by binary degree. Each column belongs to a single degree block.
inv = J[pivots,:].inv_mod(p)
def reduce_params(f):
    return sp.Poly(f,*params,modulus=p).as_expr()
def eliminate(f):
    pol = sp.Poly(f,S,Z,T)
    vec = sp.Matrix([reduce_params(pol.coeff_monomial(m)) for m in six])
    sol = (-inv*vec[pivots,:]).applyfunc(reduce_params)
    rem = (vec+J*sol).applyfunc(reduce_params)
    return sol, sp.Add(*(m*a for m,a in zip(six,rem)))

def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASH
    F = sp.sympify(yaml.safe_load(path.read_text())['F'])
    X,x,w,y,a,b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    assert sp.expand(F.subs({X:S,x:r*T,w:Z,y:T,a:a,b:B}) -
        (S**6+Z**6+(r**6+1)*T**6+a**6+B**6+sp.Rational(5,7)*(
        S**3*Z**3+r*T**2*a*(S**3+Z**3)+S**2*T*a*B**2+
        S*r*T*a**3*B+S*Z**3*a*B)))==0
    four, R4 = eliminate(k*S*Z**3*alpha*ell*B)
    assert R4==0 and all(x==0 for x in four[19:])
    five, R5 = eliminate(k*S**2*T*alpha*ell*B**2)
    a5 = five[22]*Z+five[23]*T
    assert all(x==0 for x in five[19:22])
    # Weight-four factor corrections first multiply other corrections at weight seven.
    _, R6 = eliminate(B**6-alpha**2*dg*dh+k*S*Z**3*a5*B)
    deg2 = sp.Poly(R6,T).nth(4)
    expect = 15*c**4*L**2-alpha**2*(k*r)**2*qg*qh
    assert sp.Poly(deg2-expect,S,Z,*params,modulus=p).is_zero
    assert sp.discriminant(red((k*r)**2*qg*qh).subs(S,1),Z)%p==4
    print('weight 5:',sp.factor(R5))
    print('weight 6, binary degree 2:',deg2)
    assert sp.Poly(R6.subs({alpha:0,c:0}),S,Z,T,*params,modulus=p).is_zero
    assert sp.Poly(R6.subs({alpha:0,u:0,v:0}),S,Z,T,*params,modulus=p).is_zero
if __name__=='__main__':
    main()
