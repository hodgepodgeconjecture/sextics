"""Dualizing trace and quadratic Kuranishi equations for the x=b=0 seed at 13."""
import sympy as sp
from selected_cubic_seed_audit import monomials
S,Z,T,t=sp.symbols('S Z T t')
p,k,r=13,10,2
def red(f,*vars):
    return sp.Poly(f,*vars,modulus=p).as_expr()
def kernel(M):
    from sympy.polys.matrices import DomainMatrix
    rows=DomainMatrix.from_Matrix(M).convert_to(sp.GF(p)).nullspace().to_Matrix()
    return [list(row) for row in rows.tolist()]
def coeff(f):
    poly=sp.Poly(f,S,Z,T)
    return sp.Matrix([poly.coeff_monomial(a) for a in monomials(6)])
g=Z**2+7*S*Z+S**2
h=sp.div(Z**6+k*S**3*Z**3+S**6,g,Z)[0]
assert red(g*h-Z**6-k*S**3*Z**3-S**6,S,Z)==0
basis=(S,Z,T)
gb=[m for m in monomials(2) if m!=Z**2]
hb=monomials(4)
J=sp.Matrix.hstack(*(coeff(f) for f in [v*m for v in
    (k*r*T**2*(S**3+Z**3),6*r**5*T**5,k*r*T*S*Z**3) for m in basis]
    +[-h*m for m in gb]+[-g*m for m in hb]))
def dot(c,m):return sum(a*b for a,b in zip(c,m))
def motions(row):
    return [dot(row[j:j+3],basis) for j in (0,3,6)]+[dot(row[9:14],gb),dot(row[14:],hb)]
vs=kernel(J)
assert len(vs)==4
motions4=[motions(v) for v in vs]
z=sp.Symbol('z')
univ=lambda f:sp.Poly(f.subs({S:1,Z:z}),z,modulus=p)
G=univ(g)
ih=sp.invert(univ(h),G)
P=sp.zeros(4)
for i,(x,_,b,_,_) in enumerate(motions4):
    for j,(xx,_,bb,_,_) in enumerate(motions4):
        det=sp.expand(x*bb-xx*b).coeff(T,1)
        P[i,j]=int(((univ(det)*ih)%G).nth(1))*pow(6*r**5,-1,p)%p
print('motions',motions4,'trace matrix',P)
l=sp.symbols('l:4')
x,a,b,dg,dh=[dot(l,C) for C in zip(*motions4)]
# Second-order coefficient of the full F on (S,tx,Z,T,rT+ta,tb).
Q=15*r**4*T**4*a**2+k*(x*T*a*(S**3+Z**3)+S**2*T*r*T*b**2+
    S*x*(r*T)**3*b+S*Z**3*a*b)-dg*dh
cov=kernel(J.T)
K=[red(dot(v,coeff(Q)),*l) for v in cov]
print('quadratic obstructions',K)
# Degree-two obstructions see only the two motions with a T^2 factor correction.
rows=list(monomials(6))
idx=[i for i,m in enumerate(rows) if m.as_powers_dict().get(T,0)==4]
D=J[idx,:]
binary=[red(dot(v,coeff(Q)[idx,:]),*l) for v in kernel(D.T)]
print('binary degree two',binary)
assert len(binary)==2 and all(not f.has(l[0],l[2]) for f in binary)
assert int(sp.resultant(*[f.subs(l[3],1) for f in binary],l[1]))%p
assert any(int(f.subs(dict(zip(l,(0,1,0,0)))))%p for f in binary)
assert P[1,3]!=0 and P.rank()==2
# Independently extract all diagonal and mixed coefficients from the protected F.
import hashlib
from pathlib import Path
import yaml
path=Path(__file__).resolve().parents[2]/'data/cyclic-triple-residual/instance.rec'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d'
poly=sp.sympify(yaml.safe_load(path.read_text())['F'])
X0,X1,X2,Y0,Y1,Y2=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
for i in range(4):
    for j in range(i,4):
        point=dict.fromkeys(l,0)
        point[l[i]]=point[l[j]]=1
        xx,aa,bb,gg,hh=[f.subs(point) for f in (x,a,b,dg,dh)]
        line={X0:S,X1:t*xx,X2:Z,Y0:T,Y1:r*T+t*aa,Y2:t*bb}
        actual=sp.Poly((7*poly).subs(line)-7*(g+t*gg)*(h+t*hh),t).nth(2)
        assert red(actual-7*Q.subs(point),S,Z,T)==0
