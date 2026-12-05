"""Evaluate the unrestricted embedded-conic tangent map, with exact polynomial division."""
from pathlib import Path
from collections import Counter
import sys, hashlib
import sympy as sp
import yaml
from sympy.polys.matrices import DomainMatrix

p=13
coords=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
s,t,u=V=sp.symbols('s t u')
mons=[s*s,t*t,u*u,s*t,s*u,t*u]
rec=Path(__file__).resolve().parents[2]/'data/cyclic-triple-residual/instance.rec'
assert hashlib.sha256(rec.read_bytes()).hexdigest()=='79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d'
F=7*sp.sympify(yaml.safe_load(rec.read_text())['F'])
grad=sp.lambdify(coords,[sp.diff(F,c) for c in coords],cse=True)
points=[(1,i,j) for i in range(p) for j in range(p)]+[(0,1,i) for i in range(p)]+[(0,0,1)]
def rank(rows):
    return DomainMatrix.from_Matrix(sp.Matrix(rows)).convert_to(sp.GF(p)).rank()
def audit(row):
    perm,sl,q=row[:6],row[6:9],row[9:]
    base=[0]*6
    normal=[]
    for i,(v,k) in enumerate(zip(V,sl)):
        a,b=perm[2*i:2*i+2]
        base[a],base[b]=(0,v) if k==p else (v,k*v)
        normal.append(a if k==p else b)
    form=sum(a*b for a,b in zip(q,mons))
    poly=lambda z:sp.Poly(z,*V,modulus=p)
    H=poly(F.subs(dict(zip(coords,base)))).exquo(poly(form))
    evals=sp.lambdify(V,[base,form,H.as_expr(),mons],cse=True)
    rows=[]
    for pt in points:
        x,g,h,quads=evals(*pt)
        if g%p:continue
        df=grad(*x)
        rows.append([df[i]*j for i in normal for j in pt]+[h*m for j,m in enumerate(quads) if j!=next(i for i,v in enumerate(q) if v)]+[x[0]**3*x[3]**3])
    assert len(rows)==14
    r=rank([v[:-1] for v in rows])
    return 14-r,rank(rows)>r
if __name__=='__main__':
    groups=Counter()
    for line in sys.stdin:
        row=list(map(int,line.split()))
        groups[audit(row)]+=1
    print(groups)
