"""Read scanner output on stdin and audit the unrestricted plane-conic differential."""
import hashlib
import sys
from collections import Counter
from pathlib import Path

import sympy as sp
import yaml

p = int(sys.argv[1])
record = Path(__file__).resolve().parents[2]/'data/cyclic-triple-residual/instance.rec'
assert hashlib.sha256(record.read_bytes()).hexdigest() == '79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d'
target = yaml.safe_load(record.read_text())
F = sp.sympify(target['F'])
X,x,y,a,b,w = coords = sp.symbols('X0 X1 Y0 Y1 Y2 X2')
assert target['q']==1 and sp.sympify(target['A'])==X**3*y**3
poly = sp.Poly(F,w)
C,beta = poly.nth(0),poly.nth(3)
assert sp.expand(F-C-beta*w**3-w**6)==0
values = sp.lambdify(coords[:-1],[7*C,7*beta]+[
    df for j in coords[:-1] for df in (sp.diff(7*C,j),sp.diff(7*beta,j))], 'math',cse=True)

def rank(matrix):
    rows = [[x%p for x in row] for row in matrix]
    i=0
    for j in range(len(rows[0])):
        pivot=next((k for k in range(i,len(rows)) if rows[k][j]),None)
        if pivot is None: continue
        rows[i],rows[pivot]=rows[pivot],rows[i]
        for k in range(i+1,len(rows)):
            c=rows[k][j]*pow(rows[i][j],-1,p)%p
            rows[k]=[(a-c*b)%p for a,b in zip(rows[k],rows[i])]
        i+=1
    return i

def inspect(row):
    A,B = row[:5],row[5:10]
    u,v,m,s,n = row[10:]
    nonpivots = sorted(set(range(5))-{next(i for i,h in enumerate(V) if h) for V in (A,B)})
    assert len(nonpivots)==3
    rows=[]
    for t in range(7):
        base=[(a+t*b)%p for a,b in zip(A,B)]
        L,M=u+t*v,m+s*t+n*t*t
        def mul(ab,cd):
            a,b=ab
            c,d=cd
            return ((a*c-b*d*M)%p,(a*d+b*c-b*d*L)%p)
        W=(0,1)
        W2=mul(W,W)
        W3=mul(W,W2)
        W4=mul(W,W3)
        C7,beta7,*der=values(*base)
        assert (C7-7*M**3)%p==(beta7-7*(L**3-3*L*M))%p==0
        H=tuple((W4[i]-L*W3[i]+(L*L-M)*W2[i]-L*M*W[i]+(i==0)*M*M)%p for i in range(2))
        columns=[]
        for j in nonpivots:
            grad=((der[2*j]+der[2*j+1]*W3[0])%p,der[2*j+1]*W3[1]%p)
            columns.extend(mul(grad,z) for z in ((1,0),(t,0),W))
        columns.extend(mul(H,z) for z in ((1,0),(t,0),(t*t,0),W,(0,t)))
        columns.append((base[0]**3*base[2]**3,0))
        rows.extend(zip(*columns))
    r=rank([row[:-1] for row in rows])
    return 14-r,rank(rows)>r

summary=Counter()
examples={}
patterns=Counter()
for line in sys.stdin:
    if not line.strip(): continue
    row=list(map(int,line.split()))
    u,v,m,s,n=row[10:]
    a,b,d=(4*m-u*u)%p,(2*s-u*v)%p,(4*n-v*v)%p
    kind='smooth' if (4*a*d-b*b)%p else 'pair' if any((a,b,d)) else 'double'
    tangent,obstruct=inspect(row)
    key=(kind,tangent,obstruct)
    summary[key]+=1
    if kind=='pair' and obstruct and tangent>=2:
        examples.setdefault(key,row)
        patterns[tuple(i for i in range(5) if row[i]==row[i+5]==0)]+=1
print(dict(sorted(summary.items())))
print('target-sensitive pairs:',examples)
print('identically zero base coordinates on sensitive pairs:',dict(patterns))
