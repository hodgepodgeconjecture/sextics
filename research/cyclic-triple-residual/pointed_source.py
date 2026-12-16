"""Select projective points and screen unrestricted conics at 13. See pointed-source.md."""
from itertools import product
from collections import Counter
from functools import lru_cache
import sys
from paired_plane_audit import F, coords, grad, p, sp, rank
protected=sp.lambdify(coords,F,cse=True)
terms=sp.Poly(F,*coords).terms()
def normalize(x):
    f=pow(next(k for k in x if k),-1,p)
    return tuple(k*f%p for k in x)
@lru_cache(None)
def symmetries():
    roots=[v for v in range(1,p) if pow(v,6,p)==1]
    group=[]
    for end in product(roots,repeat=5):
        g=(1,)+end
        if all(sp.prod(v**k for v,k in zip(g,m))%p==1 for m,c in terms):group.append(g)
    assert len(group)==18
    return group
def orbit(x):
    return {normalize([v*w%p for v,w in zip(g,x)]) for g in symmetries()}
def centers():
    reps=set()
    for i in range(6):
        for tail in product(range(p),repeat=5-i):
            x=(0,)*i+(1,)+tail
            if protected(*x)%p:continue
            reps.add(min(orbit(x)))
    return reps
def conic_orbit(pts):
    return {tuple(sorted(normalize([v*w%p for v,w in zip(g,x)]) for x in pts))
            for g in symmetries()}
def audit(row):
    P,A,B=row[:6],row[6:12],row[12:18]
    l,m,c,d,e=row[18:]
    matrix=[]
    pts=[]
    for s,t in [(s,1) for s in range(p)]+[(1,0)]:
        L=(l*s+m*t)%p
        Q=(c*s*s+d*s*t+e*t*t)%p
        x=tuple((-Q*z+L*(s*a+t*b))%p for z,a,b in zip(P,A,B))
        assert protected(*x)%p==0 and any(x)
        pts.append(normalize(x))
        matrix.append([f*j%p for f in grad(*x) for j in (s*s,s*t,t*t)]+[x[0]**3*x[3]**3%p])
    assert len(set(pts))==14
    r=rank([v[:-1] for v in matrix])
    return tuple(sorted(pts)),14-r,rank(matrix)>r
def plane_type(row):
    P,A,B=row[:6],row[6:12],row[12:18]
    if rank([col[:2]+col[3:] for col in (P,A,B)])==2:return 'axis'
    cols=list(zip(P,A,B))
    # Nonzero parallel columns can be paired; a zero column pairs with any leftover.
    directions=Counter(normalize(x) for x in cols if any(x))
    needed=sum(v%2 for v in directions.values())
    if all(v<=2 for v in directions.values()) and len(directions)==3 and needed==6-sum(directions.values()):
        return 'paired'
    return 'other'
def report(log, lines):
    point_counts={}
    for line in open(log):
        *x,n=map(int,line.split())
        assert tuple(x) not in point_counts
        point_counts[tuple(x)]=n
    assert centers()==set(point_counts)
    seen_counts=Counter()
    catalogue={}
    examples={}
    orbit_keys={}
    for line in lines:
        row=list(map(int,line.split()))
        assert len(row)==23
        pts,n,hit=audit(row)
        center=tuple(row[:6])
        assert center in pts and center in point_counts
        seen_counts[center]+=1
        if pts not in catalogue:
            family=conic_orbit(pts)
            key=min(family)
            for c in family:
                catalogue[c]=(plane_type(row),n,hit)
                orbit_keys[c]=key
        key=orbit_keys[pts]
        if key not in examples or row<examples[key]:examples[key]=row
        assert catalogue[pts]==(plane_type(row),n,hit)
    assert all(seen_counts[x]==n for x,n in point_counts.items())
    incidences=Counter(x for conic in catalogue for x in conic)
    for x,n in point_counts.items():
        for y in orbit(x): assert incidences[y]==n
    print('Point orbits:',len(point_counts),'points:',sum(len(orbit(x)) for x in point_counts))
    print('Pointed records:',sum(seen_counts.values()),'incidences:',sum(incidences.values()))
    print('Conic orbits:',len(examples),'conics by (plane type, tangent dimension, source rank increase):',Counter(catalogue.values()))
    print('Nonzero source restriction:',sum(any(x[0]*x[3] for x in c) for c in catalogue))
    for pts,row in sorted(examples.items()):
        print(*row, '|', *catalogue[pts], '| orbit size',len(conic_orbit(pts)))
    return catalogue
if __name__=='__main__':
    if sys.argv[1]=='centers':
        for pt in sorted(centers()):print(*pt)
    else:
        report(sys.argv[1],sys.stdin)
