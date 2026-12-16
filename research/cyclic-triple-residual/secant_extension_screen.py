"""Search the exceptional ordinary secant condition using all affine Gamma(F_169) pairs."""
from conjugate_pair_gate import add,mul,inv,neg,power
from itertools import combinations
from collections import Counter
def plus(*a):
    v=0
    for k in a:v=add[v,k]
    return v
def prod(*a):
    v=1
    for k in a:v=mul[v,k]
    return v
def sub(a,b):return add[a,neg[b]]
def quotient(a,b):
    assert b
    return mul[a,inv[b]]
points=[(x,b) for x in range(169) for b in range(169)
        if not plus(1,power[6,x],mul[10,power[3,x]],power[6,b])]
summary=Counter()
for (x,b),(y,c) in combinations(points,2):
    if x==y:
        summary['constant slope']+=1;continue
    v=quotient(sub(c,b),sub(y,x))
    # Partial derivatives along the chord b=b0+v*(w-x).
    def branch(x,b,delta):
        f1=plus(1,power[3,x])
        df=plus(prod(6,power[5,x]),prod(30%13,power[2,x]),prod(6,v,power[5,b]))
        ddf=plus(prod(30%13,power[4,x]),prod(60%13,x),prod(30%13,v,v,power[4,b]))
        h=quotient(df,delta)
        dh=quotient(sub(prod(7,ddf),h),delta)
        return f1,h,dh
    f,h,dh=branch(x,b,sub(x,y));g,j,dj=branch(y,c,sub(y,x))
    if not h or not j:
        assert (not h and f) or (not j and g)
        summary['nonsimple selected root']+=1;continue
    if not f or not g:
        summary['one cubic root' if f or g else 'two cubic roots']+=1;continue
    if f==g:
        summary['zero trace']+=1;continue
    l1,l2=quotient(h,f),quotient(j,g)
    slope=quotient(sub(l2,l1),sub(y,x))
    errors=[sub(plus(prod(3,power[2,z],l),prod(f0,slope)),h1)
            for z,l,f0,h1 in ((x,l1,f,dh),(y,l2,g,dj))]
    summary['generic obstruction' if any(errors) else 'exceptional identity']+=1
    if not any(errors): print('survives the binary-degree-two test:',x,b,y,c)
print(len(points),summary)
special=[pt for pt in points if power[3,pt[0]]==12]
checked=0
for (x,b),(y,c) in combinations(special,2):
    if x==y:continue
    v=quotient(sub(c,b),sub(y,x))
    def endpoint_h(x,b,delta):
        return quotient(plus(prod(6,power[5,x]),prod(30%13,power[2,x]),prod(6,v,power[5,b])),delta)
    h,j=endpoint_h(x,b,sub(x,y)),endpoint_h(y,c,sub(y,x))
    assert h and j and prod(b,b,j)!=prod(c,c,h)
    checked+=1
assert len(points)==156 and summary=={'constant slope':375,'nonsimple selected root':108,
    'one cubic root':2412,'two cubic roots':108,'zero trace':762,'generic obstruction':8325}
assert checked==108
print('PASS: the 108 two-root pairs have unit normal pivots at 13.')
