"""Reconstruct and directly verify exact kernels for the CH support screen.

The modular primes propose rational coefficients. Acceptance depends only
on exact six-variable polynomial identities and independent free columns.
"""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sympy as s


def add(*polys):
    out={}
    for p in polys:
        for e,c in p.items():out[e]=out.get(e,0)+c
    return {e:c for e,c in out.items() if c}

def scale(p,c):return {e:c*v for e,v in p.items() if c*v}

def mul(p,q):
    out={}
    for e,c in p.items():
        for f,d in q.items():
            k=tuple(x+y for x,y in zip(e,f));out[k]=out.get(k,0)+c*d
    return {e:c for e,c in out.items() if c}

def diff(p,i):
    out={}
    for e,c in p.items():
        if e[i]:
            f=list(e);f[i]-=1;out[tuple(f)]=c*e[i]
    return out

def rational_reconstruct(x,modulus):
    bound=math.isqrt(modulus//2)
    r0,r1=modulus,x;t0,t1=0,1
    while abs(r1)>bound:
        q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
    if not t1 or abs(t1)>bound or math.gcd(r1,t1)!=1 or (r1-x*t1)%modulus:
        raise ValueError('More primes are needed for rational reconstruction')
    return Fraction(r1,t1)

def verify(payload):
    x0,x1,y0,y1,y2,w=z=s.symbols('X0 X1 Y0 Y1 Y2 w')
    base=z[:5]
    B=x0**3+x0*y1*y2+x1*y0*y1
    C=7*sum(t**6 for t in base)+5*(x0**3*x1*y0*y1+x0**2*y0*y1*y2**2+x0*x1*y1**3*y2)
    H=s.diff(B,x1)*s.diff(C,y0)-s.diff(B,y0)*s.diff(C,x1)
    poly=lambda expr:{e:int(c) for e,c in s.Poly(expr,*z).terms() if c}
    F=poly(7*w**6+5*B*w**3+C);D=poly(C*H)
    Fj=[diff(F,i) for i in range(6)];Dj=[diff(D,i) for i in range(6)]
    Bj=[poly(s.diff(B,t)) for t in base]
    free=[(r[0],r[1],tuple(r[2])) for r in payload['free_coordinates']]
    for index,vector in enumerate(payload['vectors']):
        U=[{} for _ in range(5)];V=[{} for _ in range(5)];lookup={}
        for kind,j,ex,c in vector['terms']:
            ex=tuple(ex);lookup[kind,j,ex]=c
            (U if kind=='U' else V)[j][ex+(0,)]=c
        assert lookup.get(free[index])==vector['scale']!=0
        assert all(not lookup.get(coord,0) for j,coord in enumerate(free) if j!=index)
        # Construct all six numerator components directly, clearing 42.
        wp3={(0,0,0,0,0,3):1};wp1={(0,0,0,0,0,1):1}
        numerators=[scale(add(ui,mul(wp3,vi)),42) for ui,vi in zip(U,V)]
        numerators.append(scale(mul(wp1,add(*(mul(bj,vj) for bj,vj in zip(Bj,V)))),-5))
        first=add(*(mul(fi,ni) for fi,ni in zip(Fj,numerators)))
        second=add(mul(D,add(*(diff(ni,i) for i,ni in enumerate(numerators)))),
                   scale(add(*(mul(di,ni) for di,ni in zip(Dj,numerators))),-1))
        assert not first,('normal equation',index,len(first))
        assert not second,('divergence equation',index,len(second))
    return {'exact_kernel_vectors':len(payload['vectors']),
            'independence':'diagonal nonzero free-coordinate submatrix',
            'six_component_normal_equations':'PASS',
            'six_component_divergence_equations':'PASS',
            'coefficient_rank_upper_bound':3734-len(payload['vectors'])}

def reconstruct(paths):
    data=[json.loads(Path(p).read_text()) for p in paths]
    metadata=data[0]['metadata'];free=data[0]['free_columns']
    assert len(metadata)==3734 and len(free)==12
    assert all(d['metadata']==metadata and d['free_columns']==free for d in data)
    primes=[d['prime'] for d in data];modulus=math.prod(primes)
    vectors=[]
    for index in range(len(free)):
        residues=[d['vectors'][index] for d in data]
        entries={}
        for j in set().union(*(set(r) for r in residues)):
            value=0;mod=1
            for prime,column in zip(primes,residues):
                value+=mod*((column.get(j,0)-value)*pow(mod,-1,prime)%prime);mod*=prime
            entries[int(j)]=rational_reconstruct(value,modulus)
        denominator=math.lcm(*(f.denominator for f in entries.values()))
        terms=[]
        for j,value in sorted(entries.items()):
            kind,i,ex=metadata[j];terms.append([kind,i,ex,int(value*denominator)])
        vectors.append({'scale':denominator,'terms':terms})
    return {'support':'C7*H7','primes_used_for_discovery':primes,
            'free_coordinates':[metadata[j] for j in free], 'vectors':vectors}

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--modular',nargs='+')
    ap.add_argument('--kernel',required=True)
    ap.add_argument('--report')
    args=ap.parse_args()
    if args.modular:
        payload=reconstruct(args.modular)
    else:
        payload=json.loads(Path(args.kernel).read_text())
    report=verify(payload)
    if args.modular:
        Path(args.kernel).write_text(json.dumps(payload,separators=(',',':'))+'\n')
    if args.report:Path(args.report).write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
