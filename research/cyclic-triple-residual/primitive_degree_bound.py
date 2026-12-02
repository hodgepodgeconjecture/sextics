"""Weighted determinant and Bezout bounds for the degree of a primitive.
No primitive, good reduction, or characteristic-zero nonexactness asserted.
"""
import functools, json, math
from fractions import Fraction
from pathlib import Path
import sympy as s
from endpoint_projection import construct

ROOT=Path(__file__).resolve().parent

def main():
    M=construct();vs=(M['params'][2],)+M['unknown'];neg=-10**9
    @functools.lru_cache(None)
    def exponents(q):return tuple(ex for ex,co in s.Poly(q,*vs).terms() if co)
    def one(S,R):
        # K,a,b,c,d,e,f,L,z: endpoint and direction weights.
        weights=(S,R,R,R,2*S+R,S+2*R,3*R,S,3*S)
        def degree(q):return max((sum(a*b for a,b in zip(ex,weights)) for ex in exponents(q)),default=neg)
        def detdegree(A):
            ds=[[degree(q) for q in row] for row in A.tolist()]
            dp={0:0}
            for row in ds:
                nxt={}
                for mask,v in dp.items():
                    for j,d in enumerate(row):
                        if mask>>j&1 or d==neg:continue
                        target=mask|(1<<j);nxt[target]=max(nxt.get(target,neg),v+d)
                dp=nxt
            return dp.get((1<<len(ds))-1,neg)
        hj=detdegree(M['J']);tt=detdegree(M['T']);ss=neg
        for j,q in enumerate(M['grad']):
            if not q:continue
            A=M['T'].copy();A[:,j]=M['source'];ss=max(ss,degree(q)+detdegree(A))
        cramer=[]
        for par in M['params'][:2]:
            rhs=s.Matrix([f.diff(par) for f in M['F']]);row=[]
            for j in range(8):
                A=M['J'].copy();A[:,j]=rhs;row.append(detdegree(A))
            cramer.append(row)
        U=tt+3*S
        # H, T, and S have no explicit delta dependence; the delta quotient
        # derivative therefore contains only the implicit velocity terms.
        assert all(not q.has(M['params'][1]) for q in list(M['J'])+list(M['T'])+list(M['source'])+list(M['grad']))
        N=max(U+2*hj,U+hj+max(v-w for v,w in zip(cramer[0],weights[1:])),
              ss+hj+max(v-w for v,w in zip(cramer[1],weights[1:])))
        multiplier=max(N+S,3*hj)
        eqdegrees=[degree(q) for q in M['F']]
        cover_degree=math.prod(weights);bezout=math.prod(eqdegrees)
        bound=Fraction(multiplier*bezout,cover_degree)
        return {'endpoint_weight':S,'direction_weight':R,'weights':list(weights),
            'equation_degrees':eqdegrees,'J_degree_bound':hj,'T_degree_bound':tt,'S_degree_bound':ss,
            'cramer_degree_bounds':cramer,'omega_numerator_degree_bound':N,
            'primitive_multiplier':multiplier,'monomial_cover_degree':cover_degree,
            'cover_curve_degree_bound':bezout,'primitive_pole_degree_bound':int(bound),
            'rational_bound':[bound.numerator,bound.denominator]}
    candidates=[one(S,R) for S in range(1,9) for R in range(1,9) if math.gcd(S,R)==1]
    best=min(candidates,key=lambda q:Fraction(*q['rational_bound']))
    report={'coefficient_field':'Q(xi,delta)','variables':list(map(str,vs)),
            'ordinary_bound':97*6**7*4,'equal_weights':next(q for q in candidates if q['endpoint_weight']==q['direction_weight']==1),
            'best_in_tested_grid':best,'grid':'1<=endpoint,direction<=8, relatively prime',
            'scope':'Conservative pole-degree bound for a hypothetical characteristic-zero rational primitive, using the monomial-cover Bezout argument in primitive-denominator-bridge.md. Not a primitive or nonexactness verdict.'}
    (ROOT/'primitive-degree-bound.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
