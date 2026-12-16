"""Audit two source-factor splittings and their constant linear combinations.

The nonzero determinant below excludes only constant mixing of these two
constructed remainders on the selected smooth formal branch. It is not
a full-current nonexactness result.
"""
import json
from pathlib import Path
import sympy as s
from frame_polynomial_reduction import build,audit
from line_exactness import compile_poly,evaluate,inverse,mv

ROOT=Path(__file__).resolve().parent

def main():
    M=build();xs=M['xs'];S,T=M['S'],M['T'];sigma=M['sigma']
    A=M['source'];base_s=M['As'];base_t=M['At']
    x0=xs[4]*S+xs[5]*T;y0=xs[6]*S+xs[7]*T
    splits={}
    for name,pair,poly in [('X0',xs[4:6],7*x0**2*y0**3),('Y0',xs[6:8],7*x0**3*y0**2)]:
        poly=s.Poly(s.expand(poly),S,T)
        v=s.Matrix([poly.coeff_monomial(S**(5-i)*T**i) for i in range(6)])
        splits[name]=(pair[0]*v,pair[1]*v)
    assert (sum((v[0] for v in splits.values()),s.zeros(6,1))/2-base_s).applyfunc(s.expand)==s.zeros(6,1)
    assert (sum((v[1] for v in splits.values()),s.zeros(6,1))/2-base_t).applyfunc(s.expand)==s.zeros(6,1)
    Q=[compile_poly(q.subs(sigma,0),xs) for q in M['Q']]
    J=[[compile_poly(q.diff(x).subs(sigma,0),xs) for x in xs[:7]] for q in M['Q']]
    prime=13;exponent=4;modulus=prime**exponent
    seed=[1,0,0,1,1,8,4,10,2,7]
    results=[]
    for increment in [0,1]:
        point=seed[:];point[7]+=prime*increment
        for _ in range(4):
            q=[evaluate(q,point,modulus) for q in Q]
            j=[[evaluate(q,point,modulus) for q in row] for row in J]
            correction=mv(inverse(j,modulus),q,modulus)
            point[:7]=[(v-c)%modulus for v,c in zip(point[:7],correction)]
        assert all(evaluate(q,point,modulus)==0 for q in Q)
        j=[[evaluate(q,point,prime) for q in row] for row in J]
        assert int(s.Matrix(j).det())%prime==8
        entry={'point':point,'free_va_increment':prime*increment,'checks':{'incidence_equations':'PASS','unit_minor':'PASS'},'splittings':{}}
        for name,(us,ut) in splits.items():
            M['As']=us;M['At']=ut
            result=audit(M,point,modulus)
            assert result is not None and result['on_incidence']
            entry['splittings'][name]={'polynomial_residual':result['polynomial_residual'],
                'normal_identity':result['normal_equation_identity'],
                'source_decomposition':result['incidence_audit']['source_equals_polynomial_residual_minus_exact_current']}
        results.append(entry)
    matrix=s.Matrix([[r['splittings'][k]['polynomial_residual'] for k in ['X0','Y0']] for r in results])
    determinant=int(matrix.det())%modulus
    assert determinant!=0
    valuation=0;d=determinant
    while d%prime==0:valuation+=1;d//=prime
    report={'prime':prime,'precision_exponent':exponent,'modulus':modulus,
        'source_splittings':'A7=S*a5+T*b5, from factoring either X0 or Y0; Euler splitting is their average',
        'average_identity':'PASS','points':results,'residual_matrix':[[int(v) for v in row] for row in matrix.tolist()],
        'residual_matrix_determinant_modulus':determinant,'determinant_valuation':valuation,
        'conclusion':'No nonzero constant linear combination of these two polynomial remainders vanishes on this smooth formal branch. Thus no constant blend of these two explicit partial currents alone solves the source.',
        'scope':'Two algebraic source splittings only. Variable coefficients create derivative terms; other polynomial or rational currents remain unrestricted.'}
    (ROOT/'frame-source-splittings.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
