"""Geometry-selected rational current search with powers of the cofactor P.

The normalization Pi/P is the natural rational tangent projector. Its
low numerator degrees and source-gradient companions are tested together.
No unrestricted rational-current conclusion is inferred from failure.
"""
import argparse,hashlib,itertools,json,time
from pathlib import Path
import numpy as np
import sympy as s
from flint import nmod_mat
from frame_current_jets import current_jets,Jet
from frame_diagonal_quartic_search import diagonal_characters

ROOT=Path(__file__).resolve().parent

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=14)
    ap.add_argument('--output',type=Path,default=ROOT/'frame-rational-current.json')
    ap.add_argument('--matrix-output',type=Path);args=ap.parse_args();start=time.monotonic()
    data=current_jets(args.degree);M=data['model'];xs=M['xs']
    G,weights,characters,_,_=diagonal_characters(M)
    point,P,Pi,divPi=data['point'],data['P'],data['Pi'],data['divPi']
    DP=[sum((Pi[i][j]*data['P_gradient'][i] for i in range(10)),Jet(0)) for j in range(10)]
    cache={():Jet(1)}
    def monomial(t):
        if t not in cache:cache[t]=monomial(t[:-1])*point[t[-1]]
        return cache[t]
    def compile(q):
        ans=[]
        for ex,c in s.Poly(q,*xs).terms():
            n,d=s.fraction(c);co=int(n)*pow(int(d),-1,13)%13
            mono=tuple(j for j,v in enumerate(ex) for _ in range(v))
            if co:ans.append((co,mono))
        return ans
    def evaluate(q):return sum((c*monomial(m) for c,m in compile(q)),Jet(0))
    basis=[];counts={}
    for power,degrees in [(0,[1]),(1,[2]),(2,[0,3]),(3,[1])]:
        before=len(basis)
        for degree in degrees:
            for j in range(10):
                for mono in itertools.combinations_with_replacement(range(10),degree):
                    if all((sum(w[i//2] for i in mono)-w[j//2]-c+power*sum(w))%6==0 for w,c in zip(weights,characters)):
                        basis.append((power,j,s.prod(xs[i] for i in mono)))
        counts[f'P_power_{power}']=len(basis)-before
    # Source-gradient quintics: A_X0 and A_Y0 evaluated on the framed line.
    S,T=M['S'],M['T'];x0=xs[4]*S+xs[5]*T;y0=xs[6]*S+xs[7]*T
    before=len(basis)
    for polynomial,rows in [(21*x0**2*y0**3,[8,9]),(21*x0**3*y0**2,[0,1])]:
        poly=s.Poly(s.expand(polynomial),S,T)
        for j in rows:
            for k in range(6):
                numerator=poly.coeff_monomial(S**(5-k)*T**k)
                for ex,co in s.Poly(numerator,*xs).terms():
                    if co:
                        assert all((sum(ex[i]*w[i//2] for i in range(10))-w[j//2]-c+sum(w))%6==0 for w,c in zip(weights,characters))
                basis.append((1,j,numerator))
    counts['source_gradient_over_P']=len(basis)-before
    assert counts=={'P_power_0':16,'P_power_1':96,'P_power_2':392,'P_power_3':28,'source_gradient_over_P':24}
    print('Rational candidate counts:',counts,flush=True)
    pp=[Jet(1)]
    for _ in range(4):pp.append(pp[-1]*P)
    pinv=P.inv();minori=data['minor'].inv()
    low=np.array([sum(e)<args.degree for e in Jet.exps]);checked=[]
    columns=[]
    for k,(power,j,numerator) in enumerate(basis):
        value=evaluate(numerator)
        polynomial_divergence=value*divPi[j]
        for i,x in enumerate(xs):
            derivative=s.diff(numerator,x)
            if derivative:polynomial_divergence=polynomial_divergence+evaluate(derivative)*Pi[i][j]
        col=pp[4-power]*polynomial_divergence-power*pp[3-power]*value*DP[j]
        if k in [0,16,112,116,504,532]:
            denominator=Jet(1)
            for _ in range(power):denominator=denominator*pinv
            direct=sum(((Pi[row][j]*value*denominator*minori).diff(v)
                        for v,row in enumerate([7,8,9])),Jet(0))*data['minor']
            assert np.all((direct*pp[4]-col).a[low]==0)
            checked.append(k)
        columns.append(col.a)
        if (k+1)%150==0:print('Built rational columns',k+1,'/',len(basis),flush=True)
    source=(data['residual']*pp[4]).a.astype(np.uint8)
    matrix=np.stack(columns,axis=1).astype(np.uint8)
    if args.matrix_output:np.savez_compressed(args.matrix_output,matrix=matrix,source=source)
    A=nmod_mat(matrix.tolist(),13);aug=nmod_mat(np.column_stack((matrix,source)).tolist(),13)
    rank,arank=A.rank(),aug.rank();certificate={}
    if arank==len(basis)+1:
        rr,r=aug.transpose().rref();assert r==arank
        rows=[next(j for j in range(matrix.shape[0]) if rr[i,j]) for i in range(r)]
        det=int(nmod_mat([matrix[i].tolist()+[int(source[i])] for i in rows],13).det());assert det
        certificate={'augmented_minor_rows':rows,'augmented_minor_determinant_mod13':det}
        conclusion='No rational current in this finite constant-coefficient span, in characteristic zero: the augmented matrix has rank one greater than the number of candidates.'
    elif rank==arank:
        rr,r=aug.rref();coeff=[0]*len(basis)
        for i in range(r):coeff[next(j for j in range(len(basis)) if rr[i,j])]=int(rr[i,len(basis)])
        assert A*nmod_mat([[v] for v in coeff],13)==nmod_mat([[int(v)] for v in source],13)
        certificate={'modular_fit_coefficients':coeff};conclusion='Finite-jet modular fit found; global reconstruction and exact verification required.'
    else:conclusion='Modular rank gap with rank deficiency; no characteristic-zero exclusion asserted.'
    report={'prime':13,'jet_total_degree':args.degree,'jet_coefficients':len(Jet.exps),
        'candidate':'Pi*l; sum of the specified P-denominator families and source-gradient quintics/P',
        'counts':counts,'total_unknowns':len(basis),'coefficient_rank':rank,'augmented_rank':arank,
        'clearing_factor':'P^4','matrix_and_source_uint8_sha256':hashlib.sha256(matrix.tobytes()+source.tobytes()).hexdigest(),
        'rank_certificate':certificate,'conclusion':conclusion,'checks':data['checks']|{'source_gradient_characters':'PASS','independent_rational_divergence':'PASS'},
        'independent_rational_columns':checked,'intrinsic_check_maximum_degree':args.degree-1,
        'seconds':round(time.monotonic()-start,3),
        'scope':'The finite span explicitly generated by this script; not all rational functions with denominator dividing P^3 and not a global nonexactness result.'}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='rank_certificate'},indent=2))

if __name__=='__main__':main()
