"""Complete strict numerator system for selected conical denominators.

Screen over a finite field. A negative answer is NOT automatically a
characteristic-zero obstruction: ranks can change at the chosen prime.
The normalized characteristic-zero system is complete by the conical
strictification result in docs/05-computation.md.
"""
import argparse
import hashlib
import json
import time
from pathlib import Path
import sympy as s
import yaml
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent

def compositions(d, n=5):
    if n == 1:
        yield (d,)
    else:
        for j in range(d+1):
            for tail in compositions(d-j, n-1):
                yield (j,)+tail

def char(e):
    return ((e[0]+2*e[4]) % 3, sum(e[2:]) % 2)

def main(support, prime, output, construct_only, kernel_output=None, minor_output=None):
    start = time.monotonic()
    z = s.symbols('X0 X1 Y0 Y1 Y2')
    x0,x1,y0,y1,y2 = z
    B = x0**3+x0*y1*y2+x1*y0*y1
    C = 7*sum(t**6 for t in z)+5*(x0**3*x1*y0*y1+x0**2*y0*y1*y2**2+x0*x1*y1**3*y2)
    record=yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    w=s.Symbol('X2')
    protected=s.sympify(record['F'],locals={str(t):t for t in (*z,w)})
    assert s.expand(7*protected-(7*w**6+5*B*w**3+C))==0
    assert record['q']==1 and s.sympify(record['A'])==x0**3*y0**3
    Delta = 25*B**2-28*C
    H = s.diff(B,x1)*s.diff(C,y0)-s.diff(B,y0)*s.diff(C,x1)
    options = {'H': H, 'CH': C*H, 'CD': C*Delta, 'CDH': C*Delta*H,
               'XCH': x0*C*H, 'XCDH': x0*C*Delta*H}
    D = s.Poly(options[support], *z)
    e = D.total_degree()
    dt = {ex: int(c) for ex,c in D.terms()}
    dchar = char(next(iter(dt)))
    assert all(sum(ex)==e and char(ex)==dchar for ex in dt)
    def terms(poly):
        return {ex: int(c) for ex,c in s.Poly(poly,*z).terms() if c}
    Cj = [terms(s.diff(C,t)) for t in z]
    Bj = [terms(s.diff(B,t)) for t in z]
    cross = [terms(14*s.diff(C,t)-25*B*s.diff(B,t)) for t in z]
    DBj = [terms(D.as_expr()*s.diff(B,t)) for t in z]
    cols = []
    metadata = []
    def append(block, j, ex):
        column = {}
        def put(rowblock, ex2, value):
            key=(rowblock,ex2)
            column[key]=(column.get(key,0)+value) % prime
        def product(rowblock, poly, factor=1):
            for ee, value in poly.items():
                put(rowblock, tuple(a+b for a,b in zip(ex,ee)), factor*value)
        def divergence(rowblock, factor=1):
            for ee,value in dt.items():
                coefficient=factor*value*(ex[j]-ee[j])
                if not coefficient:
                    continue
                exponent=list(a+b for a,b in zip(ex,ee));exponent[j]-=1
                assert min(exponent)>=0
                put(rowblock,tuple(exponent),coefficient)
        if block == 'U':
            product(0,Cj[j]);product(1,Bj[j],70);divergence(3,42)
        else:
            product(1,cross[j]);divergence(2);product(3,DBj[j],-5)
        cols.append({k:v for k,v in column.items() if v})
        metadata.append((block,j,ex))
    # A has character (0,1); each component contributes the coordinate character.
    for block,degree in [('U',e+1),('V',e-2)]:
        for j in range(5):
            ej=tuple(int(i==j) for i in range(5));jc=char(ej)
            target=((dchar[0]+jc[0])%3,(dchar[1]+1+jc[1])%2)
            for ex in compositions(degree):
                if char(ex)==target:
                    append(block,j,ex)
    source={(0,ex): value%prime for ex,value in terms(7*x0**3*y0**3*D.as_expr()).items()}
    keys=sorted(set(source).union(*(set(col) for col in cols)))
    row_index={key:i for i,key in enumerate(keys)}
    report={'support':support,'degree':e,'prime':prime,'unknowns':len(cols),'rows':len(keys),
            'nonzero_coefficients':sum(map(len,cols)),
            'equations':['grad(C).U=7*A*D','70*grad(B).U+(14*grad(C)-25*B*grad(B)).V=0',
                         'D*div(V)-grad(D).V=0','42*(D*div(U)-grad(D).U)-5*D*grad(B).V=0'],
            'scope':'Finite-field result only. Do not infer characteristic-zero nonexistence from modular inconsistency.'}
    print(json.dumps(report),flush=True)
    if construct_only:
        return
    matrix=nmod_mat(len(keys),len(cols)+1,prime)
    digest=hashlib.sha256()
    for j,col in enumerate(cols):
        for key,value in sorted(col.items()):
            i=row_index[key];matrix[i,j]=value
            digest.update(f'{i},{j},{value};'.encode())
    for key,value in sorted(source.items()):
        matrix[row_index[key],len(cols)]=value
    print('matrix constructed',round(time.monotonic()-start,3),flush=True)
    reduced,aug_rank=matrix.rref(inplace=True)
    inconsistent=(aug_rank>0 and all(reduced[aug_rank-1,j]==0 for j in range(len(cols)))
                  and reduced[aug_rank-1,len(cols)]!=0)
    rank=aug_rank-int(inconsistent)
    report.update({'coefficient_rank':rank,'augmented_rank':aug_rank,'nullity':len(cols)-rank,
                   'consistent':not inconsistent,'matrix_sparse_sha256':digest.hexdigest(),
                   'elapsed_seconds':round(time.monotonic()-start,3)})
    if kernel_output or minor_output:
        # In an inconsistent augmented RREF, the final source pivot has
        # already zeroed the RHS in every preceding row; the coefficient
        # block is still exactly the RREF of the homogeneous system.
        pivots=[next(j for j in range(len(cols)) if reduced[i,j]) for i in range(rank)]
        free=sorted(set(range(len(cols)))-set(pivots))
    if minor_output:
        selected=pivots+([len(cols)] if inconsistent else [])
        transposed=nmod_mat(len(selected),len(keys),prime)
        for j,original in enumerate(selected):
            col=cols[original] if original<len(cols) else source
            for key,value in col.items():transposed[j,row_index[key]]=value
        tr,rr=transposed.rref(inplace=True)
        assert rr==len(selected)
        selected_rows=[next(j for j in range(len(keys)) if tr[i,j]) for i in range(rr)]
        square=nmod_mat(rr,rr,prime)
        for j,original in enumerate(selected):
            col=cols[original] if original<len(cols) else source
            for i,row in enumerate(selected_rows):square[i,j]=col.get(keys[row],0)
        determinant=int(square.det())
        assert determinant
        certificate={'prime':prime,'rows':selected_rows,'columns':selected,
                     'determinant':determinant,'order':rr,
                     'matrix_sparse_sha256':digest.hexdigest()}
        Path(minor_output).write_text(json.dumps(certificate,indent=2)+'\n')
        report['verified_augmented_minor']={'order':rr,'determinant':determinant}
    if kernel_output:
        kernels=[]
        for j in free:
            vector={j:1}
            for i,k in enumerate(pivots):
                value=-int(reduced[i,j]) % prime
                if value:vector[k]=value
            kernels.append(vector)
        Path(kernel_output).write_text(json.dumps({'prime':prime,'metadata':metadata,
                    'free_columns':free,'vectors':kernels,'coefficient_rank':rank})+'\n')
        report['exported_kernel_vectors']=len(kernels)
        report['kernel_nonzero_coefficients']=sum(map(len,kernels))
    if not inconsistent:
        solution=[0]*len(cols)
        for i in range(rank):
            j=next(j for j in range(len(cols)) if reduced[i,j])
            solution[j]=int(reduced[i,len(cols)])
        actual={}
        for value,col in zip(solution,cols):
            if value:
                for key,c in col.items():actual[key]=(actual.get(key,0)+value*c)%prime
        assert all((actual.get(key,0)-source.get(key,0))%prime==0 for key in keys)
        report['modular_solution']=[{'kind':b,'component':j,'exponent':ex,'coefficient':value}
                                     for (b,j,ex),value in zip(metadata,solution) if value]
    if output:
        Path(output).write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='modular_solution'},indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--support',choices=['H','CH','CD','CDH','XCH','XCDH'],default='H')
    ap.add_argument('--prime',type=int,default=13)
    ap.add_argument('--output')
    ap.add_argument('--construct-only',action='store_true')
    ap.add_argument('--kernel-output')
    ap.add_argument('--minor-output')
    args=ap.parse_args()
    main(args.support,args.prime,args.output,args.construct_only,args.kernel_output,args.minor_output)
