"""Symmetry-filtered nonlinear polynomial current search for the fixed source.

Tests Pi*l with all degree-one and degree-four monomials allowed by the
full diagonal symmetry character. Does not exhaust rational currents.
"""
import argparse,hashlib,itertools,json,time
from pathlib import Path
import numpy as np
import sympy as s
import yaml
from flint import nmod_mat
from frame_current_jets import current_jets,Jet

ROOT=Path(__file__).resolve().parent

def diagonal_characters(M):
    target=yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    vs=s.symbols('X0 X1 X2 Y0 Y1 Y2')
    F=s.Poly(s.sympify(target['F'],locals={str(v):v for v in vs}),*vs)
    G=[]
    for v in itertools.product(range(6),repeat=5):
        w=(v[0],0,*v[1:])
        if all(sum(a*b for a,b in zip(w,e))%6==0 for e in F.monoms()):G.append(w)
    assert len(G)==18
    rowidx=[1,4,0,3,5]
    weights=[[(g[i]-g[2])%6 for i in rowidx] for g in G]
    characters=[(3*g[0]+3*g[3])%6 for g in G]
    xs=M['xs'];sigma=M['sigma']
    def check(expr,w,c):
        return all(sum(e[i]*w[i//2] for i in range(10))%6==c%6
                   for e,co in s.Poly(expr,*xs).terms() if co!=0)
    for w,c in zip(weights,characters):
        assert all(check(q.subs(sigma,0),w,0) for q in M['Q'])
        assert all(check(q,w,c) for q in M['source'])
        for i,row in enumerate(M['row_indices']):
            assert all(check(M['K'][j,i].subs(sigma,0),w,-w[row]) for j in range(6))
        assert all(check(M['K'][j,5].subs(sigma,0),w,0) for j in range(6))
    names=[];counts={}
    for degree in [1,4]:
        before=len(names)
        for j in range(10):
            for monomial in itertools.combinations_with_replacement(range(10),degree):
                if all((sum(w[i//2] for i in monomial)-w[j//2]-c)%6==0 for w,c in zip(weights,characters)):
                    names.append((j,monomial))
        counts[str(degree)]=len(names)-before
    assert counts=={'1':16,'4':1260}
    return G,weights,characters,names,counts

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=18)
    ap.add_argument('--output',type=Path,default=ROOT/'frame-diagonal-quartic.json')
    ap.add_argument('--matrix-output',type=Path);args=ap.parse_args()
    start=time.monotonic();data=current_jets(args.degree)
    G,weights,characters,names,counts=diagonal_characters(data['model'])
    print('Filtered coefficients:',counts,flush=True)
    point=data['point'];Pi=data['Pi'];divPi=data['divPi'];residual=data['residual']
    # Bind the interface to the earlier independent finite matrix.
    old=json.loads((ROOT/'frame-projected-current-degree7.json').read_text())['linear_system']
    n=min(len(old['monomials']),len(Jet.exps));assert residual.a[:n].tolist()==old['source'][:n]
    for k,(j,m) in enumerate(old['columns']):
        col=divPi[j] if m is None else point[m]*divPi[j]+Pi[m][j]
        assert col.a[:n].tolist()==[row[k] for row in old['matrix'][:n]]
    cache={():Jet(1)}
    def mono(t):
        if t not in cache:cache[t]=mono(t[:-1])*point[t[-1]]
        return cache[t]
    columns=[]
    for k,(j,m) in enumerate(names):
        col=mono(m)*divPi[j]
        for i in set(m):
            mm=list(m);mm.remove(i)
            col=col+m.count(i)*mono(tuple(mm))*Pi[i][j]
        columns.append(col.a)
        if (k+1)%300==0:print('Built columns',k+1,'/',len(names),flush=True)
    matrix=np.stack(columns,axis=1).astype(np.uint8);source=residual.a.astype(np.uint8)
    digest=hashlib.sha256(matrix.tobytes()+source.tobytes()).hexdigest()
    if args.matrix_output:np.savez_compressed(args.matrix_output,matrix=matrix,source=source)
    print('Ranking',matrix.shape,'over F13',flush=True)
    A=nmod_mat(matrix.tolist(),13);aug=nmod_mat(np.column_stack((matrix,source)).tolist(),13)
    rank=A.rank();aug_rank=aug.rank();certificate={}
    if aug_rank==len(names)+1:
        rr,rrank=aug.transpose().rref();assert rrank==aug_rank
        rows=[]
        for i in range(rrank):rows.append(next(j for j in range(matrix.shape[0]) if rr[i,j]))
        square=nmod_mat([matrix[i].tolist()+[int(source[i])] for i in rows],13)
        determinant=int(square.det());assert determinant!=0
        certificate={'augmented_minor_rows':rows,'augmented_minor_determinant_mod13':determinant,
            'interpretation':'Nonzero augmented minor of size number_of_unknowns+1 excludes characteristic-zero coefficients in the filtered family.'}
    elif rank==aug_rank:
        rr,rrank=aug.rref();solution=[0]*len(names)
        for i in range(rrank):
            j=next(j for j in range(len(names)) if rr[i,j]);solution[j]=int(rr[i,len(names)])
        assert A*nmod_mat([[v] for v in solution],13)==nmod_mat([[int(v)] for v in source],13)
        certificate={'modular_solution_free_coefficients_zero':solution,'warning':'Finite-jet modular fit only; not a rational identity.'}
    report={'prime':13,'jet_total_degree':args.degree,'jet_coefficients':len(Jet.exps),
        'ambient_diagonal_group_exponents_mod6':G,'frame_row_weights':weights,'source_character_exponents':characters,
        'candidate':'U=Pi*l; coefficient monomials of degrees one and four in the required diagonal character',
        'coefficient_counts':counts,'total_unknowns':len(names),'coefficient_rank':rank,'augmented_rank':aug_rank,
        'matrix_and_source_uint8_sha256':digest,'rank_certificate':certificate,
        'checks':data['checks']|{'diagonal_symmetry_and_source_characters':'PASS','earlier_affine_matrix_prefix':'PASS'},
        'seconds':round(time.monotonic()-start,3),
        'scope':'Polynomial projected currents only, not all rational currents. Character projection on the selected component requires the component-stability argument in the accompanying note.'}
    if aug_rank==len(names)+1:
        report['conclusion']='The complete filtered degree-one/four family is inconsistent in characteristic zero. With component stability and the character decomposition, this excludes Pi*l for polynomial l of total degree at most six.'
    elif rank<aug_rank:report['conclusion']='Modular inconsistency with rank deficiency; no characteristic-zero exclusion asserted without an upper-rank or denominator argument.'
    else:report['conclusion']='Finite-jet candidate found; exact reconstruction and verification remain necessary.'
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ['rank_certificate','ambient_diagonal_group_exponents_mod6','frame_row_weights','source_character_exponents']},indent=2))

if __name__=='__main__':main()
