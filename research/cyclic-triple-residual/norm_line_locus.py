"""Find and verify a norm-line surface and its elliptic exchange curves.

The seed is exact modulo 11, with etale incidence and immersion minors.
It supplies a new candidate divisor, not a computation of its Gysin image.
"""
import json
from pathlib import Path
import numpy as np
import sympy as s
import yaml
from flint import nmod_poly, nmod_mat

ROOT=Path(__file__).resolve().parent
P=11

def compile_poly(expr, variables):
    return [(int(s.numer(c))*pow(int(s.denom(c)),-1,P)%P,ex)
            for ex,c in s.Poly(expr,*variables).terms() if c]

def evaluate(compiled, point):
    total=0
    for value,ex in compiled:
        for x,n in zip(point,ex):value=value*pow(int(x),n,P)%P
        total+=value
    return total%P

def row_reduce(matrix):
    out=[list(map(int,row)) for row in matrix];piv=[];r=0
    for j in range(len(out[0])):
        i=next((i for i in range(r,len(out)) if out[i][j]%P),None)
        if i is None:continue
        out[r],out[i]=out[i],out[r];inv=pow(out[r][j]%P,-1,P)
        out[r]=[v*inv%P for v in out[r]]
        for i in range(len(out)):
            if i!=r:
                v=out[i][j];out[i]=[(a-v*b)%P for a,b in zip(out[i],out[r])]
        piv.append(j);r+=1
        if r==len(out):break
    return out,piv

def main():
    S,T=s.symbols('S T')
    p=s.symbols('p0:6');uvars=s.symbols('u0:3');variables=p+uvars
    x0,x1,w,y0,y1,y2=s.symbols('X0 X1 X2 Y0 Y1 Y2')
    record=yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    F=s.sympify(record['F']);assert record['q']==1 and s.sympify(record['A'])==x0**3*y0**3
    all_variables=(x0,x1,w,y0,y1,y2)
    target_exponent=(3,0,0,3,0,0)
    assert all(s.Poly(t*s.diff(F,v),*all_variables).coeff_monomial(target_exponent)==0
               for t in all_variables for v in all_variables)
    C=F.subs(w,0);B=x0**3+x0*y1*y2+x1*y0*y1;k=s.Rational(5,7)
    assert s.expand(F-w**6-k*B*w**3-C)==0
    line={x0:S,x1:p[0]*S+p[1]*T,y0:p[2]*S+p[3]*T,
          y1:p[4]*S+p[5]*T,y2:T}
    Cline=s.Poly(s.expand(C.subs(line)),S,T)
    Bline=s.Poly(s.expand(k*B.subs(line)),S,T)
    Ccoeff=[Cline.coeff_monomial(S**(6-i)*T**i) for i in range(7)]
    Bcoeff=[Bline.coeff_monomial(S**(3-i)*T**i) for i in range(4)]
    u=uvars[0]*S*S+uvars[1]*S*T+uvars[2]*T*T
    Q=s.Poly(s.expand(u**3-Cline.as_expr()),S,T)
    equations=[Q.coeff_monomial(S**(6-i)*T**i) for i in range(7)]
    compiled=[compile_poly(q,variables) for q in equations]
    derivatives=[[compile_poly(s.diff(q,t),variables) for t in variables] for q in equations]
    cc=[compile_poly(q,p) for q in Ccoeff];bc=[compile_poly(q,p) for q in Bcoeff]
    H=s.diff(B,x1)*s.diff(7*C,y0)-s.diff(B,y0)*s.diff(7*C,x1)
    Hpoly=compile_poly(H,(x0,x1,y0,y1,y2))
    rng=np.random.default_rng(20261130)
    trials=0;candidate_count=0
    for batch in range(10):
        points=rng.integers(0,P,size=(20000,6),dtype=np.int64)
        powers=[[np.ones(len(points),dtype=np.int64)] for _ in range(6)]
        for j in range(6):
            for e in range(1,7):powers[j].append(powers[j][-1]*points[:,j]%P)
        coeffs=[]
        for poly in cc:
            values=np.zeros(len(points),dtype=np.int64)
            for coefficient,ex in poly:
                term=np.full(len(points),coefficient,dtype=np.int64)
                for j,e in enumerate(ex):
                    if e:term=term*powers[j][e]%P
                values=(values+term)%P
            coeffs.append(values)
        g=np.array([pow(int(c),7,P) for c in coeffs[0]],dtype=np.int64)
        inverse=np.array([pow(int(3*c*c)%P,-1,P) if c else 0 for c in g],dtype=np.int64)
        h=coeffs[1]*inverse%P
        i=(coeffs[2]-3*g*h*h)*inverse%P
        mask=(g!=0)&((h**3+6*g*h*i-coeffs[3])%P==0)
        mask &= ((3*g*i*i+3*h*h*i-coeffs[4])%P==0)
        mask &= ((3*h*i*i-coeffs[5])%P==0)&((i**3-coeffs[6])%P==0)
        for index in np.flatnonzero(mask):
            candidate_count+=1;point=list(map(int,points[index]))+[int(g[index]),int(h[index]),int(i[index])]
            assert all(evaluate(q,point)==0 for q in compiled)
            J=[[evaluate(d,point) for d in row] for row in derivatives]
            rr,piv=row_reduce(J)
            if len(piv)!=7:continue
            free=sorted(set(range(9))-set(piv));kernel=[]
            for j in free:
                v=[0]*9;v[j]=1
                for r,col in enumerate(piv):v[col]=-rr[r][j]%P
                assert all(sum(x*y for x,y in zip(row,v))%P==0 for row in J)
                kernel.append(v)
            Up=nmod_poly(point[6:],P)
            Bp=nmod_poly([evaluate(poly,point[:6]) for poly in bc],P)
            Delta=Bp*Bp-4*Up**3
            if Delta.degree()!=6 or Delta.gcd(Delta.derivative()).degree()!=0:continue
            for t in range(P):
                base=[1,(point[0]+point[1]*t)%P,(point[2]+point[3]*t)%P,
                      (point[4]+point[5]*t)%P,t]
                Hv=evaluate(Hpoly,base);Uv=int(Up(t));Bv=int(Bp(t));Dv=int(Delta(t))
                if not (Hv and Uv and Dv and base[2]):continue
                roots=[r for r in range(1,P) if (r**6+Bv*r**3+Uv**3)%P==0]
                if not roots:continue
                eval2=[[int(v[2*j]+t*v[2*j+1])%P for v in kernel] for j in range(3)]
                _,epiv=row_reduce(eval2)
                if len(epiv)!=2:continue
                minors=[(j,l,int(nmod_mat([eval2[j],eval2[l]],P).det()))
                        for j in range(3) for l in range(j+1,3)]
                j,l,minor=next(item for item in minors if item[2])
                jac_minor=int(nmod_mat([[row[j] for j in piv] for row in J],P).det())
                assert jac_minor
                # Independent evaluations of the original degree-six polynomial.
                for tt in range(7):
                    original={x0:1,x1:point[0]+point[1]*tt,y0:point[2]+point[3]*tt,
                              y1:point[4]+point[5]*tt,y2:tt}
                    value=s.cancel(C.subs(original))
                    residue=int(s.numer(value))*pow(int(s.denom(value)),-1,P)%P
                    assert residue==int(Up(tt))**3%P
                # Finite differences modulo 11^2 check all 63 derivatives.
                modulus=P*P
                def value121(expression,values):
                    result=s.cancel(expression.subs(dict(zip(variables,values))))
                    return int(s.numer(result))*pow(int(s.denom(result)),-1,modulus)%modulus
                initial=[value121(eq,point) for eq in equations]
                for jj in range(9):
                    changed=list(point);changed[jj]+=P
                    for ii,eq in enumerate(equations):
                        difference=(value121(eq,changed)-initial[ii])%modulus
                        assert difference%P==0 and difference//P==J[ii][jj]
                ww=roots[0];vv=Uv*pow(ww,-1,P)%P
                assert (ww**3+vv**3+Bv)%P==0 and (ww*vv)%P==Uv
                assert (6*ww**5+3*Bv*ww**2)%P!=0
                source_poly=s.Poly(s.expand(S**3*(p[2]*S+p[3]*T)**3),S,T)
                source=[evaluate(compile_poly(source_poly.coeff_monomial(S**(6-ii)*T**ii),p),point[:6])
                        for ii in range(7)]
                source_lift=nmod_mat([[row[jj] for jj in piv] for row in J],P).solve(
                    nmod_mat([[-value%P] for value in source],P))
                motion=[0]*9
                for ii,jj in enumerate(piv):motion[jj]=int(source_lift[ii,0])
                assert all((sum(x*y for x,y in zip(row,motion))+value)%P==0
                           for row,value in zip(J,source))
                velocity=[(motion[2*jj]+t*motion[2*jj+1])%P for jj in range(3)]+[0]
                k1=[row[0] for row in eval2];k2=[row[1] for row in eval2]
                normal=[(k1[1]*k2[2]-k1[2]*k2[1])%P,
                        (k1[2]*k2[0]-k1[0]*k2[2])%P,
                        (k1[0]*k2[1]-k1[1]*k2[0])%P]
                inv=pow(next(x for x in reversed(normal) if x),-1,P)
                normal=[x*inv%P for x in normal]
                normal.append(-sum(normal[jj]*point[2*jj+1] for jj in range(3))%P)
                point_count=sum((zz**3-3*int(Up(tt))*zz+int(Bp(tt)))%P==0
                                for tt in range(P) for zz in range(P))
                point_count+=sum((zz**3-3*point[8]*zz+int(Bp[3]))%P==0 for zz in range(P))
                solution={'prime':P,'seed':point,'variables':[str(v) for v in variables],
                          'incidence_rank':7,'incidence_minor_columns':piv,'incidence_minor':jac_minor,
                          'free_columns':free,'tangent_kernel':kernel,
                          'point_parameter':t,'base_point':base,'point_w':roots[0],'point_v':vv,
                          'norm_u_at_point':Uv,'beta_at_point':Bv,'C_at_point':pow(Uv,3,P),
                          'Delta_at_point':Dv,'H7_at_point':Hv,
                          'pointed_evaluation_parameter_matrix':eval2,
                          'evaluation_minor_rows':[j,l],'evaluation_minor':minor,
                          'pointed_evaluation_rank':3,
                          'u2':[int(Up[d]) for d in range(3)],
                          'beta3':[int(Bp[d]) for d in range(4)],
                          'branch_sextic':[int(Delta[d]) for d in range(7)],
                          'branch_discriminant_resultant':int(Delta.resultant(Delta.derivative())),
                          'curve_genera':{'splitting':4,'exchange':1,'double_discriminant':2},
                          'exchange_elliptic_point_count':point_count,'exchange_elliptic_frobenius_trace':P+1-point_count,
                          'source_coefficients':source,'source_deformation_lift':motion,
                          'source_base_velocity':velocity,'image_normal_covector':normal,
                          'source_normal_velocity':sum(x*y for x,y in zip(normal,velocity))%P,
                          'source_incidence_obstruction':'zero: J*motion+source=0',
                          'primitive_cylinder_gate':'fails: the complete lifted curve cycle is a plane section of X',
                          'random_seed':20261130,'candidate_ordinal':candidate_count,
                          'candidate_sample_index':trials+int(index),
                          'checks':{'protected_target_binding':'PASS','seven_incidence_equations':'PASS',
                                    'direct_original_polynomial_evaluations':'PASS','all_derivatives_mod_121':'PASS',
                                    'etale_incidence_minor':'PASS','evaluation_rank_three':'PASS',
                                    'six_simple_branch_points':'PASS','point_outside_C_Delta_H':'PASS'},
                          'scope':'An actual new divisor locus, but its ordinary base-surface cylinder annihilates primitive H4. The full H2 of its resolved total space is not computed.'}
                ROOT.joinpath('norm-line-locus.json').write_text(json.dumps(solution,indent=2)+'\n')
                print(json.dumps(solution,indent=2));return
        trials+=len(points)
    raise RuntimeError('No suitable seed in the stated finite search')

if __name__=='__main__':main()
