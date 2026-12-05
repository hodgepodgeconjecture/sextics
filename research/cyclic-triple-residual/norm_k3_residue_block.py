"""Eighteen global L^14 numerators prescribing the new K3 residues.

The local residue block has rank 18 and is independent of the preceding
rank-36 block. The previously audited generic charts also pass for
these new forms; their remaining special endpoints are not resolved.
No global logarithmic-form theorem or target certificate is asserted.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import order, section_values

ROOT=Path(__file__).resolve().parent


def generic_audit(target_hash):
    t,s,r,v,E,G,K,H,Q,U,M,N,P,A,v0,v1,v2=sp.symbols(
        'epsilon s r v E G K H Q U M N P A v0 v1 v2')
    previous=json.loads((ROOT/'norm-boundary-residue-poles.json').read_text())
    remaining=json.loads((ROOT/'norm-remaining-cancellations.json').read_text())
    assert previous['protected_target_sha256']==remaining['protected_target_sha256']==target_hash
    canonical={item.get('branch',item.get('chart')):item['canonical_three_form_order']
               for item in previous['three_normalization_branches']+previous['earlier_generic_chart_audit']}
    canonical.update({item['family']:item['canonical_three_form_order'] for item in remaining['remaining_family_audits']})
    charts=[
        ('genus34',[(t**2*E,t**3*G),(t**5*P,r+t**6*Q),(s+t**11*H,t*K),(1,0),(0,1)],(v,t,t**2*N)),
        ('fermat_rank6',[(t**3*E,t**3*G),(t**9*P,r+t**12*Q),(s+t**3*H,t**3*K),(1,0),(0,1)],(t*A,t,t**4*N)),
        ('fermat_rank5a',[(t**2*E,t),(r+t**3*P,t**3*Q),(1,0),(t*H,s+t**3*K),(0,1)],(t*v0,t*v1,t*v2)),
        ('fermat_rank5b_small',[(t**3*E,t**6*G),(r+t**6*P,t**3*Q),(t**12*H,s+t**15*K),(1,0),(0,1)],(t**2*A,t**2,t**5*N)),
        ('fermat_rank5b_large',[(t**3*E,t**6*G),(r+t**6*P,t**3*Q),(t**6*H,s+t**6*K),(1,0),(0,1)],(t**2*v0,t**2*v1,t**2)),
        ('Y1,Y2',[(t**2*E,t),(s,t*K),(1,0),(t*H,r+t**2*Q),(0,1)],(v+t**6*U,t*M,t**2*N)),
        ('X1,Y1',[(t**6*G,t**3*E),(t**3*H,r+t**11*Q),(s,t**2),(0,1),(1,0)],(v+t**18*U,t**2*M,t**4*N)),
        ('X1,Y0',[(t*E,t**2*G),(t**5*H,r+t**6*Q),(0,1),(s,t),(1,0)],(v+t**6*U,t*M,t**2*N)),
    ]
    for name,weights in [('ordinary',(1,1,1,2,3,5,1,1)),
                         ('second_smooth',(2,2,1,4,6,10,1,2)),
                         ('cuspidal',(3,5,2,10,12,18,2,4))]:
        we,wg,wx,wh,wq,wu,wm,wn=weights
        line=[(t**we*(1 if name=='ordinary' else E),t**wg*G),
              (s,t**wx*(K if name=='ordinary' else 1)),
              (t**wh*H,r+t**wq*Q),(1,0),(0,1)]
        charts.append((name,line,(v+t**wu*U,t**wm*M,t**wn*N)))
    result=[]
    for name,line,uc in charts:
        pl=lambda i,j:sp.expand(line[i][0]*line[j][1]-line[i][1]*line[j][0])
        values={'a':order(pl(0,2),t),'e':order(pl(0,4),t),'b':order(pl(1,4),t),
                'U2':order(section_values(line,uc)['U2'],t),'p0':order(pl(2,4),t)}
        bounds=[values['a']+3*values['e']+i*values['b']+j*values['U2']
                +(10-i-2*j)*values['p0']+canonical[name] for i in range(6) for j in range(3)]
        assert min(bounds)>=0
        result.append({'chart':name,'canonical_order':canonical[name],
                       'section_orders':values,'new_18_minimum_order':min(bounds)})
    return {'charts':result,
            'smooth_rank7_family':'The previously verified smooth Y0,Y1 locus needs no pole correction.',
            'dependencies':{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                            for name in ('norm-boundary-residue-poles.json','norm-remaining-cancellations.json')},
            'scope':'Reuses the exact normalization and canonical orders of the cited checks, with freshly computed numerator orders. Their special-point exclusions still apply.'}


def main():
    X,x,w,y,a,b=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    l,t,d,e,H,Q,M,N,V,r,S,T=sp.symbols('l t d e H Q M N V r S T')
    k=sp.Rational(5,7)
    path=ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec=yaml.safe_load(path.read_text());F=sp.sympify(rec['F'])
    assert rec['q']==1 and sp.sympify(rec['A'])==X**3*y**3
    C=F.subs(w,0)
    line=[(l,l**2*d),(l**11*e*H,r+l**12*e*Q),(0,1),(l**5*e*t,l**6*e*d),(1,0)]
    uc=(V,l**7*M,l**8*N)
    lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence=sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6),S,T)
    initial=[sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/l**order).subs(l,0)
             for j,order in enumerate((7,8,9,10,11,12),1)]
    R=3*t**2+6*t+5
    sol={d:3*r*(t+3)/(3*t+2),e:-45*r*(t+3)**2/(k*(3*t+2)*R)}
    sol[M]=(6*sol[d]+k*sol[e]*t)/(3*V**2)
    sol[N]=(15*sol[d]**2+k*sol[e]*(sol[d]*(1+2*t)+r*t))/(3*V**2)
    sol[H]=-sol[d]**5/(r**5*sol[e])-k*sol[d]**3*(t+3)/(6*r**4)
    sol[Q]=-sol[d]**6/(6*r**5*sol[e])-k*sol[d]**4/(6*r**4)
    assert all(sp.cancel(value.subs(sol,simultaneous=True))==0 for value in initial)
    jac=sp.factor(sp.Matrix(initial).jacobian((e,d,H,Q,M,N)).det().subs(sol,simultaneous=True))
    ambient=[aa for j in (0,1,3) for aa in line[j]]+list(uc[1:])
    volume=sp.factor(sp.Matrix(ambient).jacobian((l,t,e,d,H,Q,M,N)).det())
    assert volume==d*e**3*l**51
    # Eliminate u0 with derivative 3V^2 and divide the six remaining
    # incidence equations. Relative weight-(1,2,2) blowup adds l^-2.
    norm_coefficient=sp.factor(volume/(3*V**2*l**57*jac))
    leading=sp.factor((norm_coefficient*l**6).subs(sol,simultaneous=True))
    scale=(3*t+2)*R/(t+3)
    # On Z^3-3V*C^2*Z+c=0, dC/F_Z=-(1/2)dx/y.
    Z,CC,c=sp.symbols('Z C c')
    xx=3*V*c/Z; yy=9*V**2*c*CC/Z
    assert sp.cancel(sp.diff(xx,Z)/yy+1/(3*V*CC*Z))==0
    density=sp.factor(leading*(-sol[d]**3)*(-sp.Rational(1,2))*scale)
    assert density==-49/(16200*V**6*r**10)

    def plucker(i,j):
        return sp.expand(line[i][0]*line[j][1]-line[i][1]*line[j][0])
    aa=plucker(0,2)  # p_(X0,Y0)
    ee=plucker(0,4)  # p_(X0,Y2)
    bb=plucker(1,4)  # p_(X1,Y2)
    p0=plucker(2,4)
    U2=section_values(line,uc)['U2']
    assert aa==l and ee==-l**2*d and U2==V and p0==-1
    eps,EE,GG,PP,QQ,BB,UU,MM,NN=sp.symbols('epsilon E0 G0 P0 Q0 B0 U0 M0 N0')
    old_line=[(eps**4*EE,eps**9*GG),(eps**25*PP,r+eps**30*QQ),
              (1,0),(eps**2,eps**7*BB),(0,1)]
    old_uc=(V+eps**24*UU,eps**14*MM,eps**10*NN)
    old_pl=lambda i,j:sp.expand(old_line[i][0]*old_line[j][1]-old_line[i][1]*old_line[j][0])
    old_orders=[order(old_pl(0,2),eps),order(old_pl(0,4),eps),order(old_pl(1,4),eps),
                order(section_values(old_line,old_uc)['U2'],eps),order(old_pl(2,4),eps)]
    assert old_orders==[9,4,25,10,0]
    numerators=[]
    for i in range(6):
        for j in range(3):
            padding=10-i-2*j
            assert padding>=0 and 1+3+i+2*j+padding==14
            numerator=sp.expand(aa*ee**3*bb**i*U2**j*p0**padding)
            initial_coefficient=sp.Poly(numerator,l).coeff_monomial(l**7)
            assert initial_coefficient==-d**3*r**i*V**j
            assert min(ex[0] for ex,co in sp.Poly(numerator,l).terms() if co)==7
            # On the previously constructed pg=2 surfaces, a,e,b,U2
            # have orders 9,4,25,10, respectively; p0 is a unit.
            old_order=old_orders[0]+3*old_orders[1]+i*old_orders[2]+j*old_orders[3]+padding*old_orders[4]-17
            assert old_order>=4
            numerators.append({'i':i,'j':j,'p0_padding':padding,
                               'old_pg2_remaining_order':old_order})
    # The OLD 36 forms have no residue on these K3 surfaces.
    values=section_values(line,uc)
    old_bounds=[]
    for family in (0,1):
        found=[]
        for i in range(6):
            for j in range(3):
                ip=6 if (i,j)==(0,0) else i
                f=values['Hay' if family==0 else 'HXy']*values['c0']**(2 if family==0 else 1)
                f*=values['d']**ip*values['U0']**j*values['p0']**((10 if family==0 else 11)-ip-2*j)
                valuation=min(ex[0] for ex,co in sp.Poly(f,l).terms() if co)
                found.append(valuation-6-2)
        old_bounds.append(min(found))
    assert old_bounds==[18,8]

    prime=13
    rs=[rr for rr in range(prime) if pow(rr,6,prime)==prime-1]
    vs=[vv for vv in range(prime) if pow(vv,3,prime)==1]
    assert len(rs)==6 and len(vs)==3
    matrix=sp.Matrix([[pow(rr,i,prime)*pow(vv,j,prime)%prime for i in range(6) for j in range(3)]
                      for rr in rs for vv in vs])
    determinant=int(matrix.det())%prime
    assert determinant!=0
    target_hash=hashlib.sha256(path.read_bytes()).hexdigest()
    return {'protected_target_sha256':target_hash,
            'global_sections':'a=p_(X0,Y0), e=p_(X0,Y2), b=p_(X1,Y2), p0=p_(Y0,Y2), U2 is the earlier quadratic contraction',
            'new_numerators':'a*e^3*b^i*U2^j*p0^(10-i-2j), 0<=i<=5,0<=j<=2',
            'degree':14,'count':18,'normal_jacobian':str(jac),'norm_volume':str(volume),
            'K3_residue_common_factor_up_to_orientation':str(density),
            'residue_basis':'common_factor*r^i*V^j*dt wedge dx_min/y_min',
            'old_36_orders_on_K3_after_resolution':old_bounds,
            'new_18_orders_on_old_pg2_surfaces':numerators,
            'finite_field_replay':{'prime':prime,'sixth_roots_minus_one':rs,'cube_roots_one':vs,'bare_evaluation_determinant':determinant},
            'characteristic_zero_rank_reason':'Two separable root sets give the tensor product of 6x6 and 3x3 Vandermonde matrices. The row factors are units.',
            'new_local_rank':18,'combined_local_rank':54,
            'generic_boundary_audit':generic_audit(target_hash),
            'checks':'PASS: original-polynomial normal residue, canonical Jacobian, elliptic differential conversion, 18 actual global L14 sections, both off-diagonal residue blocks zero, characteristic-zero rank, mod13 replay, and eleven prior generic charts',
            'scope':'A local residue block with a generic-boundary audit, not a global logarithmic-form theorem. The remaining special endpoints and possible other norm loci are not resolved for the NEW 18 forms. No nonextension, global H20, target Gysin, or Lean certificate conclusion.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args()
    encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(encoded)
    print(encoded,end='')
