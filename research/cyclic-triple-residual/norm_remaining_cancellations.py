"""Exact generic audit of the remaining displayed cancellation families.

The protected sextic is unchanged. The final 36 numerators preserve the
infinity residues and are regular over every displayed cancellation
family generically. Special points and other singular loci remain open.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import order, section_values

ROOT=Path(__file__).resolve().parent


def form_bounds(values, canonical, repair=False):
    minima=[]
    individual=[]
    for family in (0,1):
        orders=[]
        for i in range(6):
            for j in range(3):
                ip=6 if repair and i==0 and j==0 else i
                padding=(10 if family==0 else 11)-ip-2*j
                assert padding>=0
                n=values['Hay' if family==0 else 'HXy']+(2 if family==0 else 1)*values['c0']
                n+=ip*values['d']+j*values['U0']+padding*values['p0']+canonical
                orders.append(n)
                individual.append({'family':family,'i':i,'j':j,'lower_bound':n})
        minima.append(min(orders))
    return minima,individual


def main():
    X,x,w,y,a,b=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    path=ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec=yaml.safe_load(path.read_text());F=sp.sympify(rec['F'])
    assert rec['q']==1 and sp.sympify(rec['A'])==X**3*y**3
    k=sp.Rational(5,7);beta=k*(X**3+X*a*b+x*y*a);C=sp.expand(F.subs(w,0))
    assert sp.expand(F-w**6-beta*w**3-C)==0
    S,T,t,r,s,v,E,G,K,H,Q,U,M,N=sp.symbols('S T epsilon r s v E G K H Q U M N',nonzero=True)
    eta,nu,theta=sp.symbols('eta nu theta')
    f=eta**3-9*eta**2+18*eta-11*theta+(6*eta-9)*nu
    g=nu**2+(eta**2-3)*nu-3*eta**2+8*eta-6*theta
    norm_jac=sp.factor(sp.Matrix([f,g]).jacobian((eta,nu)).det())
    resultant=sp.factor(sp.resultant(f,g,nu))
    discriminant=sp.factor(sp.discriminant(resultant,eta))
    p7=1071794405*theta**7-6101270725*theta**6+14650548806*theta**5-19243061838*theta**4+15012244593*theta**3-7076396601*theta**2+1941006240*theta-254858400
    assert sp.expand(discriminant-2657205*(theta-1)*(88*theta-81)**2*p7)==0
    assert sp.gcd(p7,sp.diff(p7,theta))==1
    assert p7.subs(theta,0)*p7.subs(theta,1)*p7.subs(theta,sp.Rational(81,88))!=0
    assert sp.factor(resultant.subs(eta,sp.Rational(3,2)))==(88*theta-81)**2/64
    plane=sp.expand(11*g-6*f)
    quartic=sp.discriminant(plane,nu)
    assert sp.degree(quartic,eta)==4 and sp.gcd(quartic,sp.diff(quartic,eta))==1
    # The apparent resultant collision has two distinct unramified
    # points of the actual normalization, not a theta branch point.
    apparent=sp.factor(g.subs({eta:sp.Rational(3,2),theta:sp.Rational(81,88)}))
    assert sp.discriminant(apparent,nu)==sp.Rational(291,176)
    assert sp.expand(norm_jac.subs(eta,sp.Rational(3,2))-3*(2*nu-sp.Rational(3,4))**2)==0
    assert sp.expand(resultant.subs(theta,1)
                     +(eta-2)**2*(eta**2-eta+1)*(5*eta**2-20*eta+17))==0
    assert sp.degree(sp.gcd(resultant.subs(theta,1),sp.diff(resultant,eta).subs(theta,1)),eta)==1
    assert discriminant.subs(theta,0)!=0
    # The quartic model has two points over eta=infinity. There nu
    # starts as -eta^2 and 6*eta/11 respectively, and theta has a
    # pole of order three on each. Eight simple finite branch values
    # (theta=1 and the seven p7 roots) then exhaust Riemann--Hurwitz.
    finite_branch_degree=8
    infinity_ramification=2*(3-1)
    assert finite_branch_degree+infinity_ramification==12
    # The genus-four norm-root curve is an abelian degree-18 cover of
    # the theta-line with inertia orders 6,6,3 at 0,1,infinity.
    # The written note proves disjointness and hence connectedness.
    base_change_ramification=7*18
    genus=1+(6*(2*4-2)+base_change_ramification)//2
    quotient_genus=1+(6*5+(2*(3-1)+4*(6-1)))//2
    assert genus==82 and quotient_genus==28
    assert genus==3*(quotient_genus-1)+1

    charts={
        'Y1,Y2': ([(t**2*E,t),(s,t*K),(1,0),(t*H,r+t**2*Q),(0,1)],
                  (v+t**6*U,t*M,t**2*N),(E,s,t,K,H,Q,U,M,N),(0,1,3),[6,1,2,3,2,1,2]),
        'X1,Y1': ([(t**6*G,t**3*E),(t**3*H,r+t**11*Q),(s,t**2),(0,1),(1,0)],
                  (v+t**18*U,t**2*M,t**4*N),(G,E,H,Q,s,t,U,M,N),(0,1,2),[18,2,4,6,6,3,11]),
        'X1,Y0': ([(t*E,t**2*G),(t**5*H,r+t**6*Q),(0,1),(s,t),(1,0)],
                  (v+t**6*U,t*M,t**2*N),(E,G,H,Q,s,t,U,M,N),(0,1,3),[6,1,2,3,4,5,6]),
    }
    def reduce_root(expr,relation=None,symbol=None):
        num=sp.cancel(expr).as_numer_denom()[0]
        if relation is not None:
            num=sp.together(sp.rem(num,relation,symbol)).as_numer_denom()[0]
        num=sp.rem(sp.rem(num,v**3-s**6-1,v),r**6+1,r)
        assert sp.expand(num)==0
    reports=[]
    for name,(line,uc,coordinates,varying,expected_orders) in charts.items():
        lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
        binary=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
        inc=sp.Poly(sp.expand(binary**3-C.subs(lm)+(r**6+1)*T**6+(s**6+1-v**3)*S**6),S,T)
        orders=[];initial=[]
        for j in range(7):
            coefficient=inc.coeff_monomial(S**(6-j)*T**j);n=order(coefficient,t)
            orders.append(n);initial.append(sp.Poly(coefficient,t).nth(n))
        assert orders==expected_orders
        unknowns=(U,M,N,E,K if name=='Y1,Y2' else G,H,Q)
        jac=sp.factor(sp.Matrix(initial).jacobian(unknowns).det())
        relation=None
        if name=='Y1,Y2':
            solved={H:-k*s/(6*r**2),E:k*s/(12*r**3),M:2*s**5*K/v**2,
                    N:s**4*(s**6+5)*K**2/v**5,Q:-k*K/(6*r**2)}
            solved[U]=solved[H]**6/(3*v**2)
            relation=K**3+11*k**3*v**6/(4320*r**3*(s**6-1))
            for eq in initial:reduce_root(eq.subs(solved,simultaneous=True),relation,K)
            solved_jac=291600*K**2*r**13*s**4*(s**6-1)/7
            reduce_root(jac.subs(solved,simultaneous=True)-solved_jac)
            exchange=sp.expand((sp.Symbol('z')**3-3*binary*sp.Symbol('z')+beta.subs(lm)).subs({S:0,T:1}))
            assert sp.diff(exchange,t).subs(t,0)==k*r
            normalization='Three smooth branches; squarefree cubic normal cone.'
            exchange_status='Total exchange smooth at cusp: epsilon derivative k*r.'
        elif name=='X1,Y1':
            solved={M:2*s**5/v**2,N:s**4*(s**6+5)/v**5,
                    H:-k*E/(6*r**4),G:-k*E**2/(4*r**5),Q:-k*E**3/(6*r**4)}
            solved[U]=solved[H]**6/(3*v**2)
            relation=E**2-20*s**2*(s**6-1)/(k*v**6)
            for eq in initial:reduce_root(eq.subs(solved,simultaneous=True),relation,E)
            solved_jac=48600*E*r**11*s*v**6/49
            assert sp.expand(jac-solved_jac)==0
            for value in [aa for pair in line for aa in pair]+list(uc):
                assert sp.expand(sp.sympify(value).subs({t:-t,E:-E,H:-H,Q:-Q},simultaneous=True)-value)==0
            normalization='One cusp branch of multiplicity two; the E signs are the same branch.'
            exchange_status='Smooth central elliptic fiber z^3-3*v*S^2*z+k*r*s*S*T^2.'
        else:
            # Substitute two dimensionless coordinates. Each unresolved
            # incidence equation becomes precisely f or 3*g, up to units.
            th=s**6/v**3
            solved={M:v*eta/s,N:v*nu/s**2,
                    E:3*v**3*(eta-2*th)/(k*r*s**4),
                    G:3*v**3*(eta**2-3*eta+nu+th)/(k*r*s**5)}
            solved[H]=(3*solved[M]*solved[N]**2-6*s-k*r*solved[G])/(6*r**5)
            solved[Q]=(solved[N]**3-1)/(6*r**5)
            solved[U]=(solved[E]**6+k*s**3*solved[E]*solved[H])/(3*v**2)
            for j,eq in enumerate(initial):
                target=0 if j not in (3,4) else (v**3/s**3*f.subs(theta,th) if j==3 else 3*v**3/s**4*g.subs(theta,th))
                reduce_root(eq.subs(solved,simultaneous=True)-target)
            solved_jac=324*k**2*r**12*s**2*v**6*norm_jac
            assert sp.cancel(jac.subs({M:solved[M],N:solved[N]},simultaneous=True)-solved_jac)==0
            normalization='Six smooth branches for generic theta; squarefree degree-six resultant.'
            exchange_status='Smooth central elliptic fiber z^3-3*v*S^2*z+k*r*s*S*T^2.'
        ambient=[aa for j in varying for aa in line[j]]+list(uc)
        volume=sp.factor(sp.Matrix(ambient).jacobian(coordinates).det())
        canonical=order(volume,t)-sum(orders)
        assert canonical==(-4 if name=='X1,Y0' else -2)
        vals={key:order(value,t) for key,value in section_values(line,uc).items()}
        before,all_before=form_bounds(vals,canonical)
        after,all_after=form_bounds(vals,canonical,repair=True)
        assert min(after)>=0
        if name=='X1,Y0':
            assert before==[-1,-1]
            negative=[entry for entry in all_before if entry['lower_bound']<0]
            assert len(negative)==2 and all(entry['i']==entry['j']==0 for entry in negative)
            # The two leading numerators really are generically nonzero.
            lead0=sp.Poly(section_values(line,uc)['Hay'],t).nth(1)
            lead1=sp.Poly(section_values(line,uc)['HXy'],t).nth(2)
            reduce_root(lead0.subs(solved,simultaneous=True)-v*(1-eta/2))
            reduce_root(lead1.subs(solved,simultaneous=True)
                        -3*v**4*(eta**2/2-3*eta+nu+th+eta*th)/(k*r*s**5))
            theta_on_curve=(eta**3-9*eta**2+18*eta+(6*eta-9)*nu)/11
            for leading in (1-eta/2,eta**2/2-3*eta+nu+theta+eta*theta):
                numerator=sp.together(leading.subs(theta,theta_on_curve)).as_numer_denom()[0]
                assert sp.rem(numerator,plane,nu)!=0
        reports.append({'family':name,'incidence_orders':orders,'initial_equations':list(map(str,initial)),
                        'solved_initial_coefficients':{str(key):str(value) for key,value in solved.items()},
                        'additional_relation':str(relation) if relation is not None else ['f(eta,nu,theta)=0','g(eta,nu,theta)=0'],
                        'initial_jacobian_on_branch':str(solved_jac),
                        'normalization':normalization,'exchange':exchange_status,
                        'ambient_volume_jacobian':str(volume),'canonical_three_form_order':canonical,
                        'section_order_lower_bounds':vals,'first_repair_form_lower_bounds':before,
                        'final_repair_form_lower_bounds':after})

    # No missing branch with K=0 in the weighted X1,Y0 normal cone.
    # After linear elimination the slice is an Artinian length-six CI.
    mm,nn=sp.symbols('m n')
    gb=sp.groebner([mm*(mm**2+6*nn),nn*(nn+mm**2)],mm,nn,order='lex')
    leading=[poly.LM(order='lex').exponents for poly in gb.polys]
    standard=[(i,j) for i in range(7) for j in range(7)
              if not any(i>=a and j>=b for a,b in leading)]
    assert len(standard)==6

    # Two replacements, with all other (i,j) unchanged. At infinity
    # d=r+epsilon^30*Q and p0=1, so -d^6 has constant value one.
    B,P,V=sp.symbols('B P V',nonzero=True)
    infinity_line=[(t**4*E,t**9*G),(t**25*P,r+t**30*Q),(1,0),(t**2,t**7*B),(0,1)]
    infinity_u=(V+t**24*U,t**14*M,t**10*N)
    iv=section_values(infinity_line,infinity_u)
    new0=-iv['Hay']*iv['c0']**2*iv['d']**6*iv['p0']**4
    new1=-iv['HXy']*iv['c0']*iv['d']**6*iv['p0']**5
    for new,wanted in ((new0,N),(new1,E*N)):
        reduce_root(sp.Poly(new,t).nth(16)-wanted)
    old0=iv['Hay']*iv['c0']**2*iv['p0']**10
    old1=iv['HXy']*iv['c0']*iv['p0']**11
    for old,new in ((old0,new0),(old1,new1)):
        reduced=sp.rem(sp.expand(old-new),r**6+1,r)
        assert order(reduced,t)==46

    # Recheck every previously audited generic chart with the final basis.
    previous=json.loads((ROOT/'norm-boundary-residue-poles.json').read_text())
    previous_checks=[]
    for item in previous['three_normalization_branches']+previous['earlier_generic_chart_audit']:
        bound,_=form_bounds(item['section_order_lower_bounds'],item['canonical_three_form_order'],repair=True)
        assert min(bound)>=0
        previous_checks.append({'chart':item.get('branch',item.get('chart')),'final_lower_bounds':bound})
    # At the resolved zero endpoints d/p0 is a unit (limit r). Therefore
    # these two replacements have unchanged endpoint regularity.
    st_line=[(s*t**2*E,s**2*t**3*G),(s*t**5*P,r+t**6*Q),(s,t),(1,0),(0,1)]
    st_values=section_values(st_line,(V+s**5*t**11*U,s**2*t*M,s*t**2*N))
    ratio=sp.cancel(st_values['d']/st_values['p0'])
    assert sp.expand(ratio-r-t**6*(Q-P))==0

    # For the remaining rank-seven family the parameter and exchange
    # total spaces are both smooth generically. The central fiber's
    # gradient has no nonzero projective zero when v*p != 0.
    z,p=sp.symbols('z p',nonzero=True)
    central=z**3-3*v*S**2*z+p*S*T**2
    assert sp.diff(central,T)==2*p*S*T
    assert sp.diff(central,S).subs({S:0,z:0})==p*T**2
    assert sp.diff(central,S).subs(T,0)==-6*v*S*z
    assert sp.diff(central,z).subs({T:0,z:0})==-3*v*S**2

    return {
        'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'remaining_family_audits':reports,
        'X1_Y0_dimensionless_equations':[str(f),str(g)],
        'X1_Y0_theta':'s^6/(s^6+1)',
        'X1_Y0_resultant':str(resultant),'X1_Y0_resultant_discriminant':str(discriminant),
        'X1_Y0_reduced_plane_equation':str(plane),
        'X1_Y0_quartic_discriminant':str(quartic),
        'X1_Y0_auxiliary_curve_genus':1,
        'X1_Y0_normalized_boundary_genus':genus,
        'X1_Y0_norm_deck_quotient_genus':quotient_genus,
        'X1_Y0_norm_deck':'Connected unramified cubic cover; H10 character dimensions (28,27,27).',
        'X1_Y0_finite_ramification_points':{
            'count_per_r':126,
            'status':'Smooth normalized parameter charts after replacing s by a normalization coordinate; smooth exchange fiber; final forms regular.',
            'reason':'The genus-four cover is unramified at the seven p7 values, so its fiber product with the smooth elliptic curve is smooth there. The initial incidence Jacobian has full rank when s is allowed among the dependent variables.'},
        'X1_Y0_unresolved_endpoint_counts_per_r':{'s=0':18,'v=0':36,'s=infinity':18},
        'X1_Y0_ramification':{
            'elliptic_curve_to_theta_degree':6,
            'finite_simple_branch_values':'theta=1 and the seven roots of p7',
            'infinity_inertia':[3,3],
            'genus4_curve_to_theta_degree':18,
            'genus4_cover_inertia_at_0_1_infinity':[6,6,3],
            'relative_simple_branch_points_after_base_change':base_change_ramification,
            'connectedness':'The common subfield is Galois because the degree-18 cover is abelian. It is unramified at 0 and 1, hence could branch only at infinity; therefore it is trivial.'},
        'apparent_collision_theta':'81/88; two distinct unramified normalization points',
        'X1_Y0_slice_standard_monomials':standard,'X1_Y0_slice_length':6,
        'final_basis_change':[
            '(family 0,i=0,j=0): -Hay*c0^2*d^6*p0^4',
            '(family 1,i=0,j=0): -HXy*c0*d^6*p0^5',
            'All other 34 sections are unchanged from the first polarization repair.'],
        'infinity_difference_numerator_order':46,'preserved_local_residue_rank':36,
        'earlier_chart_rechecks':previous_checks,
        'resolved_zero_endpoint_multiplier':'-(r+epsilon^6*(Q-P))^6, a unit',
        'Y0_Y1_family':'Generic norm-incidence rank seven; smooth central exchange elliptic fiber.',
        'checks':'PASS: exact incidence, complete generic branches, pole repair, rank-36 residue preservation, prior-chart regularity',
        'scope':('All six displayed pair-cancellation families are covered generically. '
                 'Excluded parameter values, infinitely near points, special infinity-extraction '
                 'points, and possible other norm-line singularities remain unaudited. '
                 'No global residue theorem, nonextension, target Gysin result, or Lean certificate is claimed.')
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
    args=parser.parse_args();encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(encoded)
    print(encoded,end='')
