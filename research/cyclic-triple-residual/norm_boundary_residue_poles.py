"""Repair the infinity residue block at an additional norm boundary.

All identities are exact for the protected sextic. This audits three
generic normalization branches over the (Y0,Y2) cancellation curve,
the earlier displayed generic charts, and the resolved s=0 endpoints.
Other boundary families and special points remain unaudited. No global
extension theorem, Gysin result, or Lean target certificate is asserted.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent


def order(expr, parameter):
    poly = sp.Poly(sp.expand(expr), parameter)
    return min(ex[0] for ex, coefficient in poly.terms() if coefficient)


def polar(u, left, right):
    """u(i_left(pi),i_right(pi)) for pi=vS wedge vT."""
    u0, u1, u2 = u
    a, b = left
    c, d = right
    return sp.expand(u0*b*d-u1*(a*d+b*c)/2+u2*a*c)


def section_values(line, u):
    X, x, y, a, b = line
    def pl(left, right):
        return sp.expand(left[0]*right[1]-left[1]*right[0])
    return {'p0':pl(y,b), 'c0':pl(a,b), 'd':pl(y,x),
            'U0':polar(u,b,b), 'U2':polar(u,y,y),
            'Hay':polar(u,a,y), 'HXy':polar(u,X,y)}


def main():
    X, x, w, y, a, b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec = yaml.safe_load(path.read_text())
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    k = sp.Rational(5,7)
    beta = k*(X**3+X*a*b+x*y*a)
    C = sp.expand(F.subs(w,0))
    assert sp.expand(F-w**6-beta*w**3-C) == 0
    S,T,t,r,s,v,E,G,K,H,Q,U,M,N = sp.symbols(
        'S T epsilon r s v E G K H Q U M N', nonzero=True)

    def reduce_zero(expression, extra=None):
        numerator = sp.cancel(expression).as_numer_denom()[0]
        if extra is not None:
            numerator = sp.together(sp.rem(numerator,extra,E)).as_numer_denom()[0]
        numerator = sp.rem(sp.rem(numerator,v**3-s**6-1,v),r**6+1,r)
        assert sp.expand(numerator) == 0

    # Five linear equations eliminate the complementary normal variables.
    # The remaining tangent cone is a complete intersection of two quadrics.
    Mt = (6*s**5*K+k*s*E)/(3*v**2)
    Nt = k*s*G/(3*v**2)
    cone = [sp.factor(6*v*Mt*Nt-k*G*K-k*r*E**2),
            sp.factor(3*v*Nt**2-2*k*r*E*G)]
    assert sp.Poly(cone[0],E,G,K).total_degree() == 2
    assert sp.Poly(cone[1],E,G,K).total_degree() == 2
    assert sp.Poly(sp.gcd(cone[0],cone[1]),E,G,K).total_degree() == 0

    # All six displayed pair-cancellation families, six r values each.
    # This is an inventory, not a classification of every singular line.
    delta=sp.symbols('delta0:6')
    zero=dict.fromkeys(delta,0)
    families=[
        ('X1,Y0',x,y,a,b,5),('X1,Y1',x,a,y,b,6),
        ('X1,Y2',x,b,y,a,6),('Y0,Y1',y,a,x,b,7),
        ('Y0,Y2',y,b,x,a,5),('Y1,Y2',a,b,x,y,6),
    ]
    family_inventory=[]
    for label,cancel,frameT,other,frameS,expected_rank in families:
        lm={X:delta[0]*S+delta[1]*T,
            cancel:delta[2]*S+(r+delta[3])*T,
            other:(s+delta[4])*S+delta[5]*T,frameS:S,frameT:T}
        cpoly=sp.Poly(sp.expand(C.subs(lm)),S,T)
        cols=[]
        for dv in delta:
            cols.append([sp.diff(cpoly.coeff_monomial(S**(6-j)*T**j),dv).subs(zero)
                         for j in range(7)])
        for n in range(3):
            cols.append([3*v**2 if j==n else 0 for j in range(7)])
        matrix=sp.Matrix.hstack(*map(sp.Matrix,cols))
        active=[j for j in range(7) if any(matrix[j,i]!=0 for i in range(9))]
        assert len(active)==expected_rank
        pivots=matrix[active,:].rref()[1]
        minor=sp.factor(matrix.extract(active,pivots).det())
        assert len(sp.Poly(minor,r,s,v).terms())==1
        family_inventory.append({'cancelling_pair':label,'number_of_curves':6,
                                 'generic_incidence_rank':expected_rank,
                                 'nonzero_minor':str(minor)})

    branches = []
    for name, weights in [
        ('ordinary',(1,1,1,2,3,5,1,1)),
        ('second_smooth',(2,2,1,4,6,10,1,2)),
        ('cuspidal',(3,5,2,10,12,18,2,4)),
    ]:
        we,wg,wx,wh,wq,wu,wm,wn = weights
        line = [(t**we*(1 if name=='ordinary' else E),t**wg*G),
                (s,t**wx*(K if name=='ordinary' else 1)),
                (t**wh*H,r+t**wq*Q),(1,0),(0,1)]
        uc = (v+t**wu*U,t**wm*M,t**wn*N)
        line_map = dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
        binary = sum(uc[j]*S**(2-j)*T**j for j in range(3))
        incidence = sp.Poly(sp.expand(binary**3-C.subs(line_map)
                              +(s**6+1-v**3)*S**6+(r**6+1)*T**6),S,T)
        orders, initial = [], []
        for j in range(7):
            coefficient = incidence.coeff_monomial(S**(6-j)*T**j)
            n = order(coefficient,t)
            orders.append(n)
            initial.append(sp.Poly(coefficient,t).nth(n))
        extra = None
        if name == 'ordinary':
            assert orders == [5,1,1,2,2,2,3]
            solved = {G:6*r*v**3/(k*s**2), K:-k*s**2/(2*(3*s**6-1)),
                      N:2*r*v/s, M:-k*s/(3*v**2*(3*s**6-1)),
                      H:-6*v**6/(k*r**2*s**4), U:-2*v**4/(r**2*s**3),
                      Q:4*v**3/(3*r**2*s**3)}
            unknowns = (G,K,H,Q,U,M,N)
            coordinates = (t,G,s,K,H,Q,U,M,N)
            jac_expected = -58320*r**12*v**6*(3*s**6-1)/(7*s**2)
            exchange_type, multiplicity = 'A1',1
        else:
            solved = {M:2*s**5/v**2}
            if name == 'second_smooth':
                assert orders == [10,1,2,3,4,4,6]
                solved[G] = -20*s**3*(s**6-1)/(k*v**3*(3*s**6-1))
                solved[N] = s**4*(9*s**12+22*s**6+5)/(3*v**5*(3*s**6-1))
                solved[E] = sp.cancel((3*v*solved[N]**2+3*solved[M]**2*solved[N]
                                      -15*s**2)/(2*k*r*solved[G]))
                solved[H] = -k*solved[G]**2/(6*r**4)
                solved[U] = k*s*solved[E]**3*solved[H]/(3*v**2)
                jac_expected = -194400*r**11*s**3*(s**6-1)/7
                exchange_type, multiplicity = 'A2',1
            else:
                assert orders == [18,2,4,6,8,10,12]
                solved[N] = s**4*(s**6+5)/v**5
                solved[G] = sp.cancel((3*v*solved[N]**2+3*solved[M]**2*solved[N]
                                      -15*s**2)/(2*k*r*E))
                solved[H] = (3*solved[M]*solved[N]**2-6*s-k*r*solved[G]**2)/(6*r**5)
                solved[U] = E**6/(3*v**2)
                extra = E**2-20*s**3*(s**6-1)/(k*r*v**6)
                jac_expected = 97200*E**2*r**12*v**6/49
                exchange_type, multiplicity = 'E6',2
                # The two E signs describe one normalized cusp branch.
                for value in [aa for pair in line for aa in pair]+list(uc):
                    assert sp.expand(sp.sympify(value).subs({t:-t,E:-E,G:-G},simultaneous=True)-value) == 0
            solved[Q] = (solved[N]**3-1)/(6*r**5)
            unknowns = (U,M,N,E,G,H,Q)
            coordinates = (t,E,G,s,H,Q,U,M,N)
        for expression in initial:
            reduce_zero(expression.subs(solved,simultaneous=True),extra)
        jac = sp.factor(sp.Matrix(initial).jacobian(unknowns).det())
        reduce_zero(jac.subs(solved,simultaneous=True)-jac_expected,extra)

        # The nine ambient coordinates in the chart Y1=S,Y2=T.
        ambient = [aa for pair in line[:3] for aa in pair]+list(uc)
        volume = sp.factor(sp.Matrix(ambient).jacobian(coordinates).det())
        canonical_order = order(volume,t)-sum(orders)
        assert canonical_order == {'ordinary':-2,'second_smooth':-3,'cuspidal':-5}[name]

        z,tau,R,Z = sp.symbols('z tau R Z')
        exchange = sp.expand((z**3-3*binary*z+beta.subs(line_map)).subs(T,1))
        if name in ('ordinary','second_smooth'):
            homogeneous = sp.Poly(sp.expand(exchange.subs(
                {S:tau*S,z:tau*z,t:tau*t},simultaneous=True)),tau)
            quadratic = homogeneous.nth(2)
            if name == 'ordinary':
                det = sp.factor(sp.hessian(quadratic,(S,t,z)).det())
                assert sp.expand(det+18*k*r*s*N**2) == 0
            else:
                det = sp.factor(sp.hessian(quadratic,(S,t)).det())
                assert sp.expand(det+(k*r)**2) == 0
                assert homogeneous.nth(3).subs({S:0,t:0}) == z**3
            exchange_initial = str(quadratic)
        else:
            weighted = sp.Poly(sp.expand(exchange.subs(
                {t:tau**3,S:tau**6*R,z:tau**4*Z},simultaneous=True)),tau)
            assert min(ex[0] for ex,c in weighted.terms() if c) == 12
            principal = weighted.nth(12)
            assert sp.expand(principal-Z**3-k*r*s*R**2-k*r*R) == 0
            assert sp.expand(principal.subs(R,R-1/(2*s))
                             -(Z**3+k*r*s*R**2-k*r/(4*s))) == 0
            exchange_initial = str(principal)

        values = section_values(line,uc)
        section_orders = {key:order(value,t) for key,value in values.items()}
        minima = []
        for family in (0,1):
            vals = []
            for i in range(6):
                for j in range(3):
                    padding = (10 if family==0 else 11)-i-2*j
                    val = section_orders['Hay' if family==0 else 'HXy']
                    val += (2 if family==0 else 1)*section_orders['c0']
                    val += i*section_orders['d']+j*section_orders['U0']+padding*section_orders['p0']
                    vals.append(val+canonical_order)
            minima.append(min(vals))
        assert all(n>=0 for n in minima)
        # The original i=5,j=2 first-family numerator has no p0 factor.
        assert section_orders['U2']==section_orders['c0']==section_orders['d']==section_orders['U0']==0
        branches.append({'branch':name,'normal_coordinate_orders':list(weights),
                         'incidence_orders':orders,'initial_equations':list(map(str,initial)),
                         'solved_initial_coefficients':{str(key):str(value) for key,value in solved.items()},
                         'additional_relation':str(extra) if extra is not None else None,
                         'initial_jacobian_on_branch':str(jac_expected),
                         'ambient_volume_jacobian':str(volume),
                         'canonical_three_form_order':canonical_order,
                         'exchange_type':exchange_type,'exchange_initial':exchange_initial,
                         'branch_multiplicity':multiplicity,'section_order_lower_bounds':section_orders,
                         'original_top_corner_form_order':canonical_order,
                         'repaired_form_order_lower_bounds_by_family':minima})
    assert sum(branch['branch_multiplicity'] for branch in branches)==4

    # A universal tautological identity, before choosing a frame.
    ys,yt,aa,at,bs,bt,xs,xt,u0,u1,u2 = sp.symbols('ys yt aa at bs bt xs xt u0 u1 u2')
    yy,bb,aaa,xx = (ys,yt),(bs,bt),(aa,at),(xs,xt)
    quad = (u0,u1,u2)
    p0 = ys*bt-yt*bs
    for pair in (aaa,xx):
        cp = pair[0]*bt-pair[1]*bs
        yp = ys*pair[1]-yt*pair[0]
        assert sp.expand(p0*polar(quad,pair,yy)-cp*polar(quad,yy,yy)
                         -yp*polar(quad,bb,yy)) == 0

    # Preserve the infinity block: the correction has order 25, above
    # the logarithmic numerator order 16. All exponents are nonnegative.
    B,P,V = sp.symbols('B P V',nonzero=True)
    infinity_line = [(t**4*E,t**9*G),(t**25*P,r+t**30*Q),
                     (1,0),(t**2,t**7*B),(0,1)]
    infinity_u = (V+t**24*U,t**14*M,t**10*N)
    iv = section_values(infinity_line,infinity_u)
    first = sp.expand(iv['Hay']*iv['c0']**2)
    second = sp.expand(iv['HXy']*iv['c0'])
    assert sp.Poly(first,t).nth(16)==N
    assert sp.Poly(second,t).nth(16)==E*N
    assert order(iv['U2']*iv['c0']**3-iv['p0']*first,t)==25
    assert order(iv['U2']*(t**4*E)*iv['c0']-iv['p0']*second,t)==25
    degree_checks = []
    for family,basic_degree in ((0,4),(1,3)):
        for i in range(6):
            for j in range(3):
                padding=14-basic_degree-i-2*j
                assert padding >= (1 if family==0 else 2)
                degree_checks.append({'family':family,'i':i,'j':j,'p0_padding':padding})

    # Resolve the earlier zero endpoints as a two-variable regularity
    # test, using the already verified unit-Jacobian normalization.
    st_line=[(s*t**2*E,s**2*t**3*G),(s*t**5*P,r+t**6*Q),
             (s,t),(1,0),(0,1)]
    st_u=(sp.Function('V')(s)+s**5*t**11*U,s**2*t*M,s*t**2*N)
    st_old=[aa for pair in st_line[:3] for aa in pair]+list(st_u)
    st_jac=sp.factor(sp.Matrix(st_old).jacobian((s,t,E,G,P,Q,U,M,N)).det())
    assert st_jac==s**12*t**30
    assert sp.cancel(st_jac/(s**13*t**32))==1/(s*t**2)
    st_sections=section_values(st_line,st_u)
    for key,divisor in [('Hay',s**2*t**2),('HXy',s**2*t**4)]:
        quotient=sp.cancel(st_sections[key]/divisor)
        assert not sp.denom(quotient).has(s,t)

    # The earlier exact charts have unit normal Jacobians generically.
    # Recompute their ambient volume and the replacement valuations;
    # cancellations after solving the normal variables only improve
    # these numerator lower bounds.
    A,v0,v1,v2 = sp.symbols('A v0 v1 v2')
    vs=sp.Function('v')(s)
    older=[
        ('genus34',
         [(t**2*E,t**3*G),(t**5*P,r+t**6*Q),(s+t**11*H,t*K),(1,0),(0,1)],
         (vs,t,t**2*N),(E,G,P,Q,s,H,K,t,N),[11,1,2,3,4,5,6],0,'ab'),
        ('fermat_rank6',
         [(t**3*E,t**3*G),(t**9*P,r+t**12*Q),(s+t**3*H,t**3*K),(1,0),(0,1)],
         (t*A,t,t**4*N),(E,G,P,Q,H,K,t,A,N),[3,3,3,3,6,9,12],-1,'ab'),
        ('fermat_rank5a',
         [(t**2*E,t),(r+t**3*P,t**3*Q),(1,0),(t*H,s+t**3*K),(0,1)],
         (t*v0,t*v1,t*v2),(E,t,P,Q,H,K,v0,v1,v2),[3,3,3,3,2,1,3],0,'yb'),
        ('fermat_rank5b_small',
         [(t**3*E,t**6*G),(r+t**6*P,t**3*Q),(t**12*H,s+t**15*K),(1,0),(0,1)],
         (t**2*A,t**2,t**5*N),(E,G,P,Q,H,K,A,t,N),[6,3,6,6,9,12,15],-1,'ab'),
        ('fermat_rank5b_large',
         [(t**3*E,t**6*G),(r+t**6*P,t**3*Q),(t**6*H,s+t**6*K),(1,0),(0,1)],
         (t**2*v0,t**2*v1,t**2),(E,G,P,Q,H,K,v0,v1,t),[6,3,6,6,6,6,6],0,'ab'),
    ]
    older_audit=[]
    for name,old_line,old_u,coordinates,inc_orders,relative,frame in older:
        varying=old_line[:3] if frame=='ab' else [old_line[i] for i in (0,1,3)]
        ambient=[aa for pair in varying for aa in pair]+list(old_u)
        volume=sp.factor(sp.Matrix(ambient).jacobian(coordinates).det())
        pole=order(volume,t)-sum(inc_orders)+relative
        vals={key:order(value,t) for key,value in section_values(old_line,old_u).items()}
        minima=[]
        for family in (0,1):
            all_orders=[]
            for i in range(6):
                for j in range(3):
                    padding=(10 if family==0 else 11)-i-2*j
                    val=vals['Hay' if family==0 else 'HXy']+(2 if family==0 else 1)*vals['c0']
                    val+=i*vals['d']+j*vals['U0']+padding*vals['p0']
                    all_orders.append(val+pole)
            minima.append(min(all_orders))
        assert all(value>=0 for value in minima)
        older_audit.append({'chart':name,'ambient_volume_jacobian':str(volume),
                            'canonical_three_form_order':pole,
                            'section_order_lower_bounds':vals,
                            'repaired_form_order_lower_bounds_by_family':minima})

    prior_report=json.loads((ROOT/'norm-boundary-residue-block.json').read_text())
    assert prior_report['protected_target_sha256']==hashlib.sha256(path.read_bytes()).hexdigest()
    assert prior_report['matrix_check']['full_order']==36
    assert prior_report['matrix_check']['full_determinant']==1
    return {
        'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'additional_boundary':'X0=0, X1=s*S, Y0=r*T, Y1=S, Y2=T; u=v*S^2',
        'base_relations':['r^6=-1','v^3=s^6+1'],
        'generic_exclusions':'s*v*(s^6-1)*(3*s^6-1)=0 and infinity',
        'displayed_cancellation_family_inventory':family_inventory,
        'normal_tangent_cone':list(map(str,cone)),
        'cone_degrees':[2,2], 'cone_quadrics_coprime':True,
        'normal_complete_intersection_multiplicity':4,
        'three_normalization_branches':branches,
        'exhaustion_reason':'The three reduced branches have multiplicities 1,1,2, summing to the complete-intersection multiplicity four.',
        'repaired_sections':[
            'Hay*c0^2*d^i*U0^j*p0^(10-i-2j)',
            'HXy*c0*d^i*U0^j*p0^(11-i-2j)'],
        'section_indices':'0<=i<=5, 0<=j<=2',
        'section_definitions':'Hay=u(i_Y1(pi),i_Y0(pi)); HXy=u(i_X0(pi),i_Y0(pi)); both in H0(L^2)',
        'degree14_checks':degree_checks,
        'infinity_initial_numerators':['epsilon^16*N','epsilon^16*E*N'],
        'difference_from_old_block_order':25,
        'preserved_residue_block_rank':36,
        'zero_endpoint_volume_factor':'1/(s*t^2)',
        'zero_endpoint_numerator_divisibility':{'Hay':'s^2*t^2','HXy':'s^2*t^4'},
        'earlier_generic_chart_audit':older_audit,
        'checks':'PASS: exact incidence, three normalization branches, exchange ADE types, tautological repair, residue preservation, zero endpoints',
        'scope':('One additional cancellation family generically and the earlier zero endpoints. '
                 'Other cancellation families, special parameters, and infinitely near components '
                 'remain. This is not a global extension, nonextension, Gysin, or HasCertificate result.'),
    }


if __name__ == '__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
    args=parser.parse_args();encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(encoded)
    print(encoded,end='')
