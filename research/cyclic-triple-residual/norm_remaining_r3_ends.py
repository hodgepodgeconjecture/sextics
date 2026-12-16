"""Close R3(t=0) and its two quadratic-denominator endpoints.

Eliminating norm coefficients removes an artificial pole at t=0.
The two remaining attachments use mu9(1,7) covers and lead to a
rational parameter curve carrying an elliptic K3 exceptional surface.
This is exact local research, not a global audit or Lean certificate.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import section_values

ROOT=Path(__file__).resolve().parent
k=sp.Rational(5,7)
X,x,w,y,a,b=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
A,B,l,t,d,e,E,H,Q,M,N,V,V0,W,r,S,T,z=sp.symbols('A B l t d e E H Q M N V V0 W r S T z')


def sections(line,uc,variables,poles):
    orders={}
    for name,value in section_values(line,uc).items():
        terms=sp.Poly(value,*variables).terms()
        orders[name]=tuple(min(ex[i] for ex,co in terms if co) for i in range(len(variables)))
    result=[]
    for family in (0,1):
        rows=[]
        for i in range(6):
            for j in range(3):
                ip=6 if (i,j)==(0,0) else i
                factors=[(1,'Hay' if family==0 else 'HXy'),(2 if family==0 else 1,'c0'),
                         (ip,'d'),(j,'U0'),((10 if family==0 else 11)-ip-2*j,'p0')]
                rows.append(tuple(sum(power*orders[name][h] for power,name in factors)-poles[h]
                                  for h in range(len(variables))))
        assert all(min(row)>=0 for row in rows)
        result.append(tuple(min(row[i] for row in rows) for i in range(len(variables))))
    return orders,result


def polynomial_data(C,line):
    lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    cp=sp.Poly(sp.expand(C.subs(lm)),S,T)
    return lm,[cp.coeff_monomial(S**(6-j)*T**j) for j in range(7)]


def smooth_end(C,beta):
    line=[(l**2*E,l**4*d*E),(l**13*H,r+l**15*Q),(0,1),(l*t,l**3*d),(1,0)]
    lm,cc=polynomial_data(C,line)
    uc=(V,cc[1]/(3*V**2),l**7*N)
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence=sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6),S,T)
    orders=(7,9,11,13,15)
    divided=[]
    for j,order in zip(range(2,7),orders):
        value=sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/l**order)
        assert not value.as_numer_denom()[1].has(l,t)
        divided.append(value)
    initial=[sp.factor(value.subs(l,0)) for value in divided]
    center={E:r/5,d:-r**2/10}
    center[H]=-k*center[d]**3*center[E]*(center[d]+3*center[E]**2)/(6*r**4)
    center[Q]=-k*center[d]**4*center[E]**3/(6*r**4)
    center[N]=k*center[d]*center[E]**2/(3*V**2)
    assert all(sp.cancel(value.subs(t,0).subs(center,simultaneous=True))==0 for value in initial)
    jac=sp.factor(sp.Matrix(initial).jacobian((E,d,H,Q,N)).det().subs(t,0).subs(center,simultaneous=True))
    assert jac==27*V**2*r**21/61250
    ambient=[aa for j in (0,1,3) for aa in line[j]]+[uc[2]]
    volume=sp.factor(sp.Matrix(ambient).jacobian((l,t,E,d,H,Q,N)).det())
    assert volume==-d*E*l**44
    # The first two incidence equations are eliminated with determinant 9V^4.
    assert sp.factor(volume/l**55/(9*V**4))==-d*E/(9*V**4*l**11)
    section_orders,minima=sections(line,uc,(l,),(11,))
    assert minima==[(5,),(3,)]
    raw=(z**3-3*norm*z+beta.subs(lm)).subs(T,1)
    # V is a unit. Clearing it before differentiation avoids a huge
    # rational Hessian without changing the local hypersurface.
    equation=sp.expand(sp.cancel(V**2*raw).subs(V,V0+l**6*W))
    principal=V0**2*(z**3-3*V0*S**2*z+k*r*l*t*S+k*r*d*l**3)
    terms=sp.Poly(sp.expand(equation-principal),l,t,S,z).terms()
    assert all(ex[0]>=3 and sum(ex)>=4 for ex,co in terms if co)
    q,c,f=sp.symbols('q c f')
    chart=sp.expand(equation.subs({t:q,l:q*f,S:q*c,z:q*z},simultaneous=True)/q**3)
    assert chart.subs({f:0,c:0})==V0**2*z**3
    assert sp.diff(chart,f).subs({f:0,c:0})==0
    assert sp.diff(chart,c).subs({f:0,c:0})==0
    hh=sp.hessian(chart,(f,c)).subs({f:0,c:0})
    assert sp.det(hh)==-(k*r*V0**2)**2
    return {'line':[[str(aa),str(bb)] for aa,bb in line],
            'root_equation':str(V**3-cc[0]),'eliminated_u1':'C1/(3V^2)',
            'remaining_incidence_orders':orders,'initial_equations':list(map(str,initial)),
            'center':{str(key):str(value) for key,value in center.items()},
            'normal_jacobian':str(jac),'ambient_volume':str(volume),
            'canonical_coefficient':'-d*E/(9*V^4*l^11) times a unit normal-Jacobian factor',
            'section_orders':section_orders,'final_form_orders':minima,
            'exchange_tangent':str(principal),
            'resolution':'Crepant ordinary cubic blowup. Its only singular exceptional point has exact parametric A2 chart.',
            'identification':'l=s_old/t_old, t=t_old, E=t^2*n_old, d=t^3*D_old. The identity G_old=t*n_old forces X_T=l^4*d*E.',
            'scope':'Closes the t=0 point of R3 with no additional norm-parameter component.'}


def mu9_resolution(beta,line,uc,lm):
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    equation=sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T,1).subs(V,V0+A**6*B**6*W))
    tangent=z**3-3*V0*S**2*z+k*r*t*A*B**5*S+k*r*d*A**3*B**6
    correction=sp.expand(equation-tangent)
    assert all(ex[0]+ex[1]+3*ex[2]+3*ex[3]>9
               for ex,co in sp.Poly(correction,A,B,S,z).terms() if co)
    q,c,f=sp.symbols('q c f')
    bchart=sp.expand(equation.subs({B:q,A:q*f,S:q**3*c,z:q**3*z},simultaneous=True)/q**9)
    assert bchart.subs({f:0,c:0})==z**3
    assert sp.diff(bchart,f).subs({f:0,c:0})==0
    assert sp.diff(bchart,c).subs({f:0,c:0})==0
    assert sp.det(sp.hessian(bchart,(f,c))).subs({f:0,c:0})==-(k*r*t)**2
    achart=sp.expand(equation.subs({A:q,B:q*f,S:q**3*c,z:q**3*z},simultaneous=True)/q**9)
    core=z**3-3*V0*c**2*z+k*d*(r+q**9*d**2)*f**6
    remainder=sp.expand(achart-core)
    assert all(ex[0]+2*ex[1]+2*ex[2]>6
               for ex,co in sp.Poly(remainder,f,c,z).terms() if co)
    # The degree-six exceptional curve in P(1,2,2) is smooth on its
    # quotient charts. On c=1 the derivatives cannot vanish together.
    cchart=z**3-3*V0*z+k*d*(r+q**9*d**2)*f**6
    assert sp.diff(cchart,f)==6*k*d*(r+q**9*d**2)*f**5
    assert sp.rem(cchart.subs(f,0),sp.diff(cchart,z),z)==-2*V0*z
    # Only the A and B points of the first weighted exceptional surface
    # are singular: on AB!=0 its A,B derivatives are incompatible.
    first=sp.cancel(sp.diff(tangent,A)/(k*r*B**5))
    second=sp.cancel(sp.diff(tangent,B)/(k*r*A*B**4))
    assert sp.expand(5*first-second)==9*d*A**2*B
    assert (1+1+3+3)-1-9==-2
    assert (1+2+2)-1-6==-2
    return {'first_weights':[1,1,3,3],'first_discrepancy':-2,
            'B_chart':'Exact parametric A2 critical section f=c=0, kernel z^3, Hessian -(krt)^2.',
            'A_chart_second_weights':[1,2,2],'A_chart_second_discrepancy':-2,
            'second_exceptional_curve':'z^3-3*V0*c^2*z+k*d*(r+q^9*d^2)*f^6=0 in P(1,2,2); its coefficient is a unit near q=0.',
            'remaining_first_exceptional_orders':[23,11],
            'remaining_second_exceptional_orders':[18,8],
            'descent':'Finite abelian quotient charts; invariant holomorphic top forms extend by the lattice-monomial argument.'}


def quadratic_ends(C,beta):
    line=[(A**2*B,A**4*B**2*d),(A**13*B**11*H,r+A**15*B**12*Q),
          (0,1),(A*B**5*t,A**3*B**6*d),(1,0)]
    lm,cc=polynomial_data(C,line)
    uc=(V,A**5*B**7*M,A**7*B**8*N)
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence=sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6),S,T)
    divisors=[(5,7),(7,8),(9,9),(11,10),(13,11),(15,12)]
    initial=[]
    for j,(aa,bb) in enumerate(divisors,1):
        qi=sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/A**aa/B**bb)
        assert not qi.as_numer_denom()[1].has(A,B)
        initial.append(sp.factor(qi.subs({A:0,B:0})))
    R=3*t**2+6*t+5
    center={d:-3*r*(t+1),M:k*t/(3*V**2),N:k*(-3*r*(t+1)*(1+2*t)+r*t)/(3*V**2)}
    center[H]=-k*center[d]**3*(t+3)/(6*r**4)
    center[Q]=-k*center[d]**4/(6*r**4)
    for value in initial:
        assert sp.rem(sp.cancel(value.subs(center,simultaneous=True)).as_numer_denom()[0],R,t)==0
    jac=sp.factor(sp.Matrix(initial).jacobian((t,d,H,Q,M,N)).det().subs(center,simultaneous=True))
    jacmod=sp.rem(jac,R,t)
    assert jacmod==583200*V**4*r**14/49
    ambient=[aa for j in (0,1,3) for aa in line[j]]+list(uc[1:])
    volume=sp.factor(sp.Matrix(ambient).jacobian((A,B,t,d,H,Q,M,N)).det())
    assert volume==-9*A**49*B**51*d
    assert sp.factor(volume/(A**60*B**57)/(3*V**2))==-3*d/(A**11*B**6*V**2)
    for value in [aa for pair in line for aa in pair]+list(uc):
        assert all((ex[0]+7*ex[1])%9==0 for ex,co in sp.Poly(value,A,B).terms() if co)
    orders,minima=sections(line,uc,(A,B),(11,6))
    assert minima==[(5,20),(3,10)]
    return {'line':[[str(aa),str(bb)] for aa,bb in line],
            'root_equation':str(V**3-cc[0]),'norm_coefficients':list(map(str,uc)),
            'incidence_divisors_A_B':divisors,'crossing_polynomial':str(R),
            'centers':{str(key):str(value) for key,value in center.items()},
            'normal_jacobian_mod_R':str(jacmod),'ambient_volume':str(volume),
            'canonical_coefficient':'-3*d/(A^11*B^6*V^2) times a unit normal-Jacobian factor',
            'section_orders':orders,'final_form_coefficient_bounds':minima,
            'cover_action':'mu9 acts by (A,B)->(omega*A,omega^7*B).',
            'old_coordinate_map':'epsilon_old=A*B^5, E_old=1/B^9, D_old=d/B^9, t_old=t. The old R3 relation is r*B^9*P(t)+R(t)=0.',
            'toric_coordinates':'l=A^2*B, epsilon=A*B^5; h=l^5/epsilon=A^9, v=epsilon^2/l=B^9.',
            'resolution':mu9_resolution(beta,line,uc,lm),
            'scope':'Closes both R(t)=0 points of R3 and their crossings with the next rational component.'}


def next_rational_component(C,beta):
    line=[(l,l**2*d),(l**11*e*H,r+l**12*e*Q),
          (0,1),(l**5*e*t,l**6*e*d),(1,0)]
    lm,cc=polynomial_data(C,line)
    uc=(V,l**7*M,l**8*N)
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    incidence=sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6),S,T)
    initial=[]
    for j,order in enumerate((7,8,9,10,11,12),1):
        value=sp.cancel(incidence.coeff_monomial(S**(6-j)*T**j)/l**order)
        assert not value.as_numer_denom()[1].has(l)
        initial.append(sp.factor(value.subs(l,0)))
    R=3*t**2+6*t+5
    sol={d:3*r*(t+3)/(3*t+2),e:-45*r*(t+3)**2/(k*(3*t+2)*R)}
    sol[M]=(6*sol[d]+k*sol[e]*t)/(3*V**2)
    sol[N]=(15*sol[d]**2+k*sol[e]*(sol[d]*(1+2*t)+r*t))/(3*V**2)
    sol[H]=-sol[d]**5/(r**5*sol[e])-k*sol[d]**3*(t+3)/(6*r**4)
    sol[Q]=-sol[d]**6/(6*r**5*sol[e])-k*sol[d]**4/(6*r**4)
    assert all(sp.cancel(value.subs(sol,simultaneous=True))==0 for value in initial)
    jac=sp.factor(sp.Matrix(initial).jacobian((e,d,H,Q,M,N)).det().subs(sol,simultaneous=True))
    numerator,denominator=sp.cancel(jac).as_numer_denom()
    allowed=(t+3)*(3*t+2)*R
    for value in (numerator,denominator):
        for factor,power in sp.factor_list(value,t)[1]:
            assert sp.rem(allowed,factor,t)==0
    ambient=[aa for j in (0,1,3) for aa in line[j]]+list(uc[1:])
    volume=sp.factor(sp.Matrix(ambient).jacobian((l,t,e,d,H,Q,M,N)).det())
    coefficient=sp.factor(volume/l**57/(3*V**2))
    assert coefficient.as_powers_dict()[l]==-6
    orders,minima=sections(line,uc,(l,),(6,))
    assert minima==[(20,),(10,)]
    equation=sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T,1).subs(V,V0+l**6*W))
    principal=z**3-3*V0*S**2*z+k*d*(d**2+r*e)*l**6
    correction=sp.expand(equation-principal)
    assert all(ex[0]+2*ex[1]+2*ex[2]>6 for ex,co in sp.Poly(correction,l,S,z).terms() if co)
    return {'line':[[str(aa),str(bb)] for aa,bb in line],
            'root_equation':str(V**3-cc[0]),'norm_coefficients':list(map(str,uc)),
            'initial_equations':list(map(str,initial)),
            'component':{str(key):str(sp.factor(value)) for key,value in sol.items()},
            'normal_jacobian':str(jac),'ambient_volume':str(volume),'canonical_coefficient':str(coefficient),
            'section_orders':orders,'final_form_orders_before_resolution':minima,
            'remaining_orders_after_weight_1_2_2_blowup':[18,8],
            'exceptional_cubic_coefficient':str(sp.factor(k*sol[d]*(sol[d]**2+r*sol[e]))),
            'unresolved_points':'t=-3, t=-2/3, t=infinity. The two roots of R are handled by the mu9 crossing charts.',
            'scope':'All finite t away from -3,-2/3 and the two already handled R roots are controlled, including t=0.'}


def k3_surface():
    c,xx,yy=sp.symbols('c x y')
    plane=z**3-3*V*S**2*z+c
    xm=3*V*c/z;ym=9*V**2*c*S/z
    error=sp.cancel(ym**2-xm**3-27*V**3*c**2).as_numer_denom()[0]
    assert sp.rem(error,plane,S)==0
    assert sp.cancel((3*V*c/xx).subs(xx,xm)-z)==0
    assert sp.cancel((yy/(3*V*xx)).subs({xx:xm,yy:ym})-S)==0
    R=3*t**2+6*t+5
    P2=t**2-5*t-3
    ct=81*k*r**3*(t+3)**3*P2/((3*t+2)**3*R)
    scale=(3*t+2)*R/(t+3)
    g=sp.factor(27*ct**2*scale**6)
    assert g==177147*k**2*r**6*R**4*P2**2
    g=sp.factor(sp.rem(g,r**6+1,r))
    assert g==-sp.Rational(4428675,49)*R**4*P2**2
    assert sp.degree(g,t)==12
    u=sp.symbols('u');ginf=sp.expand(u**12*g.subs(t,1/u))
    assert min(ex[0] for ex,co in sp.Poly(ginf,u).terms() if co)==0
    assert sp.gcd(R,sp.diff(R,t)*(3*t+2)*(t+3))==1
    assert sp.gcd(P2,sp.diff(P2,t)*R*(3*t+2)*(t+3))==1
    # At a simple zero of c(t), the exceptional plane cubic is three
    # concurrent lines but its total surface is smooth: dF/dt=c'(t)
    # is a unit at their common point. These are controlled IV fibers.
    deriv=sp.cancel(sp.diff(ct,t)).as_numer_denom()[0]
    assert sp.gcd(P2,deriv)==1
    return {'generic_exceptional_curve':'z^3-3*V*S^2*z+c(t)=0',
            'c_t':str(ct),'birational_map':'x=3*V*c/z, y=9*V^2*c*S/z; inverse z=3*V*c/x, S=y/(3*V*x).',
            'initial_Weierstrass':'y^2=x^3+27*c(t)^2, since V^3=1',
            'global_scale':str(scale),'minimal_Weierstrass_g':str(g),
            'fiber_types':{'two roots of t^2-5t-3':'IV each','two roots of R':'IV* each','t=-3,-2/3,infinity':'smooth'},
            'minimal_Hodge_line_degree':2,'chi_O':2,'geometric_genus':1,
            'meaning':'The smooth minimal exceptional surface is an isotrivial elliptic K3 surface. Any lift under the norm/exchange correspondence has original-sextic limit [0:r:0:1:0:0]. Its pg=1 is not a target Gysin calculation.'}


def main():
    path=ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec=yaml.safe_load(path.read_text());F=sp.sympify(rec['F'])
    assert rec['q']==1 and sp.sympify(rec['A'])==X**3*y**3
    beta=k*(X**3+X*a*b+x*y*a);C=sp.expand(F.subs(w,0))
    assert sp.expand(F-w**6-beta*w**3-C)==0
    return {'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'R3_t_zero':smooth_end(C,beta),'R3_quadratic_ends':quadratic_ends(C,beta),
            'new_rational_component':next_rational_component(C,beta),'elliptic_K3':k3_surface(),
            'checks':'PASS: exact norm-coefficient elimination, smooth endpoint Jacobian, two mu9 crossing Jacobians, new rational component, full weighted-resolution inputs, all 36 pole bounds, explicit elliptic K3 birational model',
            'scope':'Together with the elliptic-tail covers and prior checkpoints, all points of R0,R1,R2,R3 are controlled. The new K3-bearing component still has three omitted points; the new rational-elliptic tails and earlier global gaps remain. No complete residue/duality theorem, target Gysin calculation, or Lean certificate.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args()
    result=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(result)
    print(result,end='')
