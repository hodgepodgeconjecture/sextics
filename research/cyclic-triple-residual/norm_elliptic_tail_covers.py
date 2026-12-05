"""Exact cyclic covers at R3(t=-1/2) and R2(D=infinity).

The full norm equations, canonical forms, weighted resolution inputs,
and rational elliptic surface are checked. This is local research;
the new q=infinity ends and the global certificate remain open.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import section_values

ROOT = Path(__file__).resolve().parent
k = sp.Rational(5,7)
X,x,w,y,a,b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
A,B,S,T,z,V,V0,W,r,n,E,G,H,Q,U,M,N = sp.symbols('A B S T z V V0 W r n E G H Q U M N')


def bounds(line,uc):
    orders = {}
    for name,value in section_values(line,uc).items():
        terms = sp.Poly(value,A,B).terms()
        orders[name] = tuple(min(ex[i] for ex,c in terms if c) for i in (0,1))
    answer=[]
    for family in (0,1):
        rows=[]
        for i in range(6):
            for j in range(3):
                ip=6 if (i,j)==(0,0) else i
                factors=[(1,'Hay' if family==0 else 'HXy'),
                         (2 if family==0 else 1,'c0'),(ip,'d'),(j,'U0'),
                         ((10 if family==0 else 11)-ip-2*j,'p0')]
                rows.append(tuple(sum(power*orders[name][i] for power,name in factors)-[12,11][i]
                                  for i in (0,1)))
        assert all(min(row)>=0 for row in rows)
        answer.append(tuple(min(row[i] for row in rows) for i in (0,1)))
    assert answer==[(8,5),(7,3)]
    return orders,answer


def resolution_inputs(beta,line,uc):
    lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    equation=sp.expand((z**3-3*norm*z+beta.subs(lm)).subs(T,1).subs(V,V0+A**12*B**6*W))
    principal=z**3-3*V0*S**2*z+k*r*A**2*B*S+k*r*A**3*B**3
    remainder=sp.expand(equation-principal)
    terms=sp.Poly(remainder,A,B,S,z).terms()
    # Ordinary cone resolution at A=0 and finite B!=0.
    assert all(ex[0]+ex[2]+ex[3]>=4 for ex,c in terms if c)
    # Weighted blowup at the cover origin, weights (2,2,3,3).
    assert all(2*ex[0]+2*ex[1]+3*ex[2]+3*ex[3]>9 for ex,c in terms if c)
    q,c,d=sp.symbols('q c d')
    achart=sp.expand(equation.subs({A:q**2,B:q**2*d,S:q**3*c,z:q**3*z},simultaneous=True)/q**9)
    core=z**3-3*V0*c**2*z+k*r*d*c
    correction=sp.expand(achart-core)
    assert all(ex[1]>=3 for ex,co in sp.Poly(correction,q,d).terms() if co)
    assert achart.subs({d:0,c:0})==z**3
    assert sp.diff(achart,d).subs({d:0,c:0})==0
    assert sp.diff(achart,c).subs({d:0,c:0})==0
    assert sp.det(sp.hessian(achart,(d,c))).subs({d:0,c:0})==-(k*r)**2
    bchart=sp.expand(equation.subs({B:q**2,A:q**2*d,S:q**3*c,z:q**3*z},simultaneous=True)/q**9)
    cubic=z**3-3*V0*c**2*z+k*r*d**2*c+k*r*q**3*d**3
    correction=sp.expand(bchart-cubic)
    min_degree=min(sum(ex) for ex,co in sp.Poly(correction,d,c,z).terms() if co)
    assert min_degree>=4
    # At q=0 the projective cubic is smooth: d*c=0 follows from
    # its d derivative; the other two derivatives force all coordinates zero.
    center=cubic.subs(q,0)
    assert sp.diff(center,d)==2*k*r*d*c
    assert sp.diff(center,c).subs(c,0)==k*r*d**2
    assert sp.diff(center,z).subs({d:0,z:0})==-3*V0*c**2
    assert (2+2+3+3)-1-9==0
    assert 3-1-3==-1
    return {'weighted_blowup_weights':[2,2,3,3],
            'weighted_degree':9,'first_discrepancy':0,
            'A_chart':'Exact A2 critical section d=c=0, kernel z^3, Hessian -(kr)^2.',
            'B_chart_exceptional_cubic':str(cubic),
            'B_chart_higher_total_degree_d_c_z':min_degree,
            'B_chart_second_blowup_discrepancy':-1,
            'remaining_normal_orders_after_cone_blowup':[7,6],
            'quotients':'The local chart and deck stabilizers are finite abelian. The invariant-top-form toric argument in the note handles descent; no SL assumption is used.'}


def chart(C,beta,kind):
    if kind=='R3_minus_half':
        line=[(A**4*B**2*n,A**5*B**4*G),
              (A**14*B**13*H,r+A**18*B**15*Q),(0,1),
              (A**2*B,A**3*B**3),(1,0)]
        uc=(V+A**24*B**18*n*U,A**10*B**5*n*M,A**11*B**7*N)
        dependent=(n,G,H,Q,U,M,N)
        divisors=[(24,18),(10,5),(11,7),(12,9),(13,11),(14,13),(18,15)]
        solutions=[{n:2*r,G:-r,H:k/(6*r**3),Q:(k*r**4-B**3)/(6*r**5),
                    U:k**2/(18*r**3*V**2),M:k*r/V**2,N:5*k*r**2/(3*V**2)}]
    else:
        line=[(A**7*B**5*E,A**5*B**4*G),
              (A**14*B**13*H,r+A**18*B**15*Q),(0,1),
              (A**2*B,A**3*B**3),(1,0)]
        uc=(V+A**27*B**21*U,A**13*B**8*M,A**11*B**7*N)
        dependent=(E,G,H,Q,U,M,N)
        divisors=[(27,21),(13,8),(11,7),(12,9),(16,14),(14,13),(18,15)]
        solutions=[]
        for gg in (-3*r,0):
            sol={G:gg,E:-5/(2*k*(gg+r)),H:-k*gg/(6*r**4),
                 N:k*r*gg/(3*V**2),Q:-(B**3+k*r*gg**3)/(6*r**5)}
            sol[M]=(6+k*r*sol[E])/(3*V**2)
            sol[U]=k*sol[E]*sol[H]/(3*V**2)
            solutions.append(sol)
    lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    root=V**3-1-line[3][0]**6-line[0][0]**6
    incidence=sp.Poly(sp.expand(norm**3-C.subs(lm)+(r**6+1)*T**6-root*S**6),S,T)
    co=[incidence.coeff_monomial(S**(6-j)*T**j) for j in range(7)]
    co[4]=sp.expand(co[4]-A*B**2*co[3])
    divided=[]
    for value,(aa,bb) in zip(co,divisors):
        result=sp.cancel(value/A**aa/B**bb)
        assert not result.as_numer_denom()[1].has(A,B)
        divided.append(result)
    initial=[sp.factor(value.subs(A,0)) for value in divided]
    jac=sp.factor(sp.Matrix(initial).jacobian(dependent).det())
    centers=[]
    for sol in solutions:
        assert all(sp.cancel(value.subs(sol,simultaneous=True))==0 for value in initial)
        jvalue=sp.factor(jac.subs(sol,simultaneous=True))
        assert jvalue!=0 and not jvalue.has(B)
        centers.append({'values':{str(key):str(value) for key,value in sol.items()},
                        'normal_jacobian':str(jvalue)})
    ambient=[aa for j in (0,1,3) for aa in line[j]]+list(uc)
    volume=sp.factor(sp.Matrix(ambient).jacobian((A,B)+dependent).det())
    product=A**sum(row[0] for row in divisors)*B**sum(row[1] for row in divisors)
    coefficient=sp.factor(volume/product)
    expected=3*(n**2 if kind=='R3_minus_half' else 1)/(A**12*B**11)
    assert coefficient==expected
    for value in [aa for pair in line for aa in pair]+list(uc):
        assert all(sum(ex)%3==0 for ex,co in sp.Poly(value,A,B).terms() if co)
    orders,minima=bounds(line,uc)
    return {'line':[[str(aa),str(bb)] for aa,bb in line],
            'norm_coefficients':list(map(str,uc)),'root_equation':str(root),
            'divisors_A_B':divisors,'initial_equations_A_zero':list(map(str,initial)),
            'centers':centers,'ambient_volume':str(volume),'canonical_coefficient':str(coefficient),
            'section_orders':orders,'final_form_coefficient_bounds':minima,
            'resolution':resolution_inputs(beta,line,uc)}


def elliptic_surface():
    q,v,ww,uu,K,aa,ee,dd,xx,yy=sp.symbols('q v w u K a e d x y')
    cubic=z**3-3*V*S**2*z+K*B*S+K*B**3
    node={S:-3*B**2/2,z:-K/(9*V*B)}
    discriminant_condition=729*B**6*V**3-4*K**2
    for value in (cubic,sp.diff(cubic,z)):
        assert sp.rem(sp.cancel(value.subs(node)).as_numer_denom()[0],discriminant_condition,B)==0
    assert sp.cancel(sp.diff(cubic,S).subs(node))==0
    assert sp.diff(cubic,B).subs(node)==3*K*B**2/2
    descended=ww**3-3*V*uu**2*ww+K*q*uu+K*q**2
    assert sp.expand((B**3*cubic).subs({S:uu/B,z:ww/B}).subs(B**3,q)-descended)==0
    quartic=v**2-12*V*ww**4-12*V*K*q**2*ww-K**2*q**2
    error=sp.expand(quartic.subs(v,6*V*ww*uu-K*q))
    assert sp.rem(error,descended,uu)==0
    # An explicit birational quartic-to-Weierstrass map, rather than
    # an inference of isomorphism from j or discriminant alone.
    generic=v**2-aa*ww**4-dd*ww-ee**2
    xm=(2*ee*(v+ee)+dd*ww)/ww**2
    ym=((xm**2-4*aa*ee**2)*ww-xm*dd)/(2*ee)
    num=sp.cancel(ym**2-xm**3+4*aa*ee**2*xm-aa*dd**2).as_numer_denom()[0]
    assert sp.rem(num,generic,v)==0
    inverse=(2*ee*ym+xm*dd)/(xm**2-4*aa*ee**2)
    assert sp.cancel(inverse-ww)==0
    f=-3*V*K**2*q**2;g=27*K**2*q**4
    assert sp.cancel((-4*aa*ee**2/16).subs({aa:12*V,ee:K*q})-f)==0
    assert sp.rem(sp.expand((aa*dd**2/64).subs({aa:12*V,dd:12*V*K*q**2})-g),V**3-1,V)==0
    delta=sp.rem(sp.expand(-16*(4*f**3+27*g**2)),V**3-1,V)
    assert sp.factor(delta)==-432*K**4*q**6*(-2*K+27*q)*(2*K+27*q)
    u=sp.symbols('u')
    finf=sp.expand(u**4*f.subs(q,1/u));ginf=sp.expand(u**6*g.subs(q,1/u))
    assert sp.Poly(finf,u).terms()[0][0][0]==2
    assert sp.Poly(ginf,u).terms()[0][0][0]==2
    return {'cover_plane_cubic':str(cubic),'nodal_condition':str(discriminant_condition),
            'base_derivative_at_node':'3*K*B^2/2, a unit for B!=0',
            'quotient_coordinates':'q=B^3, u=B*S, w=B*z',
            'quotient_cubic':str(descended),'quartic':str(quartic),
            'quartic_to_Weierstrass':'X=(2e(v+e)+d*w)/w^2; Y=((X^2-4ae^2)w-Xd)/(2e); then x=X/4,y=Y/8.',
            'Weierstrass_f':str(f),'Weierstrass_g':str(g),'discriminant':str(sp.factor(delta)),
            'fiber_orders':{'q=0':[2,4,6],'q=infinity':[2,2,4],'q=+/-2K/27':[0,0,1]},
            'fiber_types':['I0*','IV','I1','I1'],
            'minimal_Hodge_line_degree':1,'chi_O':1,'geometric_genus':0,
            'meaning':'Each displayed exceptional elliptic surface has rational smooth minimal model. This does not resolve the q=infinity locus of the surrounding threefold.'}


def main():
    path=ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec=yaml.safe_load(path.read_text());F=sp.sympify(rec['F'])
    assert rec['q']==1 and sp.sympify(rec['A'])==X**3*y**3
    beta=k*(X**3+X*a*b+x*y*a);C=sp.expand(F.subs(w,0))
    assert sp.expand(F-w**6-beta*w**3-C)==0
    return {'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'normalized_toric_base':'t=1/D_old=A^3, s=A^2*B, v=A*B^2, q=B^3=s^3*D_old^2; quotient mu3(1,1).',
            'R3_t_minus_half':chart(C,beta,'R3_minus_half'),
            'R2_infinity_and_extra_branch':chart(C,beta,'R2_infinity'),
            'elliptic_surface':elliptic_surface(),
            'checks':'PASS: exact incidence division, three unit normal Jacobians, actual canonical volumes, all 36 bounds, full weighted-blowup inputs, exact elliptic birational map',
            'scope':'Closes R3(t=-1/2) and R2(D=infinity), with all finite q on their new components. Also controls the finite-q G=0 branch without identifying its other attachment. Each new q=infinity end is unresolved. No global pole theorem, target Gysin result, or Lean certificate.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args()
    result=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(result)
    print(result,end='')
