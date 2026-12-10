"""A toric bridge at the finite lambda=1/9 pole of the genus-four curve.

Exact original-polynomial checks identify an etale A2 base model and
bound all 36 forms on its cyclic cover. The accompanying note proves
extension using a crepant cubic blowup and its two A2 charts. The two
ends of the new rational exceptional component remain unaudited.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import section_values

ROOT=Path(__file__).resolve().parent


def main():
    X,x,w,y,a,b=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    path=ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec=yaml.safe_load(path.read_text());F=sp.sympify(rec['F']);k=sp.Rational(5,7)
    assert rec['q']==1 and sp.sympify(rec['A'])==X**3*y**3
    beta=k*(X**3+X*a*b+x*y*a);C=sp.expand(F.subs(w,0))
    assert sp.expand(F-w**6-beta*w**3-C)==0
    s,h,n,t,S,T,E,G,H,Q,U,M,V,r=sp.symbols('s h n tau S T E G H Q U M V r')
    line=[(s**5*t*E,s**10*t**2*n*G),
          (s**31*t**5*n**3*H,r+s**39*t**6*n**3*Q),
          (0,1),(s,s**9*t),(1,0)]
    uc=(V+s**39*t**6*n**3*U,s**8*t*M,s**13*t**2*n)
    lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    u=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    root=V**3-1-s**6-s**30*t**6*E**6
    inc=sp.Poly(sp.expand(u**3-C.subs(lm)+(r**6+1)*T**6-root*S**6),S,T)
    divisors=[(39,6,3),(8,1,0),(13,2,1),(21,3,1),(26,4,2),(31,5,3),(39,6,3)]
    divided=[]
    for j,(sa,ta,na) in enumerate(divisors):
        coefficient=inc.coeff_monomial(S**(6-j)*T**j)
        poly=sp.Poly(coefficient,s,t,n);terms=[]
        for (aa,bb,cc),value in poly.terms():
            # Use s^3=h*n only as needed to cancel a missing n factor.
            dh=max(na-cc,0);aa-=sa+3*dh;bb-=ta;cc+=dh-na
            assert min(aa,bb,cc)>=0
            terms.append(value*s**aa*t**bb*n**cc*h**dh)
        q=sp.expand(sum(terms));divided.append(q)
        error=sp.expand(coefficient-s**sa*t**ta*n**na*q)
        assert sp.rem(error,h*n-s**3,h)==0
    initial=[q.subs({s:0,h:0,n:0}) for q in divided]
    center={E:9*V**3/(k*r),t:k**2*r**2/(81*V**6),M:3*V,
            G:3*V**2/(k*r),H:-1/(18*r**5),Q:1/(9*r**5),
            U:-1/(6*r**6*V**2)}
    def reduce_root(expr):
        numerator=sp.cancel(expr).as_numer_denom()[0]
        assert sp.rem(sp.rem(numerator,V**3-1,V),r**6+1,r)==0
    for q in initial:reduce_root(q.subs(center,simultaneous=True))
    normal_jac=sp.factor(sp.Matrix(initial).jacobian((U,M,G,E,t,H,Q)).det())
    center_jac=sp.factor(normal_jac.subs(center,simultaneous=True))
    assert center_jac==78732*V**10*r**10

    # The new exceptional component has a rational E coordinate. At
    # finite E != 0 it is smooth, even where its projection to n ramifies.
    exceptional=[q.subs({s:0,h:0}) for q in divided]
    rational={M:k*r*E/(3*V**2),G:3*V**2/(k*r),t:k*r/(9*V**3*E),
              n:(k*r**2*E**2-9*r*V**3*E)/V**2}
    rational[H]=-k*r*rational[t]*rational[G]**3/(6*r**5)
    rational[Q]=(1-k*r*rational[t]*rational[G]**3)/(6*r**5)
    rational[U]=k*E*rational[H]/(3*V**2)
    for q in exceptional:reduce_root(q.subs(rational,simultaneous=True))
    curve_jac=sp.factor(sp.Matrix(exceptional).jacobian((U,M,G,n,t,H,Q)).det())
    curve_jac_on_component=sp.factor(curve_jac.subs(rational,simultaneous=True))
    assert curve_jac_on_component!=0
    assert len(sp.Poly(sp.together(curve_jac_on_component).as_numer_denom()[0],E,V,r).terms())==1

    # Ambient residue conversion: ds wedge dn = n * eta_A2, where
    # eta_A2 is the dualizing generator ds wedge dn/n of h*n=s^3.
    ambient=[aa for j in (0,1,3) for aa in line[j]]+list(uc)
    volume=sp.factor(sp.Matrix(ambient).jacobian((s,n,t,E,G,H,Q,U,M)).det())
    assert volume==-n**10*s**154*t**23
    assert [sum(row[j] for row in divisors) for j in range(3)]==[177,27,13]
    assert sp.cancel(volume/(s**177*t**27*n**13)*n)==-s**-23*t**-4*n**-2

    # Pull back h=A^3,n=B^3,s=A*B. Its A2 dualizing generator is
    # 3*dA wedge dB; all final numerator coefficients become regular.
    A,B,z,V0,W=sp.symbols('A B z V0 W')
    base_map={s:A*B,n:B**3,h:A**3}
    assert sp.expand((h*n-s**3).subs(base_map))==0
    assert sp.det(sp.Matrix([A*B,B**3]).jacobian((A,B)))/B**3==3
    values=section_values(line,uc)
    cover_orders={}
    for name,value in values.items():
        poly=sp.Poly(sp.expand(value.subs(base_map)),A,B)
        cover_orders[name]=(min(ex[0] for ex,c in poly.terms() if c),
                            min(ex[1] for ex,c in poly.terms() if c))
    minima=[]
    for family in (0,1):
        found=[]
        for i in range(6):
            for j in range(3):
                ip=6 if i==0 and j==0 else i
                padding=(10 if family==0 else 11)-ip-2*j
                factors=[(1,'Hay' if family==0 else 'HXy'),(2 if family==0 else 1,'c0'),
                         (ip,'d'),(j,'U0'),(padding,'p0')]
                pair=tuple(sum(num*cover_orders[key][q] for num,key in factors)-[23,29][q]
                           for q in range(2))
                assert min(pair)>=0
                found.append(pair)
        minima.append(tuple(min(row[q] for row in found) for q in range(2)))
    assert minima==[(17,14),(9,9)]

    # V-V0 is divisible by s^6 in the etale root ring. Check the full
    # exchange after this substitution, not only a selected initial term.
    exchange=sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T,1).subs(V,V0+s**6*W))
    tangent=z**3-3*V0*S**2*z+k*r*A*B*S
    cover=sp.expand(exchange.subs(base_map))
    difference=sp.expand(cover-tangent)
    terms=sp.Poly(difference,A,B,S,z).terms()
    assert all(ex[0]>=6 and ex[1]>=6 and sum(ex)>=15 for ex,c in terms)
    assert sp.diff(tangent,A)==k*r*B*S and sp.diff(tangent,B)==k*r*A*S
    assert sp.diff(tangent,S).subs({S:0,z:0})==k*r*A*B
    # Only the two projective A and B coordinate points are singular.
    assert sp.diff(tangent,S).subs({A:0,B:0})==-6*V0*S*z
    assert sp.diff(tangent,z).subs({A:0,B:0,z:0})==-3*V0*S**2
    c,d,q=sp.symbols('c d q')
    for coordinate in ('A','B'):
        substitution=({A:q,B:q*d,S:q*c,z:q*z} if coordinate=='A'
                      else {B:q,A:q*d,S:q*c,z:q*z})
        chart=sp.cancel(cover.subs(substitution,simultaneous=True)/q**3)
        principal=z**3-3*V0*c**2*z+k*r*d*c
        correction=sp.expand(chart-principal)
        assert all(ex[0]>=12 and ex[1]>=6 for ex,coefficient in sp.Poly(correction,q,d).terms())
        assert chart.subs({d:0,c:0})==z**3
        assert sp.diff(chart,d).subs({d:0,c:0})==0
        assert sp.diff(chart,c).subs({d:0,c:0})==0
        assert sp.det(sp.hessian(chart,(d,c))).subs({d:0,c:0})==-(k*r)**2
    # The ordinary blowup of a multiplicity-three hypersurface in
    # four variables has discrepancy 4-1-3=0; the two A2 families
    # also have crepant resolutions. The mu3 action on A,B has
    # exponents 1,2 and fixes S,z, so the residue volume is invariant.
    assert 4-1-3==0 and (1+2)%3==0
    allowed=[]
    for aa in range(3):
        for bb in range(3):
            for cc in range(3):
                if (aa+bb+cc)%3==0:
                    allowed.append(tuple(sorted((aa,bb,cc))))
    assert set(allowed)=={(0,0,0),(0,1,2),(1,1,1),(2,2,2)}
    return {
        'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'toric_relation':'h*n=s^3',
        'relation_to_previous_chart':'h=1/N_old, n=s^3/h; G_old=n*G/s^3 and H_old,Q_old,U_old=n^3*(H,Q,U)/s^9',
        'incidence_monomial_divisors_s_tau_n':divisors,
        'center_initial_equations':list(map(str,initial)),
        'center_values':{str(key):str(value) for key,value in center.items()},
        'center_normal_jacobian':str(center_jac),
        'finite_pole_identification':'eta=3, lambda=1/9, tau=k^2*r^2/81, V^3=1',
        'new_rational_exceptional_component':{str(key):str(value) for key,value in rational.items()},
        'new_exceptional_curve_jacobian':str(curve_jac_on_component),
        'ambient_volume':str(volume),
        'toric_dualizing_coefficient':'-s^-23*tau^-4*n^-2 times a unit',
        'cyclic_cover':'h=A^3,n=B^3,s=A*B; mu3 acts as (A,B)->(omega*A,omega^2*B)',
        'cover_numerator_orders':cover_orders,
        'final_form_coefficient_lower_bounds_A_B':minima,
        'cover_exchange_tangent_cubic':str(tangent),
        'cover_exchange_remainder':'Divisible by A^6*B^6; total ordinary degree at least 15.',
        'blowup_charts':'At both singular cubic points the remainder is divisible by q^12*d^6. The critical section d=c=0 is exact, with kernel z^3 and nonzero Hessian.',
        'resolution_argument':'Crepant cubic blowup, then the two parametric A2 resolutions; invariant forms descend through the remaining order-three SL quotients.',
        'checks':'PASS: exact binomial divisibility, unit normal Jacobian, rational exceptional component, cyclic-cover pole bounds, full exchange remainder and blowup charts',
        'scope':('The finite pole crossing and the finite E!=0 part of its new rational exceptional component are controlled. '
                 'The new component ends E=0,infinity and the other missing projective points remain. '
                 'This does not complete the global pole theorem, target Gysin calculation, or Lean certificate.')
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
    args=parser.parse_args();encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(encoded)
    print(encoded,end='')
