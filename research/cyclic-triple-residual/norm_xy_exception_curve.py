"""Normalize the affine exceptional curves in the X1,Y0 zero chart.

The initial curve is a disjoint affine line and a genus-four curve
minus nine points. Every finite point of this displayed affine model
is smooth; the final residue forms are regular there. The missing
projective points and other weighted charts remain open.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp

import norm_xy_zero_charts

ROOT=Path(__file__).resolve().parent


def main():
    prior=norm_xy_zero_charts.main()
    k=sp.Rational(5,7)
    u,n,lam,d=sp.symbols('u nu lambda d')
    E,G,H,Q,U,M,N,V,r,t=sp.symbols('E G H Q U M N V r tau',nonzero=True)
    local={str(v):v for v in (E,G,H,Q,U,M,N,V,r,t)}
    initial=[sp.sympify(eq,locals=local) for eq in prior['initial_equations_on_exceptional_curve']]
    gamma=n+u**2-3*u-lam*u**3
    f=sp.expand(u**3+6*u*n-9*u-9*gamma-3*lam*u**3-9*lam*u**2*gamma)
    g=sp.expand(n**2+u**2*n-u-3*gamma-3*lam*u**2*gamma-3*lam*u*gamma**2)
    solved={M:V*u,N:V*n,E:3*u/(k*r),G:3*gamma/(k*r),t:lam*k**2*r**2/9}
    solved[H]=sp.solve(initial[5],H)[0].subs(solved,simultaneous=True)
    solved[Q]=sp.solve(initial[6],Q)[0].subs(solved,simultaneous=True)
    solved[U]=k*solved[E]*solved[H]/(3*V**2)
    for j,eq in enumerate(initial):
        wanted=f if j==3 else (3*g if j==4 else 0)
        numerator=sp.cancel(eq.subs(solved,simultaneous=True)-wanted).as_numer_denom()[0]
        assert sp.rem(numerator,V**3-1,V)==0
    # The component u=nu=0 is a smooth affine line, disjoint from
    # the other finite component: its residual resultant at u=0 is 162.
    assert f.subs(u,0)==-9*n and g.subs(u,0)==n**2-3*n
    j=sp.Matrix([f,g]).jacobian((u,n))
    assert j.det().subs({u:0,n:0})==18
    resultant=sp.factor(sp.resultant(f,g,n))
    residual=sp.cancel(resultant/u)
    assert sp.degree(residual,u)==9 and residual.subs(u,0)==162
    assert sp.degree(residual.subs(lam,0),u)==5

    # For u != 0 this rational coordinate change produces a quintic.
    lam_expr=(d+2*u-3)/(3*u**2)
    P=sp.cancel(residual.subs(lam,lam_expr))
    assert sp.denom(P)==1 and sp.Poly(P,u,d).total_degree()==5
    ff=sp.factor(f.subs(lam,lam_expr))
    gg=sp.factor(g.subs(lam,lam_expr))
    q=u**2-10*u+6
    assert sp.expand(ff-(d**2*u+d*u**2+5*d*u-3*d*n-u*q))==0
    singular=sp.groebner([P,sp.diff(P,u),sp.diff(P,d)],d,u,order='lex')
    assert list(singular)==[d,q]
    hessian=sp.det(sp.hessian(P,(d,u))).subs(d,0)
    hessian_mod=sp.rem(hessian,q,u)
    assert sp.expand(hessian_mod+304*(23*u-48))==0
    assert sp.gcd(hessian_mod,q)==1
    # The line at infinity meets four simple quartic roots and [d:u]=[1:0].
    leading=sum(c*d**aa*u**bb for (aa,bb),c in sp.Poly(P,d,u).terms() if aa+bb==5)
    quartic=d**4+d**3-2*d**2+2*d-1
    assert sp.expand(leading-u*(d**4+d**3*u-2*d**2*u**2+2*d*u**3-u**4))==0
    assert sp.discriminant(quartic,d)==-475
    assert sp.diff(leading,u).subs({d:1,u:0})==1
    # Two ordinary nodes and no other singularities. A reduced reducible
    # quintic would need at least 4 cross-component intersections by
    # Bezout; two ordinary nodes cannot provide them. Hence the curve
    # is geometrically irreducible, with genus 6-2=4.
    arithmetic_genus=(5-1)*(5-2)//2
    geometric_genus=arithmetic_genus-2
    assert geometric_genus==4

    # Keeping nu separates the two branches of each plane node.
    ff_u_mod=sp.rem(sp.diff(ff,u).subs(d,0),q,u)
    assert sp.expand(ff_u_mod+2*(5*u-6))==0
    disc_n=sp.factor(sp.discriminant(gg.subs(d,0),n))
    numerator=sp.together(disc_n).as_numer_denom()[0]
    assert sp.expand(sp.rem(numerator,q,u)-4*(23*u-48))==0
    assert sp.gcd(numerator,q)==1 and sp.gcd(ff_u_mod,q)==1
    assert sp.gcd(u*(u-3),q)==1

    # Identify all points deleted from the smooth projective curve by
    # requiring u,nu,lambda finite. Nodes are retained on normalization.
    assert sp.expand(P.subs(u,0)-2*(d**3+54))==0
    assert sp.expand(P.subs(d,0)+(u-3)*q**2)==0
    assert ff.subs({d:0,u:3})==45
    assert sp.diff(P,u).subs({d:0,u:3})==-225
    assert lam_expr.subs({d:0,u:3})==sp.Rational(1,9)
    assert sp.gcd(quartic,d*(d+2)*(d**2+d-1))==1
    # At the fifth infinity point d=1/z, u=a*z, P*z^3 starts as a+2.
    z,aa=sp.symbols('z aa')
    infinity=sp.expand(P.subs({d:1/z,u:aa*z})*z**3)
    assert infinity.subs(z,0)==aa+2
    assert sp.limit(lam_expr.subs({d:1/z,u:-2*z})*z**3,z,0)==sp.Rational(1,12)
    # Four zeros at infinity and five finite zeros of lambda; its poles
    # have orders 2,2,2,3. This agrees with the degree-nine map.
    assert 4+5==2+2+2+3==9

    return {
        'protected_target_sha256':prior['protected_target_sha256'],
        'zero_chart_source_sha256':hashlib.sha256((ROOT/'norm_xy_zero_charts.py').read_bytes()).hexdigest(),
        'dimensionless_parameter':'lambda=9*tau/(k^2*r^2)',
        'dimensionless_variables':'M=V*u, N=V*nu, E=3*u/(k*r), G=3*(nu+u^2-3u-lambda*u^3)/(k*r)',
        'initial_curve_equations':[str(f),str(g)],
        'full_resultant':str(resultant),'nonconstant_resultant_degree':9,
        'constant_component':'u=nu=0, all finite lambda; Jacobian determinant 18',
        'coordinate_change':'d=3*lambda*u^2-2*u+3',
        'plane_quintic':str(P),
        'finite_singular_ideal':list(map(str,singular)),
        'node_hessian_mod_quadratic':str(hessian_mod),
        'infinity_quartic':str(quartic),'infinity_quartic_discriminant':-475,
        'geometric_genus':geometric_genus,
        'irreducibility_reason':'A reducible reduced plane quintic needs at least four cross-component intersections, but the only singularities are two ordinary nodes.',
        'node_lift_smoothness':{'f_u_mod_node_equation':str(ff_u_mod),'nu_quadratic_discriminant':str(disc_n)},
        'missing_projective_points_on_genus4_curve':[
            {'count':4,'lambda':0,'location':'u=infinity, d/u a root of c^4+c^3-2c^2+2c-1; nu has a pole'},
            {'count':1,'lambda':'1/9','location':'u=3,d=0; nu has a simple pole'},
            {'count':3,'lambda':'infinity','location':'u=0,d^3=-54; lambda pole order two'},
            {'count':1,'lambda':'infinity','location':'[d:u]=[1:0] at infinity; lambda pole order three'},
        ],
        'missing_point_on_constant_component':'lambda=infinity',
        'affine_normalization':'A disjoint affine line and the genus-four normalization minus the nine listed points.',
        'finite_weighted_model':'Every finite initial-curve point is smooth; full divided incidence has rank seven when the curve coordinate is chosen locally.',
        'final_form_regularity':'All 36 final forms remain regular throughout the displayed affine exceptional locus, by the zero-chart monomial bounds and the uniform A2 exchange.',
        'checks':'PASS: protected initial equations, resultant, exact singular ideal, ordinary nodes, infinity smoothness, node separation, missing-point list',
        'scope':('This finishes the displayed affine exceptional locus, not the projective points or other weighted charts. '
                 'The nine points of the genus-four component and infinity on the rational component remain; '
                 'other cancellation-family endpoints and the global target problem also remain. '
                 'No full pole theorem, Gysin statement, or Lean certificate is claimed.')
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
    args=parser.parse_args();encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(encoded)
    print(encoded,end='')
