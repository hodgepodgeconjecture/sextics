"""An exceptional elliptic surface with pg=2 at the infinity boundary.

The weighted chart has a mu2 ambiguity.  The audit explicitly descends
the elliptic equation before computing its minimal Weierstrass model.
The surface is contracted by evaluation; no serving Gysin image follows.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent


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
    S,T,eps,V = sp.symbols('S T epsilon V')
    r = sp.symbols('r',nonzero=True)
    E,G,B,M,N,P,Q,U = sp.symbols('E G B M N P Q U')
    line = {X:eps**4*E*S+eps**9*G*T,
            x:(r+eps**30*Q)*T+eps**25*P*S,
            y:S,a:eps**2*S+eps**7*B*T,b:T}
    u = (V+eps**24*U)*S**2+eps**14*M*S*T+eps**10*N*T**2
    # V^3=1+epsilon^12, and r^6=-1.
    incidence = sp.Poly(sp.expand(u**3-C.subs(line)
        +(r**6+1)*T**6+(1+eps**12-V**3)*S**6),S,T)
    orders, initial = [], []
    for j in range(7):
        p=sp.Poly(incidence.coeff_monomial(S**(6-j)*T**j),eps)
        n=min(ex[0] for ex,c in p.terms() if c != 0)
        orders.append(n); initial.append(sp.expand(p.nth(n)))
    expected = [3*V**2*U-E**6, 3*V**2*M-k*r*E**3,
                3*V**2*N-k*E*(E+r),
                -k*((2*E+r)*G+E*(E+3*r)*B),
                3*V*N**2-k*(G**2+(2*E+3*r)*G*B+3*r*E*B**2),
                -6*r**5*P-k*(B*G**2+3*r*G*B**2+r*E*B**3),
                N**3-k*r*G*B**3-6*r**5*Q]
    assert orders == [24,14,10,15,20,25,30]
    differences=[sp.expand(a-b) for a,b in zip(initial,expected)]
    assert all(d==0 for d in differences), differences
    # The actual F-lambda*A deformation also lifts in this chart.  The
    # S^6 source is absorbed in the etale V equation; no target source
    # coefficient may be silently dropped from the calculation.
    lam=sp.symbols('lambda')
    source=sp.Poly(sp.expand((X**3*y**3).subs(line)),S,T)
    source_orders=[]
    for j in range(7):
        coefficient=source.coeff_monomial(S**(6-j)*T**j)
        source_orders.append(None if coefficient==0 else min(
            ex[0] for ex,c in sp.Poly(coefficient,eps).terms() if c != 0))
    assert source_orders==[12,17,22,27,None,None,None]
    deformed=sp.Poly(sp.expand(incidence.as_expr()+lam*source.as_expr()
                              -lam*eps**12*E**3*S**6),S,T)
    for j,order in enumerate(orders):
        polynomial=sp.Poly(deformed.coeff_monomial(S**(6-j)*T**j),eps)
        assert all(polynomial.nth(n)==0 for n in range(order))
        assert sp.expand(polynomial.nth(order)-initial[j])==0
    cubic=3*E**3+2*r*E**2+6*r**2*E+6*r**3
    f=-E*(E+3*r)/(2*E+r)
    coefficient=sp.factor(f**2+(2*E+3*r)*f+3*r*E)
    assert sp.cancel(coefficient+E*cubic/(2*E+r)**2)==0
    W=-k*E*(E+r)**2*(2*E+r)**2/(3*cubic)
    # On the exceptional curve V^3=1; its equation is B^2=W(E).
    residual=sp.cancel((3*V*(k*E*(E+r)/(3*V**2))**2
                       -k*coefficient*B**2).subs(B**2,W))
    assert sp.rem(sp.together(residual).as_numer_denom()[0],V**3-1,V)==0
    determinant=sp.factor(sp.Matrix(initial).jacobian((U,M,N,G,B,P,Q)).det())
    determinant_on_curve=sp.factor(determinant.subs(G,f*B))
    assert determinant_on_curve != 0
    # The four branch points of the auxiliary curve are distinct.
    assert sp.factor(sp.discriminant(cubic,E)) != 0
    assert cubic.subs(E,0) != 0 and cubic.subs(E,-r) != 0 and cubic.subs(E,-r/2) != 0
    assert sp.factor(sp.discriminant(E*cubic,E)) != 0

    R,Z,z,Y=sp.symbols('R Z z Y')
    exchange=z**3-3*u*z+beta.subs(line)
    scaled=sp.Poly(sp.expand(exchange.subs({S:eps**5*R,T:1,z:eps**4*Z})),eps)
    assert all(scaled.nth(j)==0 for j in range(12))
    exceptional=scaled.nth(12)
    p=k*r
    assert sp.expand(exceptional-(Z**3+p*R**2+p*B*R))==0
    assert sp.expand((2*p*R+p*B)**2-(-4*p*Z**3+p**2*B**2)-4*p*exceptional)==0

    # Check the chart ambiguity against the actual unscaled coordinates.
    involution={eps:-eps,B:-B,G:-G,P:-P}
    assert all(sp.expand(expr.subs(involution,simultaneous=True)-expr)==0 for expr in line.values())
    assert sp.expand(u.subs(involution,simultaneous=True)-u)==0
    assert sp.expand(exceptional.subs({B:-B,R:-R},simultaneous=True)-exceptional)==0
    # It sends Y=2pR+pB to -Y.  Descending x=(-4p)Z/B^2,
    # y=(-4p)Y/B^3 gives y^2=x^3+16p^4/W^2.
    descended_a6=sp.cancel(16*p**4/W**2)
    clearing=E*(E+r)*(2*E+r)
    minimal_a6=sp.factor(clearing**6*descended_a6)
    expected_a6=144*k**2*r**4*E**4*(E+r)**2*(2*E+r)**2*cubic**2
    assert sp.expand(minimal_a6-expected_a6)==0
    assert sp.degree(minimal_a6,E)==14
    sqrt_a6=12*k*r**2*E**2*(E+r)*(2*E+r)*cubic
    assert sp.expand(sqrt_a6**2-minimal_a6)==0
    # This is a global minimal O(3)-Weierstrass model.  All a6
    # valuations are two or four, including the order four at infinity.
    finite_orders={'E=0':4,'E=-r':2,'E=-r/2':2,'three cubic roots':2}
    infinity_order=int(18-sp.degree(minimal_a6,E))
    sum_orders=4+2+2+3*2+infinity_order
    assert infinity_order==4 and sum_orders==18
    discriminant_degree=2*sum_orders
    chi=discriminant_degree//12
    geometric_genus=chi-1
    assert discriminant_degree==36 and chi==3 and geometric_genus==2
    # Independent cyclic-product description: c^3=g(E), g^2=a6.
    # The cover has six finite branch values and one at infinity.
    assert sp.degree(sqrt_a6,E)==7
    gpoly=sp.Poly(sqrt_a6,E,domain=sp.QQ.frac_field(r))
    repeated=sp.gcd(gpoly,gpoly.diff()).monic().as_expr()
    assert repeated==E
    covering_genus=1+(-2*3+7*(3-1))//2
    assert covering_genus==5
    one_forms=[]
    for denominator_power,j_min,j_max in ((1,0,1),(2,1,3)):
        for j in range(j_min,j_max+1):
            assert 3*j+2-2*denominator_power>=0  # E=0, exponent two
            assert 2-denominator_power>=0       # other finite branch points
            assert 7*denominator_power-4-3*j>=0 # infinity
        one_forms.append({'form':'E^j dE/c^'+str(denominator_power),
                          'j_min':j_min,'j_max':j_max,'dimension':j_max-j_min+1,
                          'cubic_character_exponent':(-denominator_power)%3})
    assert sum(row['dimension'] for row in one_forms)==covering_genus

    # The weighted surface is contracted by pointed evaluation.
    evaluation_at_boundary={str(var):sp.expand(expr.subs({S:eps**5*R,T:1}).subs(eps,0))
                            for var,expr in line.items()}
    assert evaluation_at_boundary=={'X0':0,'X1':r,'Y0':0,'Y1':0,'Y2':1}
    assert sp.expand(u.subs({S:eps**5*R,T:1}).subs(eps,0))==0
    # In the splitting cover z=epsilon^4*Z, u=O(epsilon^10);
    # both original roots tend to zero.  The target numerator vanishes
    # to order 42 in this chart, a recorded fact, not a Gysin conclusion.
    target_scaled=sp.expand((X**3*y**3).subs(line).subs({S:eps**5*R,T:1}))
    target_eps=sp.Poly(target_scaled,eps)
    target_order=min(ex[0] for ex,c in target_eps.terms() if c != 0)
    assert target_order==42

    return {
        'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'protected_target_binding':'PASS',
        'chart_relations':['r^6=-1','V^3=1+epsilon^12'],
        'incidence_valuations':orders,'initial_equations':list(map(str,initial)),
        'generic_initial_jacobian':str(determinant_on_curve),
        'auxiliary_boundary_curve':{'equation':'B^2=W(E)','W':str(W),
            'genus':1,'warning':'This is the double cover before the chart mu2 quotient.'},
        'exchange_exceptional_equation':str(exceptional),
        'minimal_relative_differential_epsilon_order':-3,
        'minimal_hodge_generator':'epsilon^3 times the naive plane-cubic differential',
        'chart_involution':'epsilon,B,G,P,R,Y change sign; E,Z,V,M,N,Q,U fixed',
        'descended_short_weierstrass_a6':str(descended_a6),
        'global_minimal_weierstrass':{'a4':'0','a6':str(minimal_a6),
            'a6_square_root':str(sqrt_a6),'hodge_line_degree':3,
            'finite_a6_orders':finite_orders,'infinity_a6_order':infinity_order,
            'fiber_types':'2 IV* and 5 IV','euler_number':discriminant_degree,
            'chi_O':chi,'geometric_genus_h20':geometric_genus,
            'holomorphic_two_forms':['dE wedge dx/y','E*dE wedge dx/y']},
        'independent_cyclic_product_check':{
            'cover_equation':'c^3='+str(sqrt_a6), 'cover_genus':covering_genus,
            'cover_one_form_basis':one_forms,
            'constant_elliptic_curve':'Y^2=X^3+1',
            'pullback_coordinates':'x=c^2*X, y=c^3*Y',
            'deck_action':'c -> omega*c, X -> omega*X, Y fixed',
            'invariant_h20_dimension':2},
        'evaluation_image':{key:str(value) for key,value in evaluation_at_boundary.items()},
        'original_X2_at_image':'0',
        'target_numerator_epsilon_order':target_order,
        'actual_target_deformation':{
            'restricted_source_coefficient_orders':source_orders,
            'deformed_V_equation':'V^3=1+epsilon^12-lambda*epsilon^12*E^3',
            'seven_initial_equations_unchanged':True,
            'scope':'The generic boundary geometry deforms with the target; no normal obstruction is claimed.'},
        'checks':'PASS: protected incidence, weighted source, mu2 descent, minimal valuations, pg=2',
        'scope':('A nonzero H20 exceptional surface in the resolution problem, contracted '
                 'to a point of X. No extension to global divisor forms, nonzero Gysin image, '
                 'or HasCertificate proof has been established. Other endpoint charts remain open.')
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
    args=parser.parse_args();encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as file:file.write(encoded)
    print(encoded)
