"""Normalize two newly inventoried boundary families on explicit open loci.

Exact protected-polynomial identities, quartic-cover smoothness, all 72
numerator bounds, and a generic genus-25 pole subtraction. No global
boundary exhaustion, target support, or Lean certificate is asserted.
"""
import hashlib
import json
from pathlib import Path

import sympy as sp

from norm_global_bad_locus import C, F as protected_F, HASH, X, x, y, a, b, S, T, beta, coeffs, k
from norm_boundary_residue_poles import section_values as old_sections
from norm_coordinate_target_residues import candidates, section_values as coordinate_sections

ROOT = Path(__file__).resolve().parent
r,s,t,E,F,G,U,M,N,v,c,e,D = sp.symbols('r s t E F G U M N v c e D')
orders = (0,2,4,6,8,10,12)


def initial_equations(line, norm):
    lm = dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    equations = coeffs(C.subs(lm,simultaneous=True)-norm**3+(v**3-1)*T**6,6)
    divided = []
    for eq,order in zip(equations,orders):
        assert sp.rem(eq,t**order,t) == 0
        divided.append(sp.Poly(eq,t).exquo(sp.Poly(t**order,t)).as_expr())
    return sp.Matrix(divided), lm


def center_values(initial, solution):
    return [sp.factor(expr.subs(solution,simultaneous=True)) for expr in initial]


def curve_zero(expr):
    num = sp.cancel(expr).as_numer_denom()[0]
    return sp.expand(sp.rem(num,r**6+s**6+1,r)) == 0


def valuation(expr):
    pp = sp.Poly(sp.expand(expr),t)
    assert not pp.is_zero
    return min(ex[0] for ex,co in pp.terms() if co)


def numerator_bounds(line, uc, canonical):
    old = old_sections(line,uc)
    old_orders = {key:valuation(value) for key,value in old.items()}
    rows = []
    for family in (0,1):
        for i in range(6):
            for j in range(3):
                ip = 6 if (i,j)==(0,0) else i
                factors = {'Hay' if family==0 else 'HXy':1,
                           'c0':2 if family==0 else 1,'d':ip,'U0':j,
                           'p0':(10 if family==0 else 11)-ip-2*j}
                order = sum(power*old_orders[key] for key,power in factors.items())
                rows.append({'family':'old_'+str(family),'label':f'{i}_{j}',
                             'numerator_order_lower_bound':order,'form_order_lower_bound':order+canonical})
    pl = lambda i,j:sp.expand(line[i][0]*line[j][1]-line[i][1]*line[j][0])
    kk = {'a':pl(0,2),'e':pl(0,4),'b':pl(1,4),'Uyy':old['U2'],'p0':old['p0']}
    ko = {key:valuation(value) for key,value in kk.items()}
    for i in range(6):
        for j in range(3):
            order = ko['a']+3*ko['e']+i*ko['b']+j*ko['Uyy']+(10-i-2*j)*ko['p0']
            rows.append({'family':'K3','label':f'{i}_{j}',
                         'numerator_order_lower_bound':order,'form_order_lower_bound':order+canonical})
    cc = coordinate_sections(line,uc)
    co = {key:valuation(value) for key,value in cc.items()}
    for row in candidates():
        order = sum(power*co[key] for key,power in row['factors'].items())
        rows.append({'family':'coordinate','label':row['label'],
                     'numerator_order_lower_bound':order,'form_order_lower_bound':order+canonical})
    assert len(rows)==72
    return {'canonical_order':canonical,'old_generator_orders':old_orders,
            'K3_generator_orders':ko,'coordinate_generator_orders':co,
            'rows':rows,'minima':{family:min(row['form_order_lower_bound'] for row in rows
                               if row['family']==family) for family in ('old_0','old_1','K3','coordinate')}}


def genus10():
    line = [(t,t**3*E),(r,t**2*F),(0,1),(s,t**2*G),(1,0)]
    uc = (t**8*U,t**10*M,v+t**12*N)
    norm = uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    divided,lm = initial_equations(line,norm)
    initial = divided.subs(t,0)
    expected = sp.Matrix([
        r**6+s**6+1,
        6*r**5*F+6*s**5*G+k*s,
        15*r**4*F**2+15*s**4*G**2+k*G+2*k*s*E,
        20*r**3*F**3+20*s**3*G**3+k*(s*E**2+2*E*G),
        15*r**2*F**4+15*s**2*G**4+k*G*E**2-3*v**2*U,
        6*r*F**5+6*s*G**5-3*v**2*M,
        F**6+G**6-3*v**2*N])
    assert sp.simplify(initial-expected)==sp.zeros(7,1)
    F0=-(6*s**5*G+k*s)/(6*r**5)
    E0=sp.factor(-(15*r**4*F0**2+15*s**4*G**2+k*G)/(2*k*s))
    Praw=sp.factor(initial[3].subs({F:F0,E:E0},simultaneous=True))
    z,V=sp.symbols('z V')
    P=97200*z**4+(21600-8640*V)*z**3-(3456*V**2+3672*V+1296)*z**2+(360*V-720*V**2)*z-85*V**2
    assert curve_zero(Praw.subs(G,k*z/s**4)-k**3*P.subs(V,s**6)/(1728*s**9*r**12))
    disc_factor=23104*V**4-28576*V**3+229609*V**2-15338*V+1053
    assert sp.factor(sp.discriminant(P,z)) == -481469424205824000*V**2*(V+1)**4*disc_factor
    assert sp.discriminant(disc_factor,V)==753495391322522132179652669440
    assert disc_factor.subs(V,0)!=0 and disc_factor.subs(V,-1)!=0
    repeated_root=(sp.Rational(340784,39108135)*V**3+sp.Rational(48944,39108135)*V**2
                   -sp.Rational(873827,52144180)*V+sp.Rational(1675683,52144180))
    for poly in (P,sp.diff(P,z)):
        assert sp.rem(poly.subs(z,repeated_root),disc_factor,V)==0
    for poly in (sp.diff(P,z,2),sp.diff(P,V)):
        remainder=sp.rem(poly.subs(z,repeated_root),disc_factor,V)
        assert sp.gcd(remainder,disc_factor)==1
    # Thus every ramification point over r*s!=0 is smooth on the boundary
    # cover: P_z can vanish, but P_V is a unit. No artificial endpoint there.
    cover = {'quartic':str(P),'V':'s**6','z':'G*s**4/k',
             'discriminant_factor':str(disc_factor),
             'discriminant_of_factor':str(sp.discriminant(disc_factor,V)),
             'double_root_mod_factor':str(repeated_root),
             'simple_ramification_points_over_fermat_curve':144}

    # All weighted exceptional points occur in this t=X_S chart.
    d0,gg,ee=sp.symbols('d0 gg ee')
    ff=-(6*s**5*gg+k*s*d0**2)/(6*r**5)
    Q4=15*r**4*ff**2+15*s**4*gg**2+k*d0**2*gg+2*k*s*d0*ee
    Q6=20*r**3*ff**3+20*s**3*gg**3+k*(s*ee**2+2*d0*ee*gg)
    assert curve_zero(Q4.subs(d0,0)+15*s**4/r**6*gg**2)
    assert sp.expand(Q6.subs({d0:0,gg:0})-k*s*ee**2)==0

    # Full ambient determinant and full divided normal Jacobian.
    ambient=[aa for j in (0,1,3) for aa in line[j]]+list(uc)
    coordinates=(t,E,r,F,s,G,U,M,N)
    volume=sp.factor(sp.Matrix(ambient).jacobian(coordinates).det())
    assert volume==t**37
    variables=(r,F,E,G,U,M,N)
    jac=sp.factor(initial.jacobian(variables).det())
    jac_restricted=sp.factor(jac.subs({F:F0,E:E0},simultaneous=True))
    assert sp.factor(jac_restricted+1944*k*s*r**10*v**6*sp.diff(Praw,G))==0
    canonical=37-sum(orders)
    assert canonical==-5
    poles=numerator_bounds(line,uc,canonical)
    assert min(row['form_order_lower_bound'] for row in poles['rows'])>=0
    assert poles['minima']=={'old_0':9,'old_1':8,'K3':5,'coordinate':2}

    # The limiting cubic is smooth for r*s*v!=0: its S derivative forces
    # S*T=0 at a singular point, and each case contradicts another partial.
    zz=sp.Symbol('z')
    exchange=sp.expand(zz**3-3*v*T**2*zz+k*r*s*S**2*T)
    assert sp.diff(exchange,S)==2*k*r*s*S*T
    assert sp.diff(exchange,T).subs({T:0,S:1})==k*r*s
    assert sp.diff(exchange,zz).subs({S:0,T:1,zz:0})==-3*v
    return {'scope':'All finite boundary-cover points over r*s!=0, including simple ramification; three norm-root copies. Coordinate endpoints excluded.',
        'line':[[str(value) for value in pair] for pair in line],
        'norm_coefficients':list(map(str,uc)),
        'division_orders':orders,'initial_equations':list(map(str,initial)),
        'F_solution':str(F0),'E_solution':str(E0),'cover':cover,
        'ambient_jacobian':str(volume),'normal_jacobian_factor':'-1944*k*s*r**10*v**6*d(Praw)/dG',
        'exchange_cubic':str(exchange),'exchange_geometry':'Smooth quadratic twist of j=1728 elliptic curve throughout r*s!=0.',
        'pole_audit':poles,'remaining_base_points':{'r_zero':6,'s_zero':6,'b_zero_at_infinity':6}}


def genus25():
    line=[(1,0),(-e**2+t**2*D,-2*e*t**3*G+t**4*F),(0,1),(c,t**2*G),(e,t**3*G)]
    uc=(t**8*U,t**10*M,v+t**12*N)
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    divided,lm=initial_equations(line,norm)
    initial=divided.subs(t,0)
    next_coefficient=divided.diff(t).subs(t,0)
    H=c**6-k*c**3*e**3+e**12+e**6+1
    B=sp.diff(H,c)
    K0=11*c**3-k*e**3
    G0=-k*c/K0
    D0=(-6*c**4/k+3*c*e**3)*G0
    F0=-9*c**3/k*G0**2
    U0=(15*c**2*G0**4+k*G0**3)/(3*v**2)
    M0=2*c*G0**5/v**2
    N0=G0**6/(3*v**2)
    sol={D:D0,F:F0,G:G0,U:U0,M:M0,N:N0}
    assert initial[0]==H
    assert all(sp.expand(value-expected)==0 for value,expected in zip(center_values(initial,sol),[H,0,0,0,0,0,0]))
    variables=(c,D,F,G,U,M,N)
    J=initial.jacobian(variables)
    jac=sp.factor(J.det().subs(sol,simultaneous=True))
    assert sp.factor(jac-27*k**3*c**3*v**6*B*G0)==0
    jac_complement=sp.factor(initial.jacobian((e,D,F,G,U,M,N)).det().subs(sol,simultaneous=True))
    assert sp.factor(jac_complement-27*k**3*c**3*v**6*sp.diff(H,e)*G0)==0
    ambient=[aa for j in (1,3,4) for aa in line[j]]+list(uc)
    coordinates=(t,D,F,c,G,e,U,M,N)
    volume=sp.factor(sp.Matrix(ambient).jacobian(coordinates).det())
    # Ordering the free variables as (t,e) introduces only one constant sign.
    assert volume in (G*t**40,-G*t**40)
    canonical=40-sum(orders)
    assert canonical==-2
    poles=numerator_bounds(line,uc,canonical)
    assert poles['minima']=={'old_0':12,'old_1':10,'K3':7,'coordinate':-2}
    pole_labels=[row['label'] for row in poles['rows'] if row['form_order_lower_bound']<0]
    assert pole_labels==['even_UXX_4','odd_f_0']
    base_sections={key:sp.sympify(value).subs(t,0) for key,value in coordinate_sections(line,uc).items()}
    leading_numerators={}
    for row in candidates():
        if row['label'] in pole_labels:
            value=sp.expand(sp.prod(base_sections[key]**power for key,power in row['factors'].items()))
            leading_numerators[row['label']]=sp.rem(value,v**3-1,v)
    assert leading_numerators=={'even_UXX_4':e**10,'odd_f_0':-c*e**5}

    # Exact first jet: c_1=0, and G_1/G_0 equals the logarithmic Jacobian
    # derivative. Hence G(t)/J(t) has no t coefficient: the double pole's
    # prospective dt/t term cancels identically, not just numerically.
    assert next_coefficient[0]==0
    small=sp.Matrix(initial[1:4])
    small_next=sp.Matrix(next_coefficient[1:4])
    JJ=small.jacobian((D,F,G))
    center={D:D0,F:F0,G:G0}
    JJ0=JJ.subs(center,simultaneous=True)
    jets=[sp.factor(value) for value in JJ0.inv()*(-small_next.subs(center,simultaneous=True))]
    derivative=small_next.jacobian((D,F,G))+sum(
        (JJ.diff(var)*jet for var,jet in zip((D,F,G),jets)),sp.zeros(3))
    trace=sp.factor(sp.trace(JJ0.inv()*derivative.subs(center,simultaneous=True)))
    assert sp.factor(trace-jets[2]/G0)==0
    rho0=-1/(27*k**3*c**3*v**6*B) # sign may change with volume orientation
    # All original line/norm coordinates have zero first t jet, since c_1=0.
    for value in [aa for pair in line for aa in pair]+list(uc):
        assert sp.diff(sp.sympify(value),t).subs(t,0)==0
    # Every polynomial numerator and the exchange coefficients consequently
    # have no linear t term. The note constructs a rational pole subtraction
    # -f0/t de wedge dS; checking its derivative uses c_t,z_t=O(t).

    zz=sp.Symbol('z')
    A=k*(1+c*e);BB=k*c*e**2
    exchange=zz**3-3*v*T**2*zz+A*S**3-BB*S**2*T
    assert sp.expand(exchange-(zz**3-3*v*T**2*zz+beta.subs({X:S,x:-e**2*S,y:T,a:c*S,b:e*S},simultaneous=True)))==0
    # The protected x*y*a term is S^2*T, not S*T^2. Re-extracting it
    # directly is essential: the latter would give a different fiber test.
    # At a singular point S!=0; the gradient solves T=3A/(2B),
    # z=-B^2/(9vA), and the residual condition is 729A^4=4B^6.
    aa,bb=sp.symbols('aa bb')
    cubic=zz**3-3*v*T**2*zz+aa-bb*T
    point={T:3*aa/(2*bb),zz:-bb**2/(9*v*aa)}
    gradient_z=sp.factor(sp.diff(cubic,zz).subs(point,simultaneous=True))
    assert sp.factor(gradient_z-(4*bb**6-729*aa**4*v**3)/(108*aa**2*bb**2*v**2))==0
    hessian=sp.hessian(cubic,(zz,T)).det()
    assert sp.expand(hessian+36*v*(zz**2+v*T**2))==0
    # On the singularity condition the Hessian is -72v^2*T^2, a unit.
    # A=0 or B=0 individually is smooth; they cannot vanish together.
    V,m=sp.symbols('V m')
    L=sp.Rational(729,4)/k**2
    Q=m**6-k*m**3*V+V**3+V**2+V
    assert sp.expand(H*e**6-Q.subs({m:c*e,V:e**6},simultaneous=True))==0
    PD=m**24-k*L*m**15*(1+m)**4+L**3*(1+m)**12+L**2*m**6*(1+m)**8+L*m**12*(1+m)**4
    assert sp.degree(PD,m)==24 and sp.gcd(PD,sp.diff(PD,m))==1
    assert PD.subs(m,0)!=0 and PD.subs(m,-1)!=0
    V0=L*(1+m)**4/m**6
    assert sp.factor(Q.subs(V,V0)*m**18-PD)==0
    assert sp.gcd(PD,11*m**9-k*L*(1+m)**4)==1
    # K0=0 is a separate genuine degeneration of the cusp normalization.
    PK=V**2+(1-10*k**2/121)*V+1
    assert sp.discriminant(PK,V)!=0
    assert sp.expand(H.subs(c**6,k**2*e**6/121).subs(c**3,k*e**3/11)-PK.subs(V,e**6))==0

    # At each simple K0 zero, the parameter-dependent Morse lemma turns
    # the unweighted reduced norm equation into hhat^2+delta*g^3=0.
    # Its normalization is t^2+delta*g=0, an A1 surface singularity.
    partial_center={D:(-6*c**4/k+3*c*e**3)*G,F:-9*c**3/k*G**2}
    assert sp.factor(initial[3].subs(partial_center,simultaneous=True)-k*c*G**2-K0*G**3)==0
    crossing=sp.diff(H,c)*sp.diff(K0,e)-sp.diff(H,e)*sp.diff(K0,c)
    crossing_on_K=sp.rem(crossing,K0,c)
    expected_crossing=-198*c**2*e**5*(2*e**6+1-10*k**2/121)
    assert sp.rem(sp.expand(crossing_on_K-expected_crossing),K0,c)==0
    assert sp.gcd(PK,sp.diff(PK,V))==1
    delta,gg,hh,tt=sp.symbols('delta gg hh tt')
    assert sp.expand((hh**2+delta*gg**3).subs(hh,gg*tt)-gg**2*(tt**2+delta*gg))==0
    assert sp.hessian(tt**2+delta*gg,(tt,delta,gg)).det()!=0

    # Compact intrinsic exchange surface: C in P(2,1,1), U=O(-2)+O.
    # K_C=O(8), L=O(2), so K_surface=pullback O(10), giving pg=36.
    # The 144 simple zeros of the discriminant are ordinary nodal fibers;
    # at infinity the coefficient B is nonzero while A=0, hence smooth.
    monomials=[(i,j) for i in range(6) for j in range(11-2*i)]
    assert len(monomials)==36
    group_report=json.loads((ROOT/'norm-coordinate-line-boundary.json').read_text())
    assert group_report['protected_target_sha256']==HASH
    group=group_report['characters']['G18_projective_diagonal_weights']
    assert len(group)==18
    target=[]
    characters=[]
    for i,j in monomials:
        for vpower in range(3):
            signature=[];desired=[]
            for gx,gxx,gw,gy,ga,gb in group:
                assert gb==0 and (3*ga)%6==0
                # Verify the complete affine boundary and exchange equations
                # transform by the claimed characters for every group element.
                local_weights=(ga-gx,-gx,2*gw-2*gy,gx-gy,gw-gy)
                affine=exchange.subs(T,1)
                assert all(sum(a*b for a,b in zip(ex,local_weights))%6==(3*gw-3*gy)%6
                           for ex,co in sp.Poly(affine,c,e,v,S,zz).terms())
                assert all((ex[0]*(ga-gx)-ex[1]*gx)%6==0
                           for ex,co in sp.Poly(H,c,e).terms())
                # de/H_c: ga-2gx; d(S/T)/G_z: gx+gy-2gw.
                weight=i*(ga-gx)-j*gx+vpower*(2*gw-2*gy)+ga-gx+gy-2*gw
                signature.append(weight%6)
                desired.append((3*gx+3*gy+gx+gxx+gw+gy+ga+gb)%6)
            characters.append({'c_power':i,'e_power':j,'v_power':vpower,'signature':signature})
            if signature==desired:
                target.append((i,j,vpower))
    assert target==[(0,5,0),(1,0,0),(1,6,0),(2,1,0),(3,2,0)]
    return {'scope':'The cusp normalization over c*(11*c**3-k*e**3)!=0; formulas use H_c!=0 as a parameter chart, with H_e as the complementary chart. Infinity and degeneration points excluded.',
        'line':[[str(value) for value in pair] for pair in line],
        'norm_coefficients':list(map(str,uc)),
        'division_orders':orders,'initial_equations':list(map(str,initial)),
        'next_equations':list(map(str,next_coefficient)),
        'center_solution':{str(key):str(sp.factor(value)) for key,value in sol.items()},
        'ambient_jacobian':str(volume),'normal_jacobian':str(jac),
        'birational_parameter':'t = (T coefficient of b)/(T coefficient of a)',
        'number_of_normalization_branches_at_generic_point':1,
        'first_jet_D_F_G':list(map(str,jets)),
        'log_jacobian_first_jet':str(trace),'G_log_first_jet':str(sp.factor(jets[2]/G0)),
        'canonical_leading_density_up_to_sign':str(rho0),
        'logarithmic_coefficient':'0 for all 72 sections',
        'two_double_pole_numerators':{key:str(value) for key,value in leading_numerators.items()},
        'pole_subtraction':'For each of the two forms take beta=-rho0*N0/(3*(z**2-v)*t) de wedge dS on T=1. Then alpha-d beta is generically regular along t=0.',
        'pole_audit':poles,
        'exchange_cubic':str(exchange),'singular_fiber_tests':{
            'criterion':'729*A**4-4*B**6=0, A=k*(1+c*e), B=k*c*e**2',
            'nodal_fiber_count':144,'parameter_polynomial':str(PD),'m':'c*e','V':'e**6',
            'all_simple_on_base':True,'total_surface_smooth_at_these_fibers':True},
        'compact_surface':{'canonical_bundle':'pullback O_C(10)', 'geometric_genus_each_norm_copy':36,
            'number_of_norm_copies':3,'all_copies_H20_dimension':108,
            'target_character_dimension_all_copies':5,'target_basis_c_e_v_powers':target,
            'character_table':characters,
            'caution':'Intrinsic boundary H20, not a nonzero extension to the resolved threefold or a positive target cylinder.'},
        'closed_cusp_degenerations':{'count_per_norm_copy':36,
            'norm_surface_model':'hhat**2+delta*g**3=0',
            'normalization':'t**2+delta*g=0 (A1)',
            'exceptional_surface':'P1 times the smooth limiting elliptic curve',
            'exceptional_surface_geometric_genus':0,
            'scope':'Formal/analytic normal-form argument in the note, supported by exact transversality and smooth-fiber checks; not Lean.'},
        'remaining_base_points':{'c_zero':12,'infinity':6},
        'K0_parameter_polynomial':str(PK)}


def main():
    ten=genus10();twentyfive=genus25()
    # Fixed diagonal symmetry, including target weight. The local conclusions
    # above hold for all characters and need no target-H20 dimension guess.
    weights=(2,4,2,4,4,0)
    variables=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    assert all(sum(i*w for i,w in zip(ex,weights))%6==0
               for ex,co in sp.Poly(protected_F,*variables).terms())
    target_weight=(3*weights[0]+3*weights[3]+sum(weights))%6
    assert target_weight==4
    result={'protected_target_sha256':HASH,
        'status':'PASS: exact normalization charts, ramification audit, all 72 numerator bounds, cusp residue cancellation, and finite exchange-fiber tests. Not a global target proof or Lean verification.',
        'genus10_rank5':ten,'genus25_rank6':twentyfive,
        'gamma':{'weights':weights,'protected_A_Omega_weight':target_weight,
            'genus10_weights':{'t':2,'r':4,'s':4,'E':4,'F':2,'G':2,'v':2,'quartic_z':0},
            'genus25_weights':{'t':2,'c':2,'e':4,'D':4,'F':4,'G':2,'v':2}},
        'shared_boundary':'The six genus-25 infinity points map to (X,x,y,a,b)=(0,-S,T,c*S,0), c**6+1=0: precisely the b=0 endpoints of the genus-10 rank-five family.',
        'limits':['Coordinate endpoints are not resolved; the 36 simple cusp degenerations are accounted for by the A1/product argument.',
                  'Other genus-ten families and all other global bad-locus components still require audit.',
                  'No new positive supported class or cylinder is constructed.',
                  'The old 23-dimensional residue block remains conditional on full global coverage.'],
        'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (ROOT/'norm-new-family-normalizations.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'])

if __name__=='__main__':
    main()
