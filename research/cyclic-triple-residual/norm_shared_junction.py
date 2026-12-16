"""Three exact charts at the six shared genus-ten/genus-25 junctions.

This is a partial junction resolution, not global boundary exhaustion or
HasCertificate. Two repeated initial components are audited separately.
"""
import hashlib
import json
from pathlib import Path

import sympy as sp

from norm_global_bad_locus import C, beta, HASH, X, x, y, a, b, S, T, coeffs, k
from norm_new_family_normalizations import numerator_bounds

ROOT=Path(__file__).resolve().parent
t,p,q,r,h,d,U,M,N,v=sp.symbols('t p q r h d U M N v')


def rreduce(expression):
    num,den=sp.cancel(expression).as_numer_denom()
    return sp.factor(sp.rem(num,r**6+1,r)/den)


def build(name,weights,orders):
    wp,wq,wh,wb,wd,wu,wm,wn=weights
    line=[(t**wp*p,t**wq*q),(1,0),(0,1),(r,t**wh*h),(t**wb,t**wd*d)]
    uc=(t**wu*U,t**wm*M,v+t**wn*N)
    lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    norm=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    equations=coeffs(C.subs(lm,simultaneous=True)-norm**3+(v**3-1)*T**6,6)
    divided=[]
    for eq,order in zip(equations,orders):
        assert sp.rem(eq,t**order,t)==0
        divided.append(sp.Poly(eq,t).exquo(sp.Poly(t**order,t)).as_expr())
    initial=sp.Matrix(divided).subs(t,0)
    ambient=[value for j in (0,3,4) for value in line[j]]+list(uc)
    volume=sp.factor(sp.Matrix(ambient).jacobian((t,p,q,r,h,d,U,M,N)).det())
    exponent=sum((wp,wq,wh,wd,wu,wm,wn))+wb-1
    assert volume in (wb*t**exponent,-wb*t**exponent)
    canonical=exponent-sum(orders)
    # These are lower bounds on every chart's smooth normalized open locus.
    poles=numerator_bounds(line,uc,canonical)
    assert min(row['form_order_lower_bound'] for row in poles['rows'])>=0
    report={'name':name,'line':[[str(value) for value in pair] for pair in line],
        'norm_coefficients':list(map(str,uc)),'division_orders':orders,
        'initial_equations':list(map(str,initial)),'ambient_determinant':str(volume),
        'canonical_order':canonical,'pole_audit':poles}
    return initial,report


def main():
    first,report1=build('first',(2,5,6,1,4,15,18,24),(0,6,9,12,15,18,24))
    pax,reportp=build('p_axis',(2,8,6,1,7,24,30,36),(0,6,12,18,24,30,36))
    dax,reportd=build('d_axis',(7,16,15,2,8,36,42,48),(0,15,24,30,36,42,48))
    assert [row['canonical_order'] for row in (report1,reportp,reportd)]==[-10,-13,-22]
    assert report1['pole_audit']['minima']=={'old_0':20,'old_1':19,'K3':20,'coordinate':8}
    assert reportp['pole_audit']['minima']=={'old_0':35,'old_1':31,'K3':26,'coordinate':5}
    assert reportd['pole_audit']['minima']=={'old_0':44,'old_1':45,'K3':50,'coordinate':29}

    # Reduced support of the first exceptional locus consists of two axes
    # and a rational component. Both axes are repeated in the initial scheme.
    AA=r**2*q*d+(3*p**2+2*p)*q+2*p**2*d
    BB=(3*p+1)*q**2+4*p*q*d+p**2*d**2
    assert sp.expand(first[2]-k*r*AA)==0
    assert sp.expand(first[3]-k*r*BB)==0
    lam=sp.Symbol('lam')
    pp=1-lam**2/12
    dd=pp*(lam-3*pp+2)/r**2
    qq=-2*pp*dd/(lam+4)
    center={p:pp,d:dd,q:qq}
    assert sp.factor(AA.subs(center,simultaneous=True))==0
    assert sp.factor(BB.subs(center,simultaneous=True))==0
    denominator=r**2*d+p*(3*p+2)
    elimination=sp.factor(BB.subs(q,-2*p**2*d/denominator))
    conic=(r**2*d+p*(3*p-2))**2-12*p**2*(1-p)
    assert sp.factor(elimination-p**2*d**2*conic/denominator**2)==0
    assert sp.Matrix([AA,BB]).jacobian((p,q,d)).subs({q:0,d:0}).rank()==1
    assert sp.Matrix([AA,BB]).jacobian((p,q,d)).subs({p:0,q:0}).rank()==1
    # The complementary weighted plane b_S=0 contains four support points,
    # not another generic exceptional component. Its charts are still needed.
    Ainf=q*(r**2*d+3*p**2)
    Binf=p*(3*q**2+p*d**2)
    assert sp.expand(Binf.subs(d,-3*p**2/r**2)-3*p*(q**2+3*p**5/r**4))==0

    report1.update({'residual_equations':[str(AA),str(BB)],
        'rational_component_parameterization':{str(key):str(sp.factor(value)) for key,value in center.items()},
        'axes':'q=d=0 and p=q=0; both repeated, not yet normalized by this first chart',
        'rational_component_missing_parameters':['lam=+/-sqrt(12): common origin',
            'lam=-2+/-2sqrt(2): intersections with p-axis','lam=-4 and infinity: outside first affine chart'],
        'other_weighted_charts':{'residual_equations':[str(Ainf),str(Binf)],
            'support_points':['p-axis','q-axis','d-axis','d=-3p^2/r^2, q^2=-3p^5/r^4 with p nonzero'],
            'scope':'Four weighted-projective support points, with quotient structure still to audit; no extra generic component.'}})

    # Normalize the p-axis component: its compact exceptional curve is elliptic.
    h0=-k*p**2*(p+1)/(6*r**4)
    q0=sp.factor(sp.solve(pax[2],q)[0].subs(h,h0))
    residual=rreduce(pax[3].subs({h:h0,q:q0},simultaneous=True))
    delta=sp.Symbol('delta')
    Q=21168*(9*p**2-8)*delta**2+15120*p**2*(p+1)**2*delta-25*p**4*(p+1)**3*(117*p**2+156*p+61)
    reduced=sp.factor(rreduce(residual.subs(d,r*delta)))
    ratio=sp.factor(reduced/Q)
    assert not ratio.has(delta)
    assert ratio!=0
    disc=sp.factor(sp.discriminant(Q,delta))
    assert disc==2116800*p**4*(p+1)**3*(3*p+2)**2*(117*p**2-95)
    Acoef=21168*(9*p**2-8)
    Bcoef=15120*p**2*(p+1)**2
    # W=(2A delta+B)/(840 sqrt(3) p^2(p+1)(3p+2)).
    assert sp.rem((2*Acoef*delta+Bcoef)**2-disc,Q,delta)==0
    cubic=(p+1)*(117*p**2-95)
    assert sp.discriminant(cubic,p)!=0
    # The initial normal determinant is a unit times the two residual minors.
    variables=(r,h,q,d,U,M,N)
    jac=sp.factor(pax.jacobian(variables).det())
    core=sp.Matrix(pax[2:4]).jacobian((q,d)).det()
    assert sp.factor(jac+972*r**10*v**6*core)==0

    # p=-2/3 is only a bad projection in (p,delta), not an extra singularity.
    alternate_d=sp.solve(pax[2],d)[0]
    alternate=sp.factor(pax[3].subs(d,alternate_d).subs(h,h0).subs(p,-sp.Rational(2,3)))
    alt_num=sp.cancel(rreduce(alternate)).as_numer_denom()[0]
    alt_disc=rreduce(sp.discriminant(alt_num,q))
    assert alt_disc!=0 and len(sp.Poly(alt_disc,r).terms())==1

    # The genus-25 infinity attachment is p=-1,q=d=h=U=M=N=0.
    # This is an exact family for all t, not just an initial fiber.
    lm={X:-t**2*S,x:S,y:T,a:r*S,b:t*S}
    base_relation=r**6+1+t**6+t**12-k*r**3*t**3
    assert sp.expand(C.subs(lm,simultaneous=True)-T**6-base_relation*S**6)==0
    g=sp.Symbol('g')
    cusp=sp.Poly(sp.expand(Q.subs(p,g-1)),g,delta)
    quadratic=sum(co*g**ex[0]*delta**ex[1] for ex,co in cusp.terms() if sum(ex)==2)
    assert quadratic==21168*delta**2
    assert cusp.coeff_monomial(g**3)==-550
    # Together with the previous generic genus-25 cusp type, these units
    # give a uniform ordinary cusp and a smooth normalization at t=0.
    # The explanation makes that parameter-dependent inference explicit.
    reportp.update({'h_solution':str(h0),'q_solution':str(q0),
        'quadratic_cover':str(Q),'delta':'d/r','residual_factor':str(ratio),
        'discriminant':str(disc),'normalized_elliptic_curve':'W**2=(p+1)*(117*p**2-95)',
        'generic_normal_jacobian':'-972*r**10*v**6 times det(d(C2,C3)/d(q,d))',
        'bad_projection_p_minus_two_thirds_discriminant':str(alt_disc),
        'genus25_attachment':{'exact_base_relation':str(base_relation),
            'quadratic':str(quadratic),'pure_cubic':-550,
            'conclusion':'Uniform ordinary cusp; its normalization is smooth and the limiting exchange cubic is smooth. This uses the written parameter-dependent argument.'},
        'unresolved':'p=0; p=infinity; points at delta=infinity over 9p^2=8; remaining weighted-chart intersections.'})

    # The d-axis double cover has a free deck action generically; quotient
    # identifies signs and gives a rational exceptional curve.
    p_relation=p**2+28*d/r
    solutions={h:-k*d*p/(6*r**2),q:35*d/r**3,
               U:5*d**4/v**2,M:2*d**5/v**2,N:d**6/(3*v**2)}
    for eq in dax[1:]:
        num=sp.cancel(eq.subs(solutions,simultaneous=True)).as_numer_denom()[0]
        assert sp.rem(sp.rem(num,p_relation,p),r**6+1,r)==0
    # A nonzero normal determinant after solving, over d!=0.
    jd=sp.factor(dax.jacobian((r,h,q,p,U,M,N)).det())
    jd=sp.factor(jd.subs(solutions,simultaneous=True))
    assert jd!=0 and len(sp.Poly(jd,r,d,p,v).terms())==1
    reportd.update({'normal_solution':{str(key):str(value) for key,value in solutions.items()},
        'relation':str(p_relation),'normal_jacobian':str(jd),
        'deck_action':'(t,p,h)->(-t,-p,-h), others fixed; original line and norm coefficients fixed.',
        'quotient_exceptional_curve':'P1; product with the fixed elliptic fiber has pg=0.',
        'unresolved':'d=0 and infinity, including their attachments to the other components.'})

    zz=sp.Symbol('z')
    exchange=zz**3-3*v*T**2*zz+k*r*S**2*T
    assert sp.expand(beta.subs({X:0,x:S,y:T,a:r*S,b:0},simultaneous=True)-k*r*S**2*T)==0
    assert sp.diff(exchange,S)==2*k*r*S*T
    assert sp.diff(exchange,T).subs({S:1,T:0})==k*r
    assert sp.diff(exchange,zz).subs({S:0,T:1,zz:0})==-3*v

    # H20 of the elliptic-curve times elliptic-fiber components; include the
    # action on both the component labels and the fiber differential.
    previous=json.loads((ROOT/'norm-coordinate-line-boundary.json').read_text())
    assert previous['protected_target_sha256']==HASH
    group=previous['characters']['G18_projective_diagonal_weights']
    target=[];rows=[]
    for i in range(6):
        for j in range(3):
            sig=[];desired=[]
            for gx,gxx,gw,gy,ga,gb in group:
                assert gb==0
                assert (gx+gxx)%6==0 # p invariant
                assert (-gy+8*gxx-ga)%6==0 # delta invariant
                weight=i*(ga-gxx)+j*(2*gw-2*gy)+gxx+gy-2*gw
                sig.append(weight%6)
                desired.append((3*gx+3*gy+sum((gx,gxx,gw,gy,ga,gb)))%6)
            rows.append({'r_power':i,'v_power':j,'character':sig})
            if sig==desired:target.append([i,j])
    assert target==[[1,0],[3,0],[5,0]]
    result={'protected_target_sha256':HASH,
        'status':'PASS: three full incidence charts, exceptional-curve equations, all 72 numerator bounds, cusp attachment, and target characters. The shared junction is NOT completely resolved.',
        'charts':[report1,reportp,reportd],
        'fixed_exchange_fiber':str(exchange),
        'elliptic_exceptional_surfaces':{'number':18,'geometric_genus_each':1,
            'birational_model':'E1 times E0; E1: W^2=(p+1)(117p^2-95), E0: z^3-3vT^2z+krS^2T=0.',
            'target_character_dimension':3,'target_basis_r_v_powers':target,'character_table':rows,
            'caution':'Intrinsic vertical boundary H20; no extension to the threefold or positive cylinder is proved.'},
        'limitations':['Other weighted charts and component intersections remain unresolved.',
            'The two rational components have pg=0, but singular attachment points may still introduce further surfaces.',
            'Regularity here adds no residue rows to the old block; it is not a global exactness theorem.',
            'No Lean certificate or positive supported target class has been constructed.'],
        'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (ROOT/'norm-shared-junction.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'])

if __name__=='__main__':
    main()
