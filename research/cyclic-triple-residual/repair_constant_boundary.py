"""Resolve the constant-cubic boundary for the fixed-xi, fixed-Delta repair curve.
Exact identities and coprimality checks supporting the accompanying local proof.
No global primitive or HasCertificate is asserted.
"""
import json
from pathlib import Path
import sympy as s
from finite_boundary import constant_cubic_family
ROOT=Path(__file__).resolve().parent
base=constant_cubic_family()  # Includes protected target and actual source checks.
v,t,K,rho,xi,w=s.symbols('v t K rho xi w',nonzero=True)
k=s.Rational(5,7);d=k*k-4;u=v/7
W1=3*d/u;W2=s.factor((15*d-W1*W1)/(2*u));W3=s.factor((20*d-2*W1*W2)/(2*u))
Z=[(u-k)/2,(W1-3*k)/2,(W2-3*k)/2,(W3-k)/2]
f=s.factor(s.discriminant(sum(z*t**j for j,z in enumerate(Z)),t))
P=4*v**8+2736*v**7+474012*v**6-1052676*v**5+275537943*v**4-1350056970*v**3+48602050920*v**2-323203638618*v+623321303049
expected=-675*(v*v+171)**2*P/(153664*v**10)
assert s.cancel(f-expected)==0
H=s.factor((15*d-2*W1*W3-W2*W2)/(4*k))
X=s.factor((6*d-2*W2*W3-8*k*H)/24)
assert s.cancel(H+513*(v*v+171)*(4*v**4+4617*v*v+789507)/(112*v**6))==0
assert s.cancel(X-171*(v*v+171)*(v*v+513)*(16*v**4-1539*v*v-789507)/(784*v**8))==0
# Bind to the previously checked coefficients, with w=v*K^3/7.
raw_H=s.sympify(base['series_leading_coefficients']['h_order4'])
raw_X=s.sympify(base['series_leading_coefficients']['xi_shift_order5'])
by_name={str(a):a for a in raw_H.free_symbols|raw_X.free_symbols}
sub={by_name[name]:value for name,value in [('w',v*K**3/7),('K',K),('rho',rho)] if name in by_name}
relation=(v*v+171)*K**6+196
for expr in [raw_H.subs(sub,simultaneous=True)-H/rho,
             raw_X.subs(sub,simultaneous=True)-K*X/rho**5]:
 numerator=s.fraction(s.cancel(expr))[0]
 assert s.rem(numerator,relation,K)==0
polynomials={'simple_roots':s.diff(P,v),'v_nonzero':v,'endpoint_lift':v*v+171,
             'h_order_four_unit':s.fraction(H)[0],
             'xi_shift_order_five_unit':s.fraction(X)[0]}
gcds={name:str(s.gcd(P,q,v)) for name,q in polynomials.items()}
assert all(q=='1' for q in gcds.values())
# Along the boundary w^2=d*K^6-4, v=7*w/K^3 has nonzero derivative.
v_K=588/(v*K**7)
assert s.cancel(2*v*v_K-1176/K**7)==0
# At a root of f, C=K^6*f(v) has derivative 588*f'(v)/(v*K).
assert s.cancel(K**6*s.diff(f,v)*v_K-588*s.diff(f,v)/(v*K))==0
# The source and volume orders are checked arithmetic consequences of the
# proved local expansions; they are not a numerical ODE integration test.
orders={'h':4,'xi_shift':5,'raw_discriminant_initial':6,
        'normalized_discriminant_generic':6-6*4,
        'K_derivative_in_fixed_Delta_coordinate':18,
        'endpoint_volume_density':4+18,
        'source_xi_at_fixed_b_lower_bound':2,
        'source_h_at_fixed_b_lower_bound':1,
        'source_raw_discriminant_at_fixed_b_lower_bound':3,
        'source_b_at_fixed_endpoints':-4,
        'discriminant_b_at_fixed_K_L_on_repair_fiber_lower_bound':-18,
        'source_discriminant_at_fixed_b_lower_bound':min(3-24,1-4),
        'source_discriminant_at_fixed_endpoints_lower_bound':min(3-24,-18-4)}
assert orders['source_discriminant_at_fixed_endpoints_lower_bound']==-22
orders['density_times_source_discriminant_lower_bound']=22-22
orders['repair_differential_lower_bound']=min(22,22,22-22)
assert orders['repair_differential_lower_bound']==0
# Refine the regularity bound using d/dDelta = (Delta_K)^(-1) d/dK.
# Before restriction to A(K)=0, the generic source pole is order -23.
orders['source_discriminant_generic_fixed_endpoints_lower_bound']=-19-4
orders['generic_density_times_source_discriminant_lower_bound']=22-23
orders['Delta_derivative_order_gain']=18
orders['repair_differential_exact_order']=18-1
A,AK,AKK,X5,wK=s.symbols('A AK AKK X5 wK',nonzero=True)
a=K**3/(6*xi**2)
rho0=30*xi**5*X5/(rho*w*AK)
c0=-18*A*a/(5*X5)
assert s.cancel(rho0*c0+18*xi**3*K**3*A/(rho*w*AK))==0
product_derivative=3*K**2*A/(w*AK)+K**3/w-K**3*A*wK/(w*w*AK)-K**3*A*AKK/(w*AK*AK)
assert s.cancel(product_derivative.subs(A,0)-K**3/w)==0
leading=18*xi**3*K**3/(rho*w*AK)
assert s.cancel(leading/18-xi**3*K**3/(rho*w*AK))==0
# Binary cubic discriminant covariance: shear, swap, and diagonal generators.
z0,z1,z2,z3,q,scale=s.symbols('z0 z1 z2 z3 q scale');cubic=z0+z1*t+z2*t*t+z3*t**3
D=s.discriminant(cubic,t)
assert s.expand(s.discriminant(cubic.subs(t,t+q),t)-D)==0
assert s.expand(s.discriminant(z3+z2*t+z1*t*t+z0*t**3,t)-D)==0
assert s.expand(s.discriminant(cubic.subs(t,scale*t),t)-scale**6*D)==0
translated=s.discriminant((w-k*(K+t)**3)/2,t)
assert s.expand(translated+27*k*k*w*w/16)==0
# The coordinates xi and Delta are respectively Pluecker ratios and a
# discriminant section divided by the sixth power of a Pluecker section.
a0,a1,l0,l1,h0,h1=s.symbols('a0 a1 l0 l1 h0 h1')
endpoint=s.Matrix([h1,-h0]);p=l0*h1-l1*h0;qq=a0*h1-a1*h0
assert (s.Matrix([[h0,h1]])*endpoint)[0]==0
assert s.cancel((s.Matrix([[a0,a1]])*endpoint)[0]/(s.Matrix([[l0,l1]])*endpoint)[0]-qq/p)==0
report={'source':'X0^3*Y0^3','boundary_family':'constant cubic; rho^6=-1',
        'coordinate':'v=7*w/K^3; K^6=-196/(v^2+171)',
        'selector_polynomial':str(P),'discriminant_initial_divided_by_K6':str(f),
        'rho_times_h_order_four_coefficient':str(H),
        'rho5_times_xi_shift_order_five_coefficient_divided_by_K':str(X),
        'coprimality_checks':gcds,'boundary_branch_count':6*8*6,'orders':orders,
        'repair_differential_leading_coefficient':'18*xi^3*K^3/(rho*w*A_K), where A=C/H4^6 and A=0 at the selected boundary point',
        'primitive_jet':'g=g0+xi^3*K^3/(rho*w*A_K)*b^18+O(b^19)',
        'translated_family_boundary_condition':'A finite normalized Delta can approach h=0 only if w=0, since Delta_raw=-27*kappa^2*w^2/16.',
        'checks':{'protected_target_and_source_binding':base['checks'],
                  'coefficient_binding_to_prior_boundary':'PASS','selector_factorization':'PASS',
                  'simple_selector_roots_and_units':'PASS','binary_discriminant_covariance':'PASS',
                  'endpoint_Pluecker_ratio':'PASS'},
        'scope':'Exactly 288 branches on the constant-cubic boundary open set with finite nonzero K,w, for generic nonzero xi and finite Delta. Their repair differential is regular by the accompanying argument. This is not an exhaustive boundary classification, genus computation, rational primitive, Lean proof, or target certificate.'}
(ROOT/'repair-constant-boundary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ['selector_polynomial','coprimality_checks','boundary_branch_count','orders','scope']},indent=2))
