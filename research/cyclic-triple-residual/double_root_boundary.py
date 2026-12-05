"""Export two exceptional cubic strata; no emptiness claim without a certificate."""
import argparse
import json
from pathlib import Path
import sympy as s
from source_root_chart import build
from algebraic_curve_model import model

p = argparse.ArgumentParser()
p.add_argument('--stratum', choices=['infinite', 'triple', 'zero', 'normalized-boundary'], required=True)
p.add_argument('--prime', type=int, default=13)
p.add_argument('--output', required=True)
args = p.parse_args()
assert s.isprime(args.prime) and args.prime not in [2, 3, 7]
model()
xi, a, b, c, d, z, e, f, u = s.symbols('xi a b c d z e f u')
P,R=s.symbols('P R')
raw, _, _ = build('X1')
if args.stratum == 'infinite':
    # The binary cubic has a double root at infinity precisely when e=f=0.
    values = [xi, a, b, c, d, 0, 0, 1, 1, 2, z]
    variables = (xi, a, b, c, d, z)
elif args.stratum == 'zero':
    values = [xi, a, b, c, 0, e, f, 1, 1, 2, 0]
    variables = (xi, a, b, c, e, f)
elif args.stratum == 'normalized-boundary':
    # Y1=h*t, h=0; Z=(t-1)^2*(P+R*t).
    values = [xi,a,b,c,R-2*P,P-2*R,R,1,1,2,P]
    variables = (xi,a,b,c,P,R)
    raw = [[(co,ex) for co,ex in q
            if j-ex[1]-ex[2]-ex[3]-ex[4]-2*ex[5]-3*ex[6]==0]
           for j,q in enumerate(raw)]
else:
    # Includes the identically zero cubic when f=0, deliberately.
    values = [xi, a, b, c, 3*f*u*u, -3*f*u, f, 1, 1, 2, -f*u**3]
    variables = (xi, a, b, c, f, u)
eqs = [s.expand(sum(co*s.prod(v**n for v, n in zip(values, ex))
                      for co, ex in q)) for q in raw]
# No localization: a certified unit ideal would exclude the entire affine stratum.
out = Path(args.output)
out.write_text(','.join(map(str, variables))+'\n'+str(args.prime)+'\n'+
               ',\n'.join(str(s.Poly(q, *variables).as_expr()).replace('**', '^')
                           for q in eqs)+'\n')
print(json.dumps({'stratum': args.stratum, 'prime': args.prime,
                  'parameters': [1, 2], 'equations': len(eqs),
                  'variables': len(variables), 'localization': None,
                  'degrees': [s.Poly(q, *variables).total_degree() for q in eqs]}))
