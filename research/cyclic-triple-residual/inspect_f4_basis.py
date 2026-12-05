"""Inspect an msolve basis output, conditional on its correctness as a basis.

This does not verify that the output generates the input ideal.
"""
import argparse
import itertools
import json
from pathlib import Path
import sympy as s

p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('--output');args=p.parse_args()
text=Path(args.input).read_text();lines=text.splitlines()
prime=int(next(l.split(':',1)[1] for l in lines if l.startswith('#field characteristic:')))
names=next(l.split(':',1)[1].strip() for l in lines if l.startswith('#variable order:'))
variables=s.symbols(names);local={str(v):v for v in variables}
body='\n'.join(l for l in lines if not l.startswith('#')).strip()
assert body.startswith('[') and body.endswith(']:')
polys=[s.Poly(s.sympify(x.replace('^','**'),locals=local),*variables,modulus=prime)
       for x in body[1:-2].split(',')]
lm=[q.monoms(order='grevlex')[0] for q in polys];n=len(variables)
supports=[{j for j,e in enumerate(ex) if e} for ex in lm]
dimension=max((len(S) for k in range(n+1) for v in itertools.combinations(range(n),k)
               for S in [set(v)] if not any(T<=S for T in supports)),default=-1)
bounds=[min((e[j] for e in lm if e[j] and sum(bool(x) for x in e)==1),default=None)
        for j in range(n)]
size=None
if dimension==0:
    assert all(bounds)
    size=sum(not any(all(x<=y for x,y in zip(m,e)) for m in lm)
             for e in itertools.product(*(range(b) for b in bounds)))
report={'prime':prime,'variables':list(local),'basis_length':len(polys),
        'leading_ideal_dimension':dimension,'pure_power_bounds':bounds,
        'standard_monomial_count':size,
        'scope':'Conditional inspection of solver output, not an ideal-equality or Groebner-basis certificate.'}
if args.output:Path(args.output).write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
