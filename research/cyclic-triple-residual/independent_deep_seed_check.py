"""Run both earlier differential expressions at the new small-prime seed.
Only the test-point binding is adapted; the earlier checker is unchanged.
"""
import json
from pathlib import Path
import sympy as s
import endpoint_cartier_probe as checker

ROOT=Path(__file__).resolve().parent
seed=json.loads((ROOT/'denominator-probe-seed.json').read_text())

def binding(M):
    p=seed['prime']
    sub=dict(zip(M['params'],[seed['parameters'][str(v)] for v in M['params']]))|dict(zip(M['unknown'],seed['unknown_values']))
    assert all(int(q.subs(sub))%p==0 for q in M['F'])
    dj=int(M['J'].subs(sub).det())%p;dt=int(M['T'].subs(sub).det())%p
    assert dj==seed['J_determinant']!=0 and dt==seed['T_determinant']!=0
    assert -dt*pow(dj,-1,p)%p==seed['volume_density']
    return seed

checker.bind=binding
path=ROOT/'deep-seed-independent-13.json'
checker.run(path)
report=json.loads(path.read_text())
expected=json.loads((ROOT/'deep-jet-13-power4.json').read_text())
assert report['coefficient_t_to_p_minus_1']==expected['coefficients_at_p_power_minus_one']['1']
assert report['omega_first_coefficients']==expected['omega_first_coefficients']
print('Independent determinant and endpoint-Hessian expressions agree with the new deformation-motion implementation.')
