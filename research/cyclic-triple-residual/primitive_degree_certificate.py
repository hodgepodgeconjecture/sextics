"""Independent row/column certificate for the bound 4,128,768.
This does not use the determinant subset optimization in primitive_degree_bound.
"""
import json,math
from pathlib import Path
import sympy as s
from endpoint_projection import construct

M=construct();xi,delta,K=M['params'];u=M['unknown'];variables=(K,)+u
weights=(3,5,5,5,11,13,15,3,9);uw=weights[1:]
def degree(q):
    return max((sum(a*b for a,b in zip(ex,weights)) for ex,co in s.Poly(q,*variables).terms() if co),default=-10**6)
row_degrees=[18+2*i for i in range(7)]+[48]
assert all(degree(q)<=d for q,d in zip(M['F'],row_degrees))
assert sum(uw)==66 and sum(row_degrees)==216
assert M['T']==s.Matrix(M['F'][:7]).jacobian((xi,)+u[:6])
assert M['T'][0,0]==42*xi**5 and all(M['T'][0,j]==0 for j in range(1,7))
assert sum(uw[:6])==54 and sum(row_degrees[1:7])==150
assert all(degree(q.diff(xi))<=d-3 for q,d in zip(M['F'][:7],row_degrees[:7]))
assert M['F'][7].diff(xi)==0
assert all(M['F'][i].diff(delta)==0 for i in range(7)) and M['F'][7].diff(delta)==-1
source_bounds=[9,14,19,24,26,28,30]
assert all(degree(q)<=d for q,d in zip(M['source'],source_bounds))
assert all(a<=b for a,b in zip(source_bounds,row_degrees))
assert all(M['grad'][i]==0 for i in range(4))
for j in range(4,7):assert degree(M['grad'][j])<=48-uw[j-1]
# det(T): expand its first row, removing Q0 and the xi column.
T_bound=150-54
# det(J): all columns have their unknown's weight.
H_bound=216-66
# In a source Cramer determinant for d/e/f, either Q0 uses its xi
# entry (weight zero), or it uses source[0] (weight nine).
# After multiplying by the discriminant gradient, the replaced column's
# weight cancels. The remaining xi column costs weight three in case two.
S_first_xi=T_bound+48
S_first_source=9+150-54-3+48
S_bound=max(S_first_xi,S_first_source)
xi_cramer=[H_bound+w-3 for w in uw]
delta_cramer=[168-66+w for w in uw]
U_bound=T_bound+9
P_terms=[U_bound+2*H_bound,
         U_bound+H_bound+max(v-w for v,w in zip(xi_cramer,uw)),
         S_bound+H_bound+max(v-w for v,w in zip(delta_cramer,uw))]
P_bound=max(P_terms);multiple=max(P_bound+3,3*H_bound)
numerator=multiple*math.prod(row_degrees);denominator=math.prod(weights)
assert numerator%denominator==0
bound=numerator//denominator
assert (T_bound,H_bound,S_bound,P_bound,multiple,bound)==(96,150,150,405,450,4128768)
other=json.loads(Path(__file__).with_name('primitive-degree-bound.json').read_text())['best_in_tested_grid']
assert other['primitive_pole_degree_bound']==bound
report={'checks':{'exact_row_weight_bounds':'PASS','original_T_binding':'PASS',
                  'sparse_first_row_expansion':'PASS','source_and_discriminant_gradient_weights':'PASS',
                  'explicit_parameter_derivative_bounds':'PASS','independent_bound_agreement':'PASS'},
        'H_bound':H_bound,'T_bound':T_bound,'S_first_row_cases':[S_first_xi,S_first_source],
        'P_term_bounds':P_terms,'primitive_multiplier':multiple,'primitive_pole_degree_bound':bound,
        'stopping_index':13**6-1,'strict_margin':13**6-bound,
        'scope':'Independent degree-inequality certificate for the written monomial-cover and pole argument; not a characteristic-zero exactness verdict by itself.'}
Path(__file__).with_name('primitive-degree-certificate.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
