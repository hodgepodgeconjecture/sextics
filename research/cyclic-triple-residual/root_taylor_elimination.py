"""Five-variable double-root system on the open chart B(root)!=0.
No trace or certificate is asserted; the excluded chart requires a separate audit.
"""
import argparse,json
from pathlib import Path
import sympy as s
from algebraic_curve_model import model
from source_root_chart import build
p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--prime',type=int,default=1009);p.add_argument('--excluded-output');args=p.parse_args()
assert s.isprime(args.prime) and args.prime not in [2,3,5,7]
model()
t,xi,a,b,c,h,v,r=s.symbols('t xi a b c h v r');vs=(xi,a,b,c,h)
x=1+b+b*t;y=xi+a+a*t;l=2+c+c*t;yy=h*(1+t)
B=x**3+x*yy*l+y*yy
C=x**6+1+y**6+yy**6+l**6+s.Rational(5,7)*(x**3*y*yy+x*x*y*yy*l*l+x*yy**3*l)
H=s.Poly(s.expand(7*C+5*B*(v*t*t+r*t**3)+7*(v*t*t+r*t**3)**2),t)
q=[H.nth(j) for j in range(7)]
raw,_,_=build('X1')
values=[xi,a,b,c,3*r-2*v,v-3*r,r,1,1,2,v-r]
normal=[]
for j,terms in enumerate(raw):
 normal.append(s.expand(sum(co*h**(j-ex[1]-ex[2]-ex[3]-ex[4]-2*ex[5]-3*ex[6])*s.prod(z**n for z,n in zip(values,ex)) for co,ex in terms)))
assert all(s.expand(q[k]-sum(s.binomial(j,k)*normal[j] for j in range(k,7)))==0 for k in range(7))
pivot=s.expand(5*B.subs(t,0));slope=s.expand(5*s.diff(B,t).subs(t,0))
q2=q[2].subs(v,0);q3=q[3].subs({v:0,r:0})
assert s.expand(q[2]-q2-pivot*v)==0
assert s.expand(q[3]-q3-pivot*r-slope*v)==0
vn=-q2;rn=s.expand(-pivot*q3+slope*q2)
# These two polynomial identities justify the triangular solution over Q.
assert s.expand(q2+vn)==0
assert s.expand(pivot*q3+rn+slope*vn)==0
prime=args.prime
def poly(e):return s.Poly(e,*vs,modulus=prime)
V=poly(vn);R=poly(rn);D=poly(pivot)
fs=[poly(q[0]),poly(q[1])]
for k,den in [(4,2),(5,3),(6,4)]:
 out=poly(0)
 for (i,j),co in s.Poly(q[k],v,r).terms():
  assert den-i-2*j>=0
  out+=poly(co)*V**i*R**j*D**(den-i-2*j)
 fs.append(out)
inv=s.Symbol('inv');variables=(inv,)+vs
exprs=[q.as_expr() for q in fs]+[s.expand(inv*pivot-1)]
Path(args.output).write_text(','.join(map(str,variables))+'\n'+str(prime)+'\n'+',\n'.join(str(e).replace('**','^') for e in exprs)+'\n')
if args.excluded_output:
 ev=(inv,)+vs+(v,r)
 ef=q+[pivot,inv*h*v-1]
 Path(args.excluded_output).write_text(','.join(map(str,ev))+'\n'+str(prime)+'\n'+',\n'.join(str(s.expand(e)).replace('**','^') for e in ef)+'\n')
# Independent known point, including the eliminated coefficients, at p=13.
pt={xi:9,a:9,b:3,c:4,h:10,v:11,r:10}
assert all(int(z.subs(pt))%13==0 for z in q)
b0=int(pivot.subs(pt))%13;assert b0
assert int(vn.subs(pt))*pow(b0,-1,13)%13==11
assert int(rn.subs(pt))*pow(b0*b0,-1,13)%13==10
report={'prime':prime,'geometric_variables':5,'equations':5,'degrees':[f.total_degree() for f in fs],'term_counts':[len(f.terms()) for f in fs],'localization':str(pivot),'checks':{'rational_triangular_identities':'PASS','original_incidence_witness_mod_13':'PASS'},'scope':'Equivalent to the normalized equations only where B(root) is nonzero. The excluded locus and global trace remain unresolved.'}
Path(args.output+'.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
