"""Check crossing charts at the 18 s=0 boundary preimages per r.

These are smooth charts on a birational modification, not a complete
resolution of every component above the old endpoint. The adjacent
exceptional curves at other parameters remain to be audited.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

from norm_boundary_residue_poles import section_values

ROOT=Path(__file__).resolve().parent


def main():
    X,x,w,y,a,b=sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    path=ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec=yaml.safe_load(path.read_text());F=sp.sympify(rec['F']);k=sp.Rational(5,7)
    assert rec['q']==1 and sp.sympify(rec['A'])==X**3*y**3
    beta=k*(X**3+X*a*b+x*y*a);C=sp.expand(F.subs(w,0))
    assert sp.expand(F-w**6-beta*w**3-C)==0
    s,t,S,T,E,G,H,Q,U,M,N,V,r=sp.symbols('s tau S T E G H Q U M N V r',nonzero=True)
    line=[(s**5*t*E,s**13*t**2*G),
          (s**40*t**5*H,r+s**48*t**6*Q),(0,1),(s,s**9*t),(1,0)]
    uc=(V+s**48*t**6*U,s**8*t*M,s**16*t**2*N)
    lm=dict(zip((X,x,y,a,b),(aa*S+bb*T for aa,bb in line)))
    u=uc[0]*S**2+uc[1]*S*T+uc[2]*T**2
    root_relation=V**3-1-s**6-s**30*t**6*E**6
    inc=sp.Poly(sp.expand(u**3-C.subs(lm)+(r**6+1)*T**6-root_relation*S**6),S,T)
    monomials=[(48,6),(8,1),(16,2),(24,3),(32,4),(40,5),(48,6)]
    initial=[]
    for j,(vs,vt) in enumerate(monomials):
        poly=sp.Poly(inc.coeff_monomial(S**(6-j)*T**j),s,t)
        assert all(aa>=vs and bb>=vt for (aa,bb),c in poly.terms())
        initial.append(sp.expand(sp.cancel(poly.as_expr()/(s**vs*t**vt)).subs(s,0)))
    eta,nu=sp.symbols('eta nu')
    f=eta**3-9*eta**2+18*eta+(6*eta-9)*nu
    g=nu**2+(eta**2-3)*nu-3*eta**2+8*eta
    j2=sp.factor(sp.Matrix([f,g]).jacobian((eta,nu)).det())
    resultant=sp.resultant(f,g,nu)
    assert sp.discriminant(resultant,eta)!=0
    assert sp.Poly(resultant,eta).degree()==6
    solved={M:V*eta,N:V*nu,E:3*V**3*eta/(k*r),
            G:3*V**3*(eta**2-3*eta+nu)/(k*r)}
    solved[H]=(3*solved[M]*solved[N]**2-k*r*solved[G])/(6*r**5)
    solved[Q]=solved[N]**3/(6*r**5)
    solved[U]=k*solved[E]*solved[H]/(3*V**2)
    def reduced_zero(expr):
        num=sp.cancel(expr).as_numer_denom()[0]
        num=sp.rem(sp.rem(num,V**3-1,V),r**6+1,r)
        assert sp.expand(num)==0
    for j,eq in enumerate(initial):
        expected=f if j==3 else (3*g if j==4 else 0)
        reduced_zero(eq.subs(t,0).subs(solved,simultaneous=True)-expected)
    jac=sp.factor(sp.Matrix([eq.subs(t,0) for eq in initial]).jacobian((U,M,N,E,G,H,Q)).det())
    desired=324*k**2*r**12*V**6*j2
    reduced_zero(jac.subs({M:V*eta,N:V*nu},simultaneous=True)-desired)

    # V is an etale root depending on s,t,E. Adding its derivatives
    # changes the u0 row only; the other coordinate rows already
    # contain ds,dt,dE, so the ambient wedge determinant is unchanged.
    ambient=[aa for j in (0,1,3) for aa in line[j]]+list(uc)
    volume=sp.factor(sp.Matrix(ambient).jacobian((s,t,E,G,H,Q,U,M,N)).det())
    assert volume==s**187*t**23
    assert sum(a for a,b in monomials)==216 and sum(b for a,b in monomials)==27
    assert sp.cancel(volume/(s**216*t**27))==s**-29*t**-4

    # At the three-line exchange fiber, the transverse quadratic is
    # k*r*s*S and the cubic on its kernel is z^3: uniformly A2 near
    # each of these crossing points, with tau as the curve parameter.
    z,q=sp.symbols('z q')
    exchange=sp.expand((z**3-3*u*z+beta.subs(lm)).subs(T,1))
    scaled=sp.Poly(sp.expand(exchange.subs({s:q*s,S:q*S,z:q*z},simultaneous=True)),q)
    assert sp.expand(scaled.nth(2)-k*r*s*S)==0
    assert scaled.nth(3).subs({s:0,S:0})==z**3

    vals=section_values(line,uc)
    lower={}
    for key,expr in vals.items():
        terms=sp.Poly(expr,s,t).terms()
        lower[key]=(min(ex[0] for ex,c in terms if c),min(ex[1] for ex,c in terms if c))
    minima=[]
    for family in (0,1):
        found=[]
        for i in range(6):
            for j in range(3):
                ip=6 if i==0 and j==0 else i
                padding=(10 if family==0 else 11)-ip-2*j
                terms=[(1,'Hay' if family==0 else 'HXy'),(2 if family==0 else 1,'c0'),
                       (ip,'d'),(j,'U0'),(padding,'p0')]
                bound=tuple(sum(n*lower[key][q] for n,key in terms)-[29,4][q] for q in range(2))
                assert min(bound)>=0
                found.append(bound)
        minima.append(tuple(min(row[q] for row in found) for q in range(2)))
    assert minima==[(14,1),(9,1)]
    return {
        'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'chart_relation_to_previous':'epsilon=s^9*tau; a=s*S+s^9*tau*T',
        'etale_root_equation':str(root_relation),
        'incidence_monomial_orders':monomials,
        'initial_equations_on_exceptional_curve':list(map(str,initial)),
        'six_crossing_solutions':{str(key):str(value) for key,value in solved.items()},
        'crossing_equations':[str(f),str(g)],'crossing_resultant':str(sp.factor(resultant)),
        'crossing_jacobian':str(desired),'crossings_per_r':18,
        'ambient_volume':str(volume),'canonical_volume_factor':'s^-29*tau^-4',
        'exchange_transverse_type':'A2; quadratic k*r*s*S and kernel cubic z^3',
        'section_monomial_lower_bounds':lower,'final_form_lower_bounds_s_tau':minima,
        'checks':'PASS: exact two-variable divisibility, six simple crossing solutions times three roots, A2 exchange, all final forms regular',
        'scope':('Smooth crossing charts at the 18 s=0 preimages per r, on a birational modification. '
                 'All final forms are regular near these crossings and along the adjacent exceptional '
                 'curves generically. This is not a complete resolution over the old endpoint: '
                 'other tau values, infinity, and other exceptional components remain unaudited. '
                 'No global residue map, target Gysin theorem, or Lean certificate is asserted.')
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
    args=parser.parse_args();encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle:handle.write(encoded)
    print(encoded,end='')
