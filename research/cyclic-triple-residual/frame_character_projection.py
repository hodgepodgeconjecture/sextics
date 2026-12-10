"""Check whether finite-character projection kills the polynomial remainder.
Nonzero output means a nonzero form, not a nonexact form.
"""
import itertools,json,time
from pathlib import Path
from frame_polynomial_reduction import build,audit

ROOT=Path(__file__).resolve().parent

def main():
    started=time.monotonic();p=13;z,d,e,f=1,9,4,10;group=[]
    for a,b,c,h in itertools.product(range(p),repeat=4):
        det=(a*h-b*c)%p
        if not det:continue
        coeff=[z*a**3+d*a*a*c+e*a*c*c+f*c**3,
          3*z*a*a*b+d*(a*a*h+2*a*b*c)+e*(2*a*c*h+b*c*c)+3*f*c*c*h,
          3*z*a*b*b+d*(2*a*b*h+b*b*c)+e*(a*h*h+2*b*c*h)+3*f*c*h*h,
          z*b**3+d*b*b*h+e*b*h*h+f*h**3]
        if [v%p for v in coeff]==[z,d,e,f]:group.append((a,b,c,h,det))
    assert len(group)==18 and len({g[4] for g in group})==6
    matrices={g[:4] for g in group}
    for a,b,c,h,_ in group:
        for u,v,w,t,_ in group:
            assert ((a*u+b*w)%p,(a*v+b*t)%p,(c*u+h*w)%p,(c*v+h*t)%p) in matrices
    index={g[:4]:i for i,g in enumerate(group)};identity=index[(1,0,0,1)]
    product={}
    for i,(a,b,c,h,_) in enumerate(group):
        for j,(u,v,w,t,_) in enumerate(group):
            product[i,j]=index[((a*u+b*w)%p,(a*v+b*t)%p,(c*u+h*w)%p,(c*v+h*t)%p)]
    def generated(generators):
        out={identity};queue=[identity]
        while queue:
            x=queue.pop()
            for g in generators:
                y=product[x,g]
                if y not in out:out.add(y);queue.append(y)
        return frozenset(out)
    trivial=frozenset([identity]);subgroups={trivial};queue=[trivial]
    while queue:
        H=queue.pop()
        for g in range(18):
            if g not in H:
                K=generated(set(H)|{g})
                if K not in subgroups:subgroups.add(K);queue.append(K)
    central={i for i,(a,b,c,h,_) in enumerate(group) if b==c==0 and a==h and a**3%p==1}
    assert len(central)==3
    surjective=[H for H in subgroups if len({group[i][4] for i in H})==6]
    assert all(central<=H and len(H) in [6,18] for H in surjective)
    M=build();seed=[1,0,0,1,1,8,4,10,2,7];rows=[]
    for a,b,c,h,det in group:
        point=[]
        for u,v in zip(seed[::2],seed[1::2]):point.extend([(u*a+v*c)%p,(u*b+v*h)%p])
        report=audit(M,point,check_chart=False)
        assert report and report['on_incidence']
        assert report['polynomial_density_numerator']*det%p==7
        rows.append({'matrix':[a,b,c,h],'determinant':det,'residual':report['polynomial_residual']})
    # chi(g)^-1 * g^*(R Omega) = det(g)^(-17) R(g x) Omega
    # and -17 is 1 modulo 6.
    average=sum(r['determinant']*r['residual'] for r in rows)*pow(18,-1,p)%p
    result={'prime':p,'stabilizer_order':18,'closure_check':'PASS','density_character_check':'PASS',
        'component_stability_group_check':{'total_subgroups':len(subgroups),
            'surjective_determinant_subgroup_orders':sorted(map(len,surjective)),
            'all_contain_central_mu3':'PASS'},
        'source_normal_checks_at_all_orbit_points':'PASS','projection_weight':'det(g)',
        'orbit':rows,'projected_polynomial_residual_at_seed':average,
        'seconds':round(time.monotonic()-started,3),
        'scope':'The character-correct polynomial remainder evaluated at one orbit; nonzero means the averaged form is not identically zero, not that it lacks a rational primitive.'}
    (ROOT/'frame-character-projection.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='orbit'},indent=2))

if __name__=='__main__':main()
