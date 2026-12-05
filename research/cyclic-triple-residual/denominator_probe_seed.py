"""Find and verify a small-prime etale point for deeper local tests."""
import itertools,json
from pathlib import Path
import sympy as s
from algebraic_curve_model import model
from endpoint_projection import construct
from line_exactness import evaluate

def main():
    M=model();N=construct();p=13;k=5*pow(7,-1,p)%p
    a,b,c,h=M['vars'];xi,K,L,z=M['params']
    def compile_mod(q):
        return [(int(co.p)*pow(int(co.q),-1,p)%p,ex) for ex,co in s.Poly(q,a,b,c).terms()]
    found=[]
    for xi0 in [4,9]:
        ds=[compile_mod(q.subs({xi:xi0,K:1,L:2,h:1})) for q in M['D']]
        bs=[compile_mod(q.subs({xi:xi0,K:1,L:2,h:1})) for q in M['B']]
        w=12
        assert evaluate(ds[0],[0,0,0],p)==w*w%p
        for pt in itertools.product(range(p),repeat=3):
            D=[evaluate(q,pt,p) for q in ds];B=[evaluate(q,pt,p) for q in bs]
            W=[w,D[1]*pow(2*w,-1,p)%p,(4*w*w*D[2]-D[1]**2)*pow(8*w**3,-1,p)%p,
                (8*w**4*D[3]-4*w*w*D[1]*D[2]+D[1]**3)*pow(16*w**5,-1,p)%p]
            if any((D[j]-sum(W[i]*W[j-i] for i in range(4) if 0<=j-i<4))%p for j in range(4,7)):continue
            z0,d,e,f=[(v-k*bb)*pow(2,-1,p)%p for v,bb in zip(W,B)]
            delta=(d*d*e*e-4*d**3*f+18*z0*d*e*f-4*z0*e**3-27*z0*z0*f*f)%p
            vals=list(pt)+[d,e,f,2,z0]
            sub=dict(zip(N['params'],[xi0,delta,1]))|dict(zip(N['unknown'],vals))
            assert all(int(q.subs(sub))%p==0 for q in N['F'])
            dj=int(N['J'].subs(sub).det())%p;dt=int(N['T'].subs(sub).det())%p
            if not dj or not dt or not delta:continue
            found.append({'prime':p,'parameters':{'xi':xi0,'delta':delta,'K':1},
                'unknown_values':vals,'J_determinant':dj,'T_determinant':dt,
                'volume_density':-dt*pow(dj,-1,p)%p})
    assert found
    report=found[0]|{'search_rational_points_found':len(found),
                    'scope':'Unit local projection chart only; no global good reduction at 13 asserted.'}
    Path(__file__).with_name('denominator-probe-seed.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
