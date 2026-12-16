"""Exact inverse-square-root presentation; modular bounded solver probe.

The universal square-root identities in algebraic_curve_model.model establish
the characteristic-zero chart isomorphism. This program checks a specialization
and measures elimination complexity, not global exactness.
Requires python-flint==0.9.0.
"""
import argparse, hashlib, json, os, resource, subprocess, time
from pathlib import Path
import sympy as s
from flint import nmod_mpoly_ctx
from algebraic_curve_model import model
from line_exactness import inverse

ROOT = Path(__file__).resolve().parent

def construct():
    M = model()
    witness = json.loads((ROOT/'endpoint-projection.json').read_text())['binding']
    p = witness['prime']; xi0, delta, K0 = [witness['parameters'][v] for v in ['xi','delta','K']]
    a,b,c,h = M['vars']; xi,K,L,z = M['params']
    r = s.Symbol('r'); variables = (a,b,c,L,r)
    ctx = nmod_mpoly_ctx.get(tuple(map(str,variables)),p,'degrevlex')
    aa,bb,cc,ll,rr = ctx.gens()
    def cv(expr):
        return ctx.from_dict({e:int(q.p)*pow(int(q.q),-1,p)%p
            for e,q in s.Poly(expr.subs({xi:xi0,K:K0,h:1}),*variables).terms()})
    D = [cv(q) for q in M['D']]; B = [cv(q) for q in M['B']]
    E = D[0]*rr**2-1
    reductions = 0
    def red(q):
        nonlocal reductions
        quotient, remainder = divmod(q,E)
        assert q == quotient*E+remainder
        reductions += 1
        return remainder
    inv = lambda n:pow(n,-1,p)
    W = [red(D[0]*rr),red(D[1]*rr*inv(2)),
         red(D[2]*rr*inv(2)-D[1]**2*rr**3*inv(8)),
         red(D[3]*rr*inv(2)-D[1]*D[2]*rr**3*inv(4)+D[1]**3*rr**5*inv(16))]
    residual = [red(D[j]-sum((W[i]*W[j-i] for i in range(4) if 0<=j-i<4),ctx.constant(0))) for j in range(7)]
    assert all(q.is_zero() for q in residual[:4])
    k = 5*inv(7)%p
    Z = [red((w-k*b)*inv(2)) for w,b in zip(W,B)]
    z0,d,e,f = Z
    disc = red(d*d*e*e-4*d**3*f+18*z0*d*e*f-4*z0*e**3-27*z0*z0*f*f-delta)
    # r is a unit modulo E. Multiplication by r^2 preserves the ideal.
    disc_scaled = red(disc*rr**2)
    fs = [E]+residual[4:]+[disc_scaled]
    values = witness['unknown_values']
    w = (2*values[7]+k*K0**3)%p
    point = values[:3]+[values[6],inv(w)]
    def ev(q):
        return sum(int(co)*s.prod(pow(v,n,p) for v,n in zip(point,ex)) for ex,co in q.to_dict().items())%p
    assert all(ev(q)==0 for q in fs)
    assert [ev(q) for q in Z] == [values[7]]+values[3:6]
    assert red(W[0]*rr-1).is_zero()
    jac = [[int(ev(q.derivative(j))) for j in range(5)] for q in fs]
    determinant = int(s.Matrix(jac).det())%p
    assert determinant
    inverse(jac,p)
    report = {'prime':p,'parameters':witness['parameters'],'variables':list(map(str,variables)),
        'point':point,'endpoint_w':w,'equation_degrees':[q.total_degree() for q in fs],
        'equation_term_counts':[len(q) for q in fs],'reconstruction_degrees':[q.total_degree() for q in Z],
        'jacobian_determinant':determinant,'verified_divisions':reductions,
        'checks':{'first_four_square_coefficients':'PASS','inverse_endpoint_identity':'PASS',
                  'original_cubic_reconstructed':'PASS','fixed_discriminant':'PASS','unit_fiber_Jacobian':'PASS'},
        'scope':'Exact modular checks of the five-variable presentation on w!=0; no normalization or global exactness result.'}
    contents = ','.join(map(str,variables))+'\n'+str(p)+'\n'+',\n'.join(map(str,fs))+'\n'
    return report,contents

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--msolve');ap.add_argument('--directory',required=True)
    ap.add_argument('--seconds',type=int,default=120);ap.add_argument('--output',required=True)
    args=ap.parse_args();start=time.monotonic();report,contents=construct()
    out=Path(args.directory);out.mkdir(parents=True,exist_ok=True)
    inp=out/'input.ms';inp.write_text(contents)
    report['input_sha256']=hashlib.sha256(contents.encode()).hexdigest()
    report['construction_seconds']=round(time.monotonic()-start,3)
    print(json.dumps(report,indent=2,default=int),flush=True)
    if args.msolve:
        cmd=[args.msolve,'-g','2','-l','2','-t','2','-v','2','-m','1000','-f',str(inp),'-o',str(out/'basis.out')]
        env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1'
        env['LD_LIBRARY_PATH']=str(Path(args.msolve).resolve().parent.parent/'lib')
        def limit():resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
        start=time.monotonic()
        with (out/'solver.log').open('w') as log:
            try:
                result=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=args.seconds,preexec_fn=limit)
                status='completed' if result.returncode==0 else 'solver_error';code=result.returncode
            except subprocess.TimeoutExpired:status='timeout';code=None
        report['solver']={'status':status,'exit_code':code,'seconds_limit':args.seconds,
            'elapsed_seconds':round(time.monotonic()-start,3),'threads':2,'address_space_GiB':3,
            'peak_RSS_KiB':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            'log_tail':(out/'solver.log').read_text(errors='replace').splitlines()[-12:]}
    Path(args.output).write_text(json.dumps(report,indent=2,default=int)+'\n')
    print(json.dumps(report,indent=2,default=int))

if __name__=='__main__':main()
