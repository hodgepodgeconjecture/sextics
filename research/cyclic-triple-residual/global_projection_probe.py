"""Bounded projection-size probe for the global repair-curve model.
This is not an exactness test or a complete good-reduction certificate.
"""
import argparse,hashlib,json,os,resource,subprocess,time
from pathlib import Path
import sympy as s
from global_exactness_model import construct,finite_binding
p=argparse.ArgumentParser();p.add_argument('--no-c-inverse',action='store_true');p.add_argument('--msolve',required=True);p.add_argument('--directory',required=True);p.add_argument('--seconds',type=int,default=60);p.add_argument('--output',required=True);args=p.parse_args()
M=construct();binding=finite_binding(M);prime=binding['prime']
sub=dict(zip(M['params'],[binding['parameters'][str(v)] for v in M['params']]))
inv=s.Symbol('inv');variables=M['unknown'] if args.no_c_inverse else (inv,)+M['unknown']
fs=[s.expand(f.subs(sub)) for f in M['F']]
if not args.no_c_inverse:fs.append(inv*M['unknown'][1]-1)
out=Path(args.directory);out.mkdir(parents=True,exist_ok=True)
text=','.join(map(str,variables))+'\n'+str(prime)+'\n'+',\n'.join(str(s.Poly(q,*variables).as_expr()).replace('**','^') for q in fs)+'\n'
inp=out/'input.ms';inp.write_text(text)
cmd=[args.msolve,'-g','1','-l','2','-t','2','-v','2','-m','1000','-f',str(inp),'-o',str(out/'basis.out')]
def limit():resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1';env['LD_LIBRARY_PATH']=str(Path(args.msolve).resolve().parent.parent/'lib')
start=time.monotonic()
with (out/'solver.log').open('w') as log:
 try:
  r=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=args.seconds,preexec_fn=limit)
  status='completed' if r.returncode==0 else 'solver_error';code=r.returncode
 except subprocess.TimeoutExpired:status='timeout';code=None
report={'parameters':binding['parameters'],'prime':prime,'variables':list(map(str,variables)),
        'equation_degrees':[s.Poly(q,*variables).total_degree() for q in fs],
        'input_sha256':hashlib.sha256(text.encode()).hexdigest(),
        'status':status,'exit_code':code,'timeout_seconds':args.seconds,'threads':2,'address_space_GiB':3,
        'elapsed_seconds':round(time.monotonic()-start,3),'peak_RSS_KiB':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'solver_log_tail':(out/'solver.log').read_text(errors='replace').splitlines()[-16:],
        'scope':('No localization is applied in this preliminary probe.' if args.no_c_inverse else 'Only c is inverted in this preliminary probe; the determinant localizations are not applied.')+' No certified projection degree, characteristic-zero de Rham class, primitive, or nonexistence result follows.'}
Path(args.output).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
