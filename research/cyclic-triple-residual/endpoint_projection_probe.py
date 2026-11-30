"""Bounded endpoint-coordinate projection probe. No exactness verdict."""
import argparse,hashlib,json,os,resource,subprocess,time
from pathlib import Path
import sympy as s
from endpoint_projection import construct,bind
p=argparse.ArgumentParser();p.add_argument('--msolve',required=True);p.add_argument('--directory',required=True);p.add_argument('--seconds',type=int,default=120);p.add_argument('--output',required=True);p.add_argument('--pairs',type=int,default=1000);args=p.parse_args()
M=construct();bd=bind(M);prime=bd['prime'];sub=dict(zip(M['params'],[bd['parameters'][str(v)] for v in M['params']]))
vs=M['unknown'];fs=[s.expand(f.subs(sub)) for f in M['F']]
out=Path(args.directory);out.mkdir(parents=True,exist_ok=True)
contents=','.join(map(str,vs))+'\n'+str(prime)+'\n'+',\n'.join(str(s.Poly(q,*vs).as_expr()).replace('**','^') for q in fs)+'\n'
inp=out/'input.ms';inp.write_text(contents)
cmd=[args.msolve,'-g','1','-l','2','-t','2','-v','2','-m',str(args.pairs),'-f',str(inp),'-o',str(out/'basis.out')]
def limit():resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1';env['LD_LIBRARY_PATH']=str(Path(args.msolve).resolve().parent.parent/'lib')
start=time.monotonic()
with (out/'solver.log').open('w') as log:
 try:
  r=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=args.seconds,preexec_fn=limit)
  status='completed' if r.returncode==0 else 'solver_error';code=r.returncode
 except subprocess.TimeoutExpired:status='timeout';code=None
report={'coordinate':'K','prime':prime,'parameters':bd['parameters'],'variables':list(map(str,vs)),
        'input_sha256':hashlib.sha256(contents.encode()).hexdigest(),'equation_degrees':[s.Poly(q,*vs).total_degree() for q in fs],
        'equation_term_counts':[len(s.Poly(q,*vs).terms()) for q in fs],
        'status':status,'exit_code':code,'seconds_limit':args.seconds,'threads':2,'address_space_GiB':3,'pairs_per_matrix':args.pairs,
        'elapsed_seconds':round(time.monotonic()-start,3),'peak_RSS_KiB':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'solver_log_tail':(out/'solver.log').read_text(errors='replace').splitlines()[-20:],
        'scope':'Raw modular projection probe with no determinant localization. A solver completion is not an independently checked function field, normalization, or global exactness result.'}
Path(args.output).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
