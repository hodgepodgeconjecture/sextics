"""Reproduce the bounded rational-endpoint screen over F67.
Stops at the first verified fiber with singular discriminant multiplication.
"""
import argparse,json,random,subprocess,sys,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--vary-L',action='store_true');p.add_argument('--maximum',type=int,default=84);p.add_argument('--output',default=str(Path(__file__).with_name('sheet-fiber-screen.json')));args=p.parse_args()
assert args.maximum>0
prime=67;kap=5*pow(7,-1,prime)%prime
levels=range(1,prime) if args.vary_L else [2]
pairs=[(L,x,z) for L in levels for x in range(1,prime) for z in range(prime)
       if (x**6+2+L**6+z*z+kap*z)%prime==0 and (2*z+kap)%prime]
random.Random(17).shuffle(pairs)
records=[]
with tempfile.TemporaryDirectory(prefix='sheet-fibers-') as directory:
 for L,x,z in pairs[:args.maximum]:
  path=Path(directory)/f'{L}-{x}-{z}.json'
  subprocess.run([sys.executable,str(Path(__file__).with_name('sheet_discriminant_audit.py')),
                  '--xi',str(x),'--L',str(L),'--z',str(z),'--output',str(path)],check=True,timeout=60,stdout=subprocess.DEVNULL)
  row=json.loads(path.read_text());records.append(row)
  print({'L':L,'xi':x,'z':z,'discriminant_rank':row.get('discriminant_rank'),'status':row.get('status','checked')},flush=True)
  if row.get('discriminant_rank',120)<120:break
report={'prime':prime,'fixed_K_L':[1,None if args.vary_L else 2],'random_seed':17,'maximum_fibers':min(args.maximum,len(pairs)),
        'eligible_endpoints':len(pairs),'fibers':records,
        'scope':'Finite modular rational endpoint-fiber screen only. Extension-field endpoints and a characteristic-zero discriminant divisor have not been analyzed.'}
Path(args.output).write_text(json.dumps(report,indent=2)+'\n')
