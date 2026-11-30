"""Memory-conscious exact jets using source deformation and LU solves.

This computes coefficients; interpretation requires the hypotheses and bound
in primitive-denominator-bridge.md. No normalization is computed.
"""
import argparse, functools, hashlib, json, resource, time
from pathlib import Path
import sympy as s
from flint import nmod_poly, ctx
from endpoint_projection import construct
from endpoint_cartier_probe import SeriesRing

ROOT=Path(__file__).resolve().parent

class Ring(SeriesRing):
    def mul(self,a,b):
        if a.is_zero() or b.is_zero():return self.zero
        if a.is_one():return b.truncate(self.n)
        if b.is_one():return a.truncate(self.n)
        return (a*b).truncate(self.n)
    def factor(self,A):
        n=len(A);lu=[row[:] for row in A];perm=list(range(n))
        for j in range(n):
            i=next(i for i in range(j,n) if lu[i][j][0])
            lu[j],lu[i]=lu[i],lu[j];perm[j],perm[i]=perm[i],perm[j]
            inv=self.inv(lu[j][j])
            for i in range(j+1,n):
                lu[i][j]=self.mul(lu[i][j],inv)
                for k in range(j+1,n):lu[i][k]-=self.mul(lu[i][j],lu[j][k])
        return lu,perm,[self.inv(lu[j][j]) for j in range(n)]
    def solve(self,fac,b):
        lu,perm,invs=fac;n=len(b);x=[b[j] for j in perm]
        for i in range(n):x[i]-=self.dot(lu[i][:i],x[:i])
        for i in range(n-1,-1,-1):x[i]=self.mul(x[i]-self.dot(lu[i][i+1:],x[i+1:]),invs[i])
        return x

def run(args):
    ctx.threads=2
    start=time.monotonic();M=construct();seed=json.loads(Path(args.seed).read_text())
    if 'binding' in seed:seed=seed['binding']
    p=seed['prime'];target=args.precision or p**args.power
    vs=M['params']+M['unknown'];params=M['params'];xi,delta,K=params
    sub=dict(zip(params,[seed['parameters'][str(v)] for v in params]))|dict(zip(M['unknown'],seed['unknown_values']))
    assert all(int(f.subs(sub))%p==0 for f in M['F'])
    assert int(M['J'].subs(sub).det())%p==seed['J_determinant']!=0
    assert int(M['T'].subs(sub).det())%p==seed['T_determinant']!=0
    @functools.lru_cache(None)
    def terms(q):return tuple((ex,int(co.p)*pow(int(co.q),-1,p)%p) for ex,co in s.Poly(q,*vs).terms() if co)
    def evaluator(R,point):
        powers=[{0:R.one,1:x.truncate(R.n)} for x in point]
        def ev(q):
            result=R.zero
            for ex,co in terms(q):
                term=R.const(co)
                for j,e in enumerate(ex):
                    if not e:continue
                    if e not in powers[j]:powers[j][e]=powers[j][1].pow_trunc(e,R.n)
                    term=R.mul(term,powers[j][e])
                result+=term
            return result
        return ev
    def point_for(R,u):
        return [R.const(seed['parameters']['xi']),R.const(seed['parameters']['delta']),
                nmod_poly([seed['parameters']['K'],1],p)]+u
    def progress(stage,precision):
        print(json.dumps({'stage':stage,'precision':precision,'seconds':round(time.monotonic()-start,3),
              'peak_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
    R=Ring(p,1);u=[R.const(v) for v in seed['unknown_values']];precision=1
    while precision<target:
        previous=precision;precision=min(2*precision,target);R=Ring(p,precision)
        ev=evaluator(R,point_for(R,u));rhs=[-ev(q) for q in M['F']];del ev
        assert all(q.truncate(previous).is_zero() for q in rhs)
        small=Ring(p,precision-previous);ev=evaluator(small,point_for(small,u))
        fac=small.factor([[ev(q) for q in row] for row in M['J'].tolist()]);del ev
        corr=small.solve(fac,[q.right_shift(previous) for q in rhs]);del fac,rhs
        u=[x+y.left_shift(previous) for x,y in zip(u,corr)];del corr
        ev=evaluator(R,point_for(R,u));assert all(ev(q).is_zero() for q in M['F']);del ev
        if precision>=1024:progress('verified Newton lift',precision)
    R=Ring(p,target);point=point_for(R,u);ev=evaluator(R,point)
    fac=R.factor([[ev(q) for q in row] for row in M['J'].tolist()])
    def solve_checked(rhs):
        sol=R.solve(fac,rhs)
        for row,value in zip(M['J'].tolist(),rhs):assert R.dot([ev(q) for q in row],sol)==value
        return sol
    vx=solve_checked([-ev(q.diff(xi)) for q in M['F']])
    vd=solve_checked([-ev(q.diff(delta)) for q in M['F']])
    sv=solve_checked([ev(q) for q in M['source']]+[R.zero])
    rho=R.mul(vx[6],vd[7])-R.mul(vd[6],vx[7])
    assert int(rho[0])==seed['volume_density']
    progress('verified coordinate and source solves',target)
    # Differentiate J sv = (A_src,0) along the two parameter directions.
    # Hessians are contracted on demand: no matrix of long Hessian series.
    def mixed(par,velocity):
        v=[R.const(q==par) for q in params]+velocity
        rhs=[]
        for row,q in enumerate(M['F']):
            src=M['source'][row] if row<7 else s.Integer(0)
            value=R.dot([ev(src.diff(x)) for x in vs],v)
            for j,w in enumerate(M['unknown']):
                grad=R.dot([ev(q.diff(w,x)) for x in vs],v)
                value-=R.mul(grad,sv[j])
            rhs.append(value)
        return solve_checked(rhs)[6:]
    vxL,vxz=vx[6:];vdL,vdz=vd[6:]
    sx=mixed(xi,vx);del vx;progress('verified mixed xi solve',target)
    sd=mixed(delta,vd);del vd,sv,fac,ev;progress('verified mixed delta solve',target)
    # The matching endpoint motion is -(sv_L,sv_z), so its divergence
    # is computed by the inverse two-by-two endpoint coordinate matrix.
    required=point[2].pow_trunc(3,target)*pow(2*seed['parameters']['xi']**3,-1,p)
    omega=R.mul(rho,required)+R.mul(vdz,sx[0])-R.mul(vxz,sd[0])-R.mul(vdL,sx[1])+R.mul(vxL,sd[1])
    coefficients={str(r):int(omega[p**r-1]) for r in range(1,30) if p**r<=target}
    # Small known-answer binding to the independently checked p=1009 run.
    if p==1009 and seed['unknown_values']==[100,474,850,196,649,785,2,804] and target>=1009:
        assert coefficients['1']==767
        assert [int(omega[i]) for i in range(8)]==[850,428,995,163,389,945,262,600]
    report={'prime':p,'parameters':seed['parameters'],'point':seed['unknown_values'],
        'precision':target,'FLINT_threads':2,'coefficients_at_p_power_minus_one':coefficients,
        'omega_first_coefficients':[int(omega[i]) for i in range(min(8,target))],
        'checks':{'exact_target_equations_at_center':'PASS','unit_J_and_T':'PASS',
                  'implicit_equations_at_every_Newton_step':'PASS','all_five_linear_solve_residuals':'PASS',
                  'source_deformation_coordinate_volume':'PASS'},
        'elapsed_seconds':round(time.monotonic()-start,3),
        'peak_RSS_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'scope':'Exact local coefficients. Characteristic-zero use requires the degree/denominator argument and a nonzero coefficient at p^r greater than its certified pole-degree bound.'}
    Path(args.output).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--seed',default=str(ROOT/'denominator-probe-seed.json'))
    ap.add_argument('--power',type=int,default=1);ap.add_argument('--precision',type=int)
    ap.add_argument('--output',required=True);ap.add_argument('--memory-gib',type=int,default=3)
    args=ap.parse_args();resource.setrlimit(resource.RLIMIT_AS,(args.memory_gib*1024**3,)*2);run(args)
