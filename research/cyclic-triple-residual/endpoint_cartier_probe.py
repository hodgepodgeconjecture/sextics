"""Local characteristic-p exactness obstruction on the fixed repair curve.

An exact Laurent differential has zero coefficient at t^(p-1) dt. A
nonzero coefficient therefore disproves exactness in the specialized
characteristic-p function field. No characteristic-zero conclusion follows
without control of reduction of a putative primitive.
Requires python-flint==0.9.0.
"""
import argparse, hashlib, json, time
from pathlib import Path
import sympy as s
from flint import nmod_poly
from endpoint_projection import construct, bind

ROOT=Path(__file__).resolve().parent

class SeriesRing:
    def __init__(self,p,n):self.p=p;self.n=n;self.zero=nmod_poly([],p);self.one=nmod_poly([1],p)
    def const(self,x):return nmod_poly([int(x)%self.p],self.p)
    def mul(self,a,b):return (a*b).truncate(self.n)
    def inv(self,a):assert a[0];return a.inverse_series_trunc(self.n)
    def dot(self,a,b):return sum((self.mul(x,y) for x,y in zip(a,b)),self.zero)
    def mv(self,A,b):return [self.dot(row,b) for row in A]
    def mm(self,A,B):return [[self.dot(row,col) for col in zip(*B)] for row in A]
    def matrix_inverse(self,A):
        size=len(A);m=[row[:]+[self.const(i==j) for j in range(size)] for i,row in enumerate(A)]
        det=self.one
        for j in range(size):
            pivot=next(i for i in range(j,size) if m[i][j][0])
            if pivot!=j:m[j],m[pivot]=m[pivot],m[j];det=-det
            q=m[j][j];det=self.mul(det,q);qi=self.inv(q)
            m[j]=[self.mul(x,qi) for x in m[j]]
            for i in range(size):
                if i==j:continue
                q=m[i][j]
                m[i]=[x-self.mul(q,y) for x,y in zip(m[i],m[j])]
        result=[row[size:] for row in m]
        assert self.mm(A,result)==[[self.const(i==j) for j in range(size)] for i in range(size)]
        return result,det

def run(output):
    start=time.monotonic();M=construct();bd=bind(M);p=bd['prime'];target=p
    vs=M['params']+M['unknown'];xi,delta,K=M['params']
    compiled={}
    def poly(q):
        if q not in compiled:compiled[q]=[(ex,int(co.p)*pow(int(co.q),-1,p)%p) for ex,co in s.Poly(q,*vs).terms()]
        return compiled[q]
    def evaluator(R,point):
        cache={};powers=[{0:R.one,1:x} for x in point]
        def ev(q):
            if q in cache:return cache[q]
            result=R.zero
            for ex,co in poly(q):
                term=R.const(co)
                for j,n in enumerate(ex):
                    if not n:continue
                    if n not in powers[j]:powers[j][n]=point[j].pow_trunc(n,R.n)
                    term=R.mul(term,powers[j][n])
                result+=term
            cache[q]=result;return result
        return ev
    R=SeriesRing(p,1);u=[R.const(v) for v in bd['unknown_values']];precision=1
    while precision<target:
        precision=min(2*precision,target);R=SeriesRing(p,precision)
        point=[R.const(bd['parameters']['xi']),R.const(bd['parameters']['delta']),nmod_poly([bd['parameters']['K'],1],p)]+u
        ev=evaluator(R,point)
        J=[[ev(q) for q in row] for row in M['J'].tolist()];Ji,_=R.matrix_inverse(J)
        correction=R.mv(Ji,[ev(q) for q in M['F']]);u=[x-y for x,y in zip(u,correction)]
        ev=evaluator(R,point[:3]+u)
        assert all(ev(q).is_zero() for q in M['F'])
    point=point[:3]+u;ev=evaluator(R,point)
    J=[[ev(q) for q in row] for row in M['J'].tolist()];Ji,jdet=R.matrix_inverse(J)
    T=[[ev(q) for q in row] for row in M['T'].tolist()];Ti,tdet=R.matrix_inverse(T)
    rho=-R.mul(tdet,R.inv(jdet));assert int(rho[0])==bd['volume_density']
    source=R.mv(Ti,[ev(q) for q in M['source']]);grad=[ev(q) for q in M['grad']]
    cs=R.dot(grad,source)
    derivatives=[];parameter_velocities=[]
    for j,par in enumerate(M['params'][:2]):
        vel=R.mv(Ji,[-ev(q.diff(par)) for q in M['F']])
        parameter_velocities.append(vel)
        direction=[R.const(i==j) for i in range(3)]+vel
        def deriv(q):return R.dot([ev(q.diff(v)) for v in vs],direction)
        Jp=[[deriv(q) for q in row] for row in M['J'].tolist()]
        Tp=[[deriv(q) for q in row] for row in M['T'].tolist()]
        trace=lambda A,B:sum((R.mul(A[i][k],B[k][i]) for i in range(len(A)) for k in range(len(A))),R.zero)
        rhop=R.mul(rho,trace(Ti,Tp)-trace(Ji,Jp))
        sp=R.mv(Ti,[x-y for x,y in zip([deriv(q) for q in M['source']],R.mv(Tp,source))])
        csp=R.dot([deriv(q) for q in M['grad']],source)+R.dot(grad,sp)
        derivatives.append((rhop,csp))
    xi0=bd['parameters']['xi'];k3=ev(K**3)
    a=k3*pow(6*xi0**2,-1,p);ax=-k3*pow(3*xi0**3,-1,p);required=k3*pow(2*xi0**3,-1,p)
    assert source[0]==a
    vx,vd=parameter_velocities
    assert rho==R.mul(vx[6],vd[7])-R.mul(vd[6],vx[7])
    omega=R.mul(rho,required)-R.mul(derivatives[0][0],a)-R.mul(rho,ax)-R.mul(derivatives[1][0],cs)-R.mul(rho,derivatives[1][1])
    # Independent expression: original endpoint-coordinate motion divergence.
    # No derivative of det(J), det(T), or rho is used in this route.
    dep=[0,3,4,5,6,7,8];ends=[2,9,10];Q=M['F'][:7]
    def lift(v):
        result=[R.zero]*len(vs)
        for j,x in zip(dep,v):result[j]=x
        return result
    directions=[]
    for j in ends:
        v=lift(R.mv(Ti,[-ev(q.diff(vs[j])) for q in Q]));v[j]=R.one;directions.append(v)
    H=[[[ev(q.diff(v,w)) for w in vs] for v in vs] for q in Q]
    contract=lambda h,v,w:R.dot(v,R.mv(h,w))
    src=lift(source);second={};mixed=[]
    for i,v in enumerate(directions):
        rhs=[R.dot([ev(q.diff(x)) for x in vs],v)-contract(h,v,src) for q,h in zip(M['source'],H)]
        mixed.append(lift(R.mv(Ti,rhs)))
        for j,w in enumerate(directions):second[i,j]=lift(R.mv(Ti,[-contract(h,v,w) for h in H]))
    disc=M['F'][7]+delta
    dg=[ev(disc.diff(v)) for v in vs];dh=[[ev(disc.diff(v,w)) for w in vs] for v in vs]
    C=[[v[0] for v in directions],[R.dot(dg,v) for v in directions],[R.one,R.zero,R.zero]]
    Ci,cdet=R.matrix_inverse(C);assert R.mul(cdet,rho)==R.one
    motion=R.mv(Ci,[src[0],R.dot(dg,src),R.zero]);assert motion[0].is_zero()
    divergence=R.zero
    for i,v in enumerate(directions):
        Cp=[[second[i,j][0] for j in range(3)],
            [contract(dh,v,w)+R.dot(dg,second[i,j]) for j,w in enumerate(directions)],
            [R.zero]*3]
        rhs=[mixed[i][0],contract(dh,v,src)+R.dot(dg,mixed[i]),R.zero]
        dm=R.mv(Ci,[x-y for x,y in zip(rhs,R.mv(Cp,motion))]);divergence+=dm[i]
    independent=R.mul(rho,required-divergence)
    assert independent==omega
    obstruction=int(omega[p-1])
    # Universal local sanity check: exact polynomial and rational derivatives
    # have no t^(p-1) term; dt/(1+t) has coefficient one for odd p.
    unit=nmod_poly([1,1],p);rational=unit.inverse_series_trunc(p+1)
    assert int(rational.derivative()[p-1])==0
    assert int(unit.inverse_series_trunc(p)[p-1])==1
    payload=[[int(q[i]) for i in range(p)] for q in u]+[[int(omega[i]) for i in range(p)]]
    operator_value=(-obstruction)%p  # (p-1)! = -1 in F_p.
    report={'prime':p,'parameters':bd['parameters'],'curve_coordinate':'K=1+t',
        'precision':p,'point':bd['unknown_values'],'omega_first_coefficients':[int(omega[i]) for i in range(8)],
        'coefficient_t_to_p_minus_1':obstruction,
        'D_K_to_p_minus_1_of_omega_coefficient_at_point':operator_value,
        'specialized_function_field_exactness':'NONEXACT' if obstruction else 'UNDECIDED',
        'generic_characteristic_p_component_exactness':'NONEXACT' if obstruction else 'UNDECIDED',
        'checks':{'implicit_curve_equations_mod_t_to_p':'PASS','series_matrix_inverses':'PASS',
                  'volume_density_at_center':'PASS','full_series_volume_coordinate_identity':'PASS',
                  'full_series_source_binding':'PASS','independent_endpoint_divergence_all_coefficients':'PASS',
                  'exact_derivative_sanity':'PASS','logarithmic_sanity':'PASS'},
        'series_sha256':hashlib.sha256(json.dumps(payload,separators=(',',':')).encode()).hexdigest(),
        'elapsed_seconds':round(time.monotonic()-start,3),
        'scope':'A nonzero coefficient obstructs exactness on the specialized curve component and on the dominating characteristic-p incidence component through this etale point: D_K^p=0, but D_K^(p-1)(omega/dK) is nonzero here. A zero coefficient is inconclusive for this point test. No characteristic-zero or target-certificate verdict follows.'}
    Path(output).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--output',default=str(ROOT/'endpoint-cartier-probe.json'));args=ap.parse_args();run(args.output)
