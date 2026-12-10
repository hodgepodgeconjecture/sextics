"""Exact finite-jet screen of affine fields projected to tangent currents.

The family is U=(P I-L J)*l with all ten entries of l affine linear
in the ten framed coordinates. It is not all rational currents.
"""
import argparse,json,time
from pathlib import Path
import numpy as np
import sympy as s
from frame_polynomial_reduction import build
from line_exactness import inverse

ROOT=Path(__file__).resolve().parent

class Jet:
    prime=13
    def __init__(self,value=0):
        if isinstance(value,Jet):self.a=value.a;return
        if isinstance(value,np.ndarray):self.a=value%self.prime;return
        self.a=np.zeros(len(self.exps),dtype=np.int64);self.a[0]=int(value)%self.prime
    @classmethod
    def setup(cls,degree):
        cls.exps=[(i,j,d-i-j) for d in range(degree+1) for i in range(d+1) for j in range(d-i+1)]
        cls.index={e:i for i,e in enumerate(cls.exps)}
        pairs=[(i,j,cls.index[tuple(a+b for a,b in zip(e,f))])
               for i,e in enumerate(cls.exps) for j,f in enumerate(cls.exps) if sum(e)+sum(f)<=degree]
        cls.left=np.array([t[0] for t in pairs]);cls.right=np.array([t[1] for t in pairs]);cls.out=np.array([t[2] for t in pairs])
        cls.degree=degree
    def __add__(self,b):return Jet(self.a+Jet(b).a)
    __radd__=__add__
    def __neg__(self):return Jet(-self.a)
    def __sub__(self,b):return self+-Jet(b)
    def __rsub__(self,b):return Jet(b)+-self
    def __mul__(self,b):
        if not isinstance(b,Jet):return Jet(self.a*(int(b)%self.prime))
        # At p=13 each summand <=144 and each coefficient has <=120 pairs
        # at degree seven, far below exact integer representation in float64.
        values=self.a[self.left]*b.a[self.right]
        return Jet(np.bincount(self.out,weights=values,minlength=len(self.exps)).astype(np.int64))
    __rmul__=__mul__
    def inv(self):
        c=pow(int(self.a[0]),-1,self.prime);h=Jet(1)-self*c;term=Jet(1);out=Jet(1)
        for _ in range(self.degree):term=term*h;out=out+term
        return out*c
    def __truediv__(self,b):return self*Jet(b).inv()
    def __eq__(self,b):return np.array_equal(self.a,Jet(b).a)
    def __bool__(self):return bool(np.any(self.a))
    def diff(self,j):
        out=np.zeros(len(self.exps),dtype=np.int64)
        for i,e in enumerate(self.exps):
            if e[j]:
                ee=list(e);ee[j]-=1;out[self.index[tuple(ee)]]+=int(self.a[i])*e[j]
        return Jet(out)

def zeros(n,m):return [[Jet(0) for _ in range(m)] for _ in range(n)]
def eye(n):return [[Jet(int(i==j)) for j in range(n)] for i in range(n)]
def add(A,B):return [[a+b for a,b in zip(ar,br)] for ar,br in zip(A,B)]
def scale(A,c):return [[a*c for a in row] for row in A]
def mm(A,B):return [[sum((a*b for a,b in zip(row,col)),Jet(0)) for col in zip(*B)] for row in A]
def trace(A):return sum((row[i] for i,row in enumerate(A)),Jet(0))
def invdet(A):
    n=len(A);a=[list(row)+e for row,e in zip(A,eye(n))];det=Jet(1)
    for j in range(n):
        k=next(i for i in range(j,n) if a[i][j].a[0])
        if k!=j:a[k],a[j]=a[j],a[k];det=-det
        q=a[j][j];det=det*q;qi=q.inv();a[j]=[v*qi for v in a[j]]
        for i in range(n):
            if i==j:continue
            q=a[i][j];a[i]=[u-q*v for u,v in zip(a[i],a[j])]
    return [row[n:] for row in a],det

def compiled(M):
    xs=M['xs'];sigma=M['sigma'];Q=M['Q'];J=Q.jacobian(xs);C=M['K'];A=M['source']
    def poly(q):
        out=[]
        for e,c in s.Poly(q.subs(sigma,0),*xs).terms():
            n,d=s.fraction(c);v=int(n)*pow(int(d),-1,13)%13
            if v:out.append((v,tuple(e)))
        return out
    def matrix(A):return [[poly(a) for a in row] for row in A.tolist()]
    return dict(Q=matrix(Q),J=matrix(J),C=matrix(C),A=matrix(A),
        CJ=[matrix(C.diff(x)) for x in xs],JJ=[matrix(J.diff(x)) for x in xs],
        AJ=matrix(A.jacobian(xs)),Cs=matrix(C.diff(sigma)))

def evaluator(point):
    monomials={(0,)*10:Jet(1)}
    def monomial(e):
        if e not in monomials:
            j=next(j for j,v in enumerate(e) if v);ee=list(e);ee[j]-=1
            monomials[e]=monomial(tuple(ee))*point[j]
        return monomials[e]
    def matrix(A):return [[sum((c*monomial(e) for c,e in a),Jet(0)) for a in row] for row in A]
    return matrix

def rank_with_pivots(matrix,p=13):
    a=np.array(matrix,dtype=np.int64)%p;row=0;pivots=[]
    for col in range(a.shape[1]):
        nz=np.flatnonzero(a[row:,col])
        if not len(nz):continue
        k=row+int(nz[0]);a[[row,k]]=a[[k,row]]
        a[row]=a[row]*pow(int(a[row,col]),-1,p)%p
        for i in range(a.shape[0]):
            if i!=row and a[i,col]:a[i]=(a[i]-a[i,col]*a[row])%p
        pivots.append(col);row+=1
        if row==a.shape[0]:break
    return row,pivots,a

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=7)
    ap.add_argument('--output',type=Path);ap.add_argument('--check-prefix',type=Path);args=ap.parse_args()
    assert 1<=args.degree<=10
    start=time.monotonic();Jet.setup(args.degree)
    # Check a product with an independent exponent convolution.
    a=np.arange(len(Jet.exps),dtype=np.int64)%13;b=(2*a+1)%13
    expected=np.zeros(len(a),dtype=np.int64)
    for i,e in enumerate(Jet.exps):
        for j,f in enumerate(Jet.exps):
            ef=tuple(x+y for x,y in zip(e,f))
            if ef in Jet.index:expected[Jet.index[ef]]+=a[i]*b[j]
    assert np.array_equal((Jet(a)*Jet(b)).a,expected%13)
    M=build();comp=compiled(M);seed=[1,0,0,1,1,8,4,10,2,7]
    point=[Jet(v) for v in seed]
    for k,j in enumerate([7,8,9]):
        e=[0]*3;e[k]=1;v=np.zeros(len(Jet.exps),dtype=np.int64);v[Jet.index[tuple(e)]]=1
        point[j]=point[j]+Jet(v)
    for iteration in range((args.degree+1).bit_length()+1):
        ev=evaluator(point);q=ev(comp['Q']);J=ev(comp['J']);Ji,_=invdet([row[:7] for row in J])
        correction=mm(Ji,q)
        for i in range(7):point[i]=point[i]-correction[i][0]
    ev=evaluator(point);q=ev(comp['Q']);assert all(not r[0] for r in q)
    print('Incidence jet checked',len(Jet.exps),'coefficients per coordinate',flush=True)
    C=ev(comp['C']);Ci,P=invdet(C);adj=scale(Ci,P)
    DS=zeros(6,7);DT=zeros(6,7)
    for i in range(6):DS[i][i]=Jet((6-i)*pow(6,-1,13));DT[i][i+1]=Jet((i+1)*pow(6,-1,13))
    orbit=[[int(v)%13 for v in row] for row in M['orbit'].tolist()]
    O=[[Jet(v) for v in row] for row in inverse(orbit,13)]
    def operator(adj):
        us=mm(adj,DS);ut=mm(adj,DT)
        b=mm(O,[ [Jet(0)]*7,[Jet(0)]*7,us[5],ut[5]])
        L=zeros(10,7)
        for i,row in enumerate(M['row_indices']):
            for a in range(7):
                L[2*row][a]=us[i][a]-point[2*row]*b[0][a]-point[2*row+1]*b[2][a]
                L[2*row+1][a]=ut[i][a]-point[2*row]*b[1][a]-point[2*row+1]*b[3][a]
        return L,b
    L,bmap=operator(adj);btr=[bmap[0][a]+bmap[3][a] for a in range(7)]
    J=ev(comp['J']);A=ev(comp['A']);AJ=ev(comp['AJ'])
    assert mm(J,L)==scale(eye(7),P)
    divL=[Jet(0) for _ in range(7)];Pj=[]
    for j in range(10):
        cj=ev(comp['CJ'][j]);tr=trace(mm(Ci,cj));Pj.append(P*tr)
        adjj=scale(add(scale(Ci,tr),scale(mm(mm(Ci,cj),Ci),-1)),P)
        Lj,bj=operator(adjj)
        for a in range(7):
            # operator(adjj) excludes differentiation of the row coordinates.
            Lj[j][a]=Lj[j][a]-bmap[0 if j%2==0 else 3][a]
            divL[a]=divL[a]+Lj[j][a]
    Ps=P*trace(mm(Ci,ev(comp['Cs'])))
    residual=Ps+sum((divL[a]*A[a][0] for a in range(7)),Jet(0))
    residual=residual+sum((L[i][a]*AJ[a][i] for i in range(10) for a in range(7)),Jet(0))
    residual=residual+21*sum((btr[a]*A[a][0] for a in range(7)),Jet(0))
    assert residual.a[0]==2
    Pi=add(scale(eye(10),P),scale(mm(L,J),-1));assert mm(J,Pi)==zeros(7,10)
    divPi=[]
    for j in range(10):
        jj=ev(comp['JJ'][j])
        d=Pj[j]-sum((divL[a]*J[a][j] for a in range(7)),Jet(0))
        d=d-sum((L[i][a]*jj[a][i] for i in range(10) for a in range(7)),Jet(0))
        d=d-21*sum((btr[a]*J[a][j] for a in range(7)),Jet(0))
        divPi.append(d)
    # Independent intrinsic divergences in the three free coordinates.
    minorinv,minor=invdet([row[:7] for row in J]);minori=minor.inv()
    low=np.array([sum(e)<args.degree for e in Jet.exps])
    for j in range(10):
        direct=sum(((Pi[row][j]*minori).diff(k) for k,row in enumerate([7,8,9])),Jet(0))*minor
        assert np.all((direct-divPi[j]).a[low]==0)
    # Independently differentiate P/m along the actual source deformation.
    W=mm(minorinv,A)+[[Jet(0)] for _ in range(3)]
    source_minor=zeros(7,7)
    for j in range(10):source_minor=add(source_minor,scale([r[:7] for r in ev(comp['JJ'][j])],W[j][0]))
    source_minor=add(source_minor,scale([r[:7] for r in AJ],-1))
    density_derivative=(Ps+sum((Pj[j]*W[j][0] for j in range(10)),Jet(0))
                        -P*trace(mm(minorinv,source_minor)))*minori
    V=mm(L,A)
    current_divergence=sum(((V[row][0]*minori).diff(k) for k,row in enumerate([7,8,9])),Jet(0))
    assert np.all((residual*minori-density_derivative-current_divergence).a[low]==0)
    columns=[];names=[]
    for j in range(10):
        columns.append(divPi[j].a);names.append([j,None])
        for k in range(10):
            columns.append((point[k]*divPi[j]+Pi[k][j]).a);names.append([j,k])
    matrix=np.stack(columns,axis=1);aug=np.column_stack((matrix,residual.a))
    rank,pc,_=rank_with_pivots(matrix);arank,pa,reduced=rank_with_pivots(aug)
    kernel_dimension=110-rank
    report={'prime':13,'total_jet_degree':args.degree,'jet_coefficients':len(Jet.exps),
        'candidate':'U=(P*I-L*J)*l, l an arbitrary affine ambient vector field',
        'unknown_constant_coefficients':110,'coefficient_rank':rank,'augmented_rank':arank,
        'modular_kernel_dimension':kernel_dimension,'source_constant_coefficient':int(residual.a[0]),
        'checks':{'independent_jet_multiplication':'PASS','all_incidence_jet_equations':'PASS',
            'normal_operator_identity_JL_PI':'PASS','tangency_of_all_projector_columns':'PASS',
            'independent_intrinsic_divergence_all_columns':'PASS','independent_source_current_identity':'PASS'},
        'intrinsic_derivative_check_maximum_degree':args.degree-1,
        'seconds':round(time.monotonic()-start,3),
        'scope':'Finite jet test of this 110-parameter family only. A modular rank gap with non-full coefficient rank does not by itself exclude characteristic-zero coefficients with bad denominators.'}
    if arank>rank and rank==110:
        report['conclusion']='Full coefficient rank and larger augmented rank give a characteristic-zero exclusion of this specified constant-coefficient family, by a nonzero augmented minor on the smooth lifted branch.'
        report['grading_corollary']='The checked central mu3 grading extends the exclusion to every l of total polynomial degree at most three: only its degree-one part can contribute to the grade-one residual R.'
    elif arank>rank:report['conclusion']='No solution with coefficients integral at 13 in this family; characteristic-zero exclusion needs a certified upper rank bound or denominator analysis.'
    else:report['conclusion']='This jet is consistent; a global rational identity remains unproved.'
    if rank==110 and arank==111:
        _,rows,_=rank_with_pivots(matrix.T)
        square=matrix[rows,:].copy();det=1
        for j in range(110):
            k=next(i for i in range(j,110) if square[i,j])
            if k!=j:square[[j,k]]=square[[k,j]];det=-det
            pivot=int(square[j,j]);det=det*pivot%13
            square[j]=square[j]*pow(pivot,-1,13)%13
            for i in range(j+1,110):square[i]=(square[i]-square[i,j]*square[j])%13
        assert det!=0
        equations=np.column_stack((aug.T,np.array([0]*110+[1],dtype=np.int64)))
        _,wp,rr=rank_with_pivots(equations)
        dual=np.zeros(len(Jet.exps),dtype=np.int64)
        for i,j in enumerate(wp):
            assert j<len(dual)
            dual[j]=rr[i,-1]
        assert np.all(dual@matrix%13==0) and int(dual@residual.a%13)==1
        report['rank_certificate']={'coefficient_minor_rows':rows,'coefficient_minor_determinant_mod13':det,
            'dual_functional':dual.tolist(),'dual_on_source':1}
    # Store the exact finite linear system for independent rank replay.
    report['linear_system']={'monomials':Jet.exps,'columns':names,'matrix':matrix.tolist(),'source':residual.a.tolist()}
    if args.check_prefix:
        old=json.loads(args.check_prefix.read_text());old_system=old['linear_system'];n=len(old_system['monomials'])
        assert old['total_jet_degree']<args.degree
        assert [list(e) for e in Jet.exps[:n]]==old_system['monomials']
        assert names==old_system['columns']
        assert matrix[:n,:].tolist()==old_system['matrix']
        assert residual.a[:n].tolist()==old_system['source']
        report['higher_precision_prefix_check']={'maximum_degree':old['total_jet_degree'],'result':'PASS'}
    output=args.output or ROOT/f'frame-projected-current-degree{args.degree}.json'
    # The complete finite matrix is retained compactly; prose and stdout
    # carry the readable summary.
    output.write_text(json.dumps(report,separators=(',',':'))+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ['linear_system','rank_certificate']},indent=2))

if __name__=='__main__':main()
