"""Reusable exact jets of the established framed tangent-current operator.

This adds an interface for new searches without changing earlier records.
All arithmetic is modulo 13; identities in the source model are exact.
"""
import numpy as np
from frame_polynomial_reduction import build
from frame_projected_current_probe import (Jet,zeros,eye,add,scale,mm,trace,
                                          invdet,compiled,evaluator)
from line_exactness import inverse

def current_jets(degree,verbose=True):
    Jet.setup(degree);M=build();comp=compiled(M)
    point=[Jet(v) for v in [1,0,0,1,1,8,4,10,2,7]]
    for k,j in enumerate([7,8,9]):
        e=[0]*3;e[k]=1;v=np.zeros(len(Jet.exps),dtype=np.int64)
        v[Jet.index[tuple(e)]]=1;point[j]=point[j]+Jet(v)
    for iteration in range((degree+1).bit_length()+1):
        ev=evaluator(point);q=ev(comp['Q']);J=ev(comp['J'])
        Ji,_=invdet([row[:7] for row in J]);correction=mm(Ji,q)
        for i in range(7):point[i]=point[i]-correction[i][0]
    ev=evaluator(point);q=ev(comp['Q']);assert all(not row[0] for row in q)
    if verbose:print('Verified incidence jet:',len(Jet.exps),'coefficients',flush=True)
    C=ev(comp['C']);Ci,P=invdet(C);adj=scale(Ci,P)
    DS=zeros(6,7);DT=zeros(6,7)
    for i in range(6):
        DS[i][i]=Jet((6-i)*pow(6,-1,13));DT[i][i+1]=Jet((i+1)*pow(6,-1,13))
    orbit=[[int(v)%13 for v in row] for row in M['orbit'].tolist()]
    O=[[Jet(v) for v in row] for row in inverse(orbit,13)]
    def operator(adjugate):
        us=mm(adjugate,DS);ut=mm(adjugate,DT)
        b=mm(O,[[Jet(0)]*7,[Jet(0)]*7,us[5],ut[5]])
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
        Lj,_=operator(adjj)
        for a in range(7):divL[a]=divL[a]+Lj[j][a]-bmap[0 if j%2==0 else 3][a]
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
        d=d-21*sum((btr[a]*J[a][j] for a in range(7)),Jet(0));divPi.append(d)
    minorinv,minor=invdet([row[:7] for row in J]);minori=minor.inv()
    low=np.array([sum(e)<degree for e in Jet.exps])
    for j in range(10):
        direct=sum(((Pi[row][j]*minori).diff(k) for k,row in enumerate([7,8,9])),Jet(0))*minor
        assert np.all((direct-divPi[j]).a[low]==0)
    W=mm(minorinv,A)+[[Jet(0)] for _ in range(3)];source_minor=zeros(7,7)
    for j in range(10):source_minor=add(source_minor,scale([r[:7] for r in ev(comp['JJ'][j])],W[j][0]))
    source_minor=add(source_minor,scale([r[:7] for r in AJ],-1))
    density_derivative=(Ps+sum((Pj[j]*W[j][0] for j in range(10)),Jet(0))
                        -P*trace(mm(minorinv,source_minor)))*minori
    V=mm(L,A)
    current_divergence=sum(((V[row][0]*minori).diff(k) for k,row in enumerate([7,8,9])),Jet(0))
    assert np.all((residual*minori-density_derivative-current_divergence).a[low]==0)
    if verbose:print('Verified normal, tangent, intrinsic divergence and source identities',flush=True)
    return dict(model=M,point=point,Pi=Pi,divPi=divPi,residual=residual,P=P,
                minor=minor,L=L,P_gradient=Pj,checks={'incidence_equations':'PASS','normal_operator':'PASS',
                'tangency':'PASS','intrinsic_divergence':'PASS','actual_source_identity':'PASS'})
