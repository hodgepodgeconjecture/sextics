"""Lift monomial smooth conics and project their quadratic obstruction."""
from paired_plane_audit import F, coords, p, rank, DomainMatrix, sp, Counter, sys
# In the affine chart t=1, index the restricted sections by their power of s.
from math import prod
terms=sp.Poly(F,*coords).terms()
weights=(1,2,1,0,0,2)
def coeffs(scale,deriv=()):
    out=[0]*13
    for powers,c in terms:
        powers=list(powers)
        for i in deriv:
            c*=powers[i]
            powers[i]-=1
            if not c:break
        if not c:continue
        i=sum(a*b for a,b in zip(weights,powers))
        out[i]=(out[i]+int(c)*prod(pow(a,b,p) for a,b in zip(scale,powers)))%p
    return out
def check(row):
    d,e,h=row[6:9]
    assert row[9:14]==[1,0,0,0,0]
    j=-pow(row[-1],-1,p)%p
    scale=[1,1,d,j,h*j,e]
    assert not any(coeffs(scale))
    grads=[coeffs(scale,(i,)) for i in range(6)]
    col=[(i,k) for i in range(6) for k in range(3)]
    J=[[grads[i][n-k] if n>=k else 0 for i,k in col] for n in range(13)]
    assert rank(J)==12 and not any(J[9])
    # Free coefficients of w, y, a and b in their displayed monomials.
    idx=[col.index((i,weights[i])) for i in (2,3,4,5)]
    lift=rank([[J[n][i] for i in idx] for n in (0,5,6,12)])
    K=DomainMatrix.from_Matrix(sp.Matrix(J)).convert_to(sp.GF(p)).nullspace().to_Matrix()
    H=[[coeffs(scale,(i,j))[9-k-l] for j,l in col] for i,k in col]
    Hess=K*sp.Matrix(H)*K.T
    return lift,rank(Hess.tolist())
if __name__=='__main__':
    print(Counter(check(row) for line in sys.stdin if (row:=list(map(int,line.split())))[:6]==[0,2,1,5,3,4]))
