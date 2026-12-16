"""Direct Newton check on the fixed sextic for the marks 1, 1, 0.

Reconstruct a high precision point independently of the census and the
formula for its obstruction. Coefficients are in an unramified degree-8
extension. The last axis of every array is the ascending power basis.
"""
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp

from cyclic_elliptic_branch import root
from cyclic_elliptic_drop import solve, check_identity
from small_denominator_bound import polynomial


POLY = [1,-1,0,2,0,-1,1,1,1]
RED = np.zeros((15,8),np.int64)
RED[:8] = np.eye(8,dtype=np.int64)
for i in range(8,15):
    RED[i] = np.r_[0,RED[i-1,:-1]]-RED[i-1,-1]*np.array(POLY[:-1])
TABLE = RED[np.add.outer(np.arange(8),np.arange(8))]
assert np.max(np.abs(TABLE))==21
ONE, S = RED[:2]
K = np.array([3,0,4,3,3,4,4,1])
A = np.array([0,0,3,3,1,1,1,3])
M = np.array([1,2,1,2,3,1,0,3])
# Kronecker substitution. Sixth powers of the quartic numerators have
# total degree at most 24 and z degree at most 12.
IDX = [i+25*l for l in range(3) for i in range(5-l)]
CUBIC = [(1,0),(0,1),(1,1),(2,1),(0,2),(1,2)]


def mulmatrix(y,n):
    return (y@TABLE.reshape(8,64)).reshape(*y.shape[:-1],8,8)%n


def prod(x,y,n):
    return (x@mulmatrix(y,n))%n


def model(params,n):
    s,k,a = params
    h = k-s-a
    d = -2*M
    e = -pow(2,-1,n)*ONE-prod(s,k,n)
    # F=z^3+(a*x+h)z^2+(d*x*(x-1)+e)z+s*x/2.
    C = np.array([s*pow(2,-1,n),e,-d,d,h,a])%n
    # B consists of six quartic numerators. The column order is
    # 1..x^4, z..z*x^3, z^2..z^2*x^2.
    B = np.zeros((6,12,8),np.int64)
    B[0,3] = B[1,4] = B[2,8] = ONE
    B[0,1] = B[1,2] = B[2,6] = -ONE
    B[3,1] = B[3,2] = B[4,6] = B[4,7] = -s
    B[3,6] = B[3,7] = B[4,10] = B[4,11] = ONE
    B[5,0], B[5,2] = -e,e
    B[5,5], B[5,7] = -h,h
    B[5,9], B[5,11] = -ONE,ONE
    return C,B%n


def initial():
    x,z,t = sp.symbols("x z t")
    P = sum(int(c)*t**i for i,c in enumerate(POLY))
    assert sp.Poly(P,t,modulus=5).is_irreducible
    s,k,a,m = [sum(int(c)*t**i for i,c in enumerate(v)) for v in [S,K,A,M]]
    r = x**3-x
    H = k-s+a*(x-1)
    D = -2*m*x*(x-1)-3-s*k
    F = z**3+H*z**2+D*z+3*s*x
    U = (x+1)*(z**2+H*z+D)+3*x**4+m*x**3+(3-m)*x
    W = 3*sp.rem(U**2-x**4*U+r*x**3-6*x**5*r,F,z)
    _,B = model([S,K,A],5)
    mat = mulmatrix(B,5).transpose(1,3,0,2).reshape(96,48)
    w = []
    for y in (x*r,r,U,3*r,W,sp.Integer(0)):
        T = sp.Poly(sp.rem(y,P,t),x,z,t,modulus=5)
        assert all(i+j<=4 and j<=2 for i,j,l in T.monoms())
        out = np.array([int(T.nth(i,j,l))%5 for j in range(3)
                        for i in range(5-j) for l in range(8)])
        rank,sol = solve(mat,out)
        assert rank==48 and sol is not None
        w.append(sol.reshape(6,8))
    return np.vstack([*w,S,K,A])


def multiply(rows,n):
    term = np.array([ONE])
    for row in rows:
        out = np.zeros((len(term)+52,8),np.int64)
        for shift,mat in zip(IDX,row):
            out[shift:shift+len(term)] += term@mat
        term = out%n
    return term


def reduce_cubic(numerator,C,n):
    F = np.zeros((325,8),np.int64)
    F[:len(numerator)] = numerator
    F = F.reshape(13,25,8)
    for h in range(12,2,-1):
        for (dx,dz),mat in zip(CUBIC,mulmatrix(C,n)):
            F[h-3+dz,dx:] -= (F[h,:25-dx]%n)@mat
    return np.vstack([F[j,:25-j] for j in range(3)])%n


def equations(w,N):
    """Substitute in 7F from instance.rec and divide by five after reduction."""
    n = 5*N
    assert n<=5**10
    C,B = model(w[36:],n)
    basis = mulmatrix(B,n).transpose(0,2,1,3).reshape(48,96)
    V = (w[:36].reshape(6,48)%n)@basis%n
    u,q,v,A,B,C0 = V.reshape(6,12,8)
    j = root(-1,2,n)
    coords = np.array([u,v,q-5*B,j*(u+5*A),j*q,-j*(v+5*C0)])%n
    Y = mulmatrix(coords,n)
    F = np.zeros((313,8),np.int64)
    for powers,c in polynomial.items():
        F += c*multiply((row for row,times in zip(Y,powers) for _ in range(times)),n)
    out = reduce_cubic(F,C,n)
    assert not (out%5).any()
    return out//5


def jacobian(w,n=5,delta=5):
    # Central differences on integral polynomials. Error is O(delta^2).
    assert delta*delta%n==0
    out = []
    for k in range(len(w)):
        h = np.zeros_like(w)
        h[k] = delta*ONE
        diff = (equations(w+h,n*delta)-equations(w-h,n*delta))%(n*delta)
        assert not (diff%delta).any()
        out.append(diff//delta*pow(2,-1,n)%n)
    return np.stack(out,axis=1)


def echelon(M):
    M = M%5
    rows = list(range(len(M)))
    cols = []
    H = np.eye(len(M),dtype=np.int64)[:,:,None]*ONE
    Y = np.concatenate([M,H],axis=1)
    for j in range(M.shape[1]):
        h = len(cols)
        inds = np.flatnonzero(Y[h:,j].any(axis=-1))
        if not len(inds):
            continue
        r = h+inds[0]
        rows[h],rows[r] = rows[r],rows[h]
        Y[[r,h]] = Y[[h,r]]
        inv = solve(mulmatrix(Y[h,j],5).T,ONE)[1]
        Y[h] = prod(Y[h],inv,5)
        y = Y[:,j].copy()
        y[h] = 0
        Y = (Y-(mulmatrix(y,5).transpose(0,2,1)@Y[h].T).transpose(0,2,1))%5
        cols.append(j)
    return rows[:len(cols)],cols,Y


def inverse(M):
    rows,cols,Y = echelon(M)
    n = len(M)
    assert len(cols)==n and M.shape[1]==n
    return Y[:,n:]


def dot(mat,x):
    body = mulmatrix(mat,5).transpose(0,3,1,2).reshape(8*len(mat),-1)
    return (body@x.flatten()).reshape(-1,8)%5


def reconstruct():
    w = initial()
    assert not equations(w,5).any()
    jac0 = jacobian(w)
    r,c,_ = echelon(jac0)
    assert len(c)==33
    free = [i for i in range(len(w)) if i not in c]
    XX = inverse(jac0[r][:,c])

    def lift(w,h):
        w = w.copy()
        for d in range(1,h):
            err = equations(w,5**(d+1))[r]
            assert not (err%5**d).any()
            w[c] += 5**d*dot(XX,(-err)//5**d)
        err = equations(w,5**h)
        assert not err[r].any()
        return w,err

    w,e = lift(w,6)
    assert not (e%5**5).any()
    columns = []
    for i in free:
        y = w.copy()
        y[i] += 5*ONE
        _,f = lift(y,6)
        assert not (f%5**5).any()
        columns.append((f-e)//5**5)
    reduced = np.stack(columns,axis=1)%5
    ridx,cidx,_ = echelon(reduced)
    assert len(cidx)==3
    YY = inverse(reduced[ridx][:,cidx])
    fc = [free[i] for i in cidx]
    for d in range(1,5):
        w,err = lift(w,d+5)
        assert not (err%5**(d+4)).any()
        w[fc] += 5**d*dot(YY,-err[ridx]//5**(d+4))
    w,err = lift(w,9)
    assert not err.any()
    return w%5**9,r+ridx,c+fc


def divisors(Y,depth):
    """Eliminate a pivot of least valuation by integral operations."""
    assert Y.shape[0]==Y.shape[1]
    n = 5**depth
    X = Y%n
    vals = []
    for h in range(len(X)):
        P = X[h:,h:]
        D = 1
        while not (P%(5*D)).any():
            D *= 5
            assert D<n
        i,j = np.argwhere((P%(5*D)).any(axis=-1))[0]+h
        X[[h,i]] = X[[i,h]]
        X[:,[h,j]] = X[:,[j,h]]
        v = P[0,0]//D
        u = solve(mulmatrix(v,5).T,ONE)[1]
        for _ in range(depth):
            err = prod(u,v,n)
            if not (err-ONE).any():
                break
            u = prod(u,2*ONE-err,n)
        assert not (prod(u,v,n)-ONE).any()
        vals.append(D)
        P[0] = prod(P[0],u,n)
        for i in range(1,len(P)):
            P[i] = (P[i]-prod(P[0],P[i,0]//D,n))%n
        assert not P[1:,0].any()
    return vals


def projection(w,r):
    # A unit minor of selected coefficient functionals on H^0(L^6).
    C,B = model(w[36:],5)
    Y = mulmatrix(B,5)
    cols = []
    for seq in combinations_with_replacement(range(6),6):
        term = multiply((Y[a] for a in seq),5)
        cols.append(reduce_cubic(term,C,5)[r])
    rows,pivots,_ = echelon(np.stack(cols,axis=1))
    assert len(pivots)==36


def regular(w):
    # Smoothness by the three partials times the six quadratic monomials.
    assert not (w[36:]%5-np.array([S,K,A])).any()
    assert not ((prod(M,M,5)-3*ONE)%5).any()
    C,_ = model(w[36:],5)
    F = dict(zip(CUBIC,C))
    F[0,3] = ONE
    derivs = [{(u-1,v):u*c for (u,v),c in F.items() if u},
              {(u,v-1):v*c for (u,v),c in F.items() if v},
              {(u,v):(3-u-v)*c for (u,v),c in F.items() if u+v<3}]
    def mons(n):
        return [(i,j) for i in range(n+1) for j in range(n-i+1)]
    mat = np.array([[d.get((u-x,v-y),0*ONE) for u,v in mons(4)]
                    for d in derivs for x,y in mons(2)])
    assert len(echelon(mat)[1])==15
    # The generic pencil is well-defined and all four designated fibers
    # have distinct geometric roots. Check the affine cubic discriminants.
    assert ((prod(A,A,5)+8*M)%5).any()
    for x in (-1,0,1):
        h,d,e = C[4]+x*C[5],C[1]+x*C[2]+x*x*C[3],x*C[0]
        def times(*args):
            y = ONE
            for u in args:
                y = prod(y,u,5)
            return y
        disc = (times(h,h,d,d)-4*times(d,d,d)-4*times(h,h,h,e)
                -27*times(e,e)+18*times(h,d,e))
        assert (disc%5).any()


if __name__=="__main__":
    check_identity()
    w,r,c = reconstruct()
    regular(w)
    assert not equations(w,5**9).any()
    projection(w,r)
    assert divisors(jacobian(w,3125,125)[r][:,c],5)==[1]*33+[625]*3
    assert divisors(w[:36].reshape(6,6,8),5)==[1,1,1,1,25,625]
    print("All 72 coefficients vanish for 7F modulo",5**10)
    print("Section projection rank 36. Jacobian valuations 0 (33), 4 (3).")
    print("Divided frame valuations 0, 0, 0, 0, 2, 4.")
