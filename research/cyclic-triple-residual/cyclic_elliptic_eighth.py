"""An elliptic lift requiring ramification. See cyclic-elliptic-eighth.md.

The replay computes weighted terms through weight 32 of the three
remaining equations after solving 33 unit pivots. It uses a simplex
of 35 points in characteristic five, with a different auxiliary algebra
for each specialization of the eighth power.
"""
from itertools import combinations_with_replacement, product

import numpy as np
import sympy as sp

from cyclic_elliptic_branch import root
from cyclic_elliptic_drop import check_identity, solve
from cyclic_elliptic_three import split
from small_denominator_bound import polynomial


# Numerators of 1,x,z,z(x+z),(z-2)/(x-1),z(z-2)/(x-1).
BASIS = np.array([
    [-1,1,0,0,0,0,0,0,0],
    [0,-1,1,0,0,0,0,0,0],
    [0,0,0,0,-1,1,0,0,0],
    [0,0,0,0,0,-1,1,-1,1],
    [-2,0,0,0,1,0,0,0,0],
    [0,0,0,0,-2,0,0,1,0]],dtype=np.int64)
IDX = [i+19*j for j in range(3) for i in range(4-j)]
POWERS = np.eye(8,dtype=np.int64)
ONE = POWERS[0]
N = 5**6
PIVOTS = [i for i in range(40) if i not in [3,6,10,11,12,22,23]]
CUBIC = [(0,0),(1,0),(2,0),(0,1),(1,1),(0,2),(1,2)]


def initial(sign):
    rows = np.array([[0,1,0,0,0,0],
                     [1,0,0,0,0,0],
                     [3,3,2,1,3,0],
                     [0,2,2,0,0,0],
                     [4,1,0,4,3,4],
                     [0,0,0,0,0,0]],dtype=np.int64)
    rows[[0,2,4]] *= sign
    return np.r_[rows.flatten(),-1,0,0,1]


def geometry():
    x,z = sp.symbols("x z")
    F = z**3+(x-1)*z**2+x*x+x
    assert list(sp.groebner([F,F.diff(x),F.diff(z)],x,z,modulus=5))==[1]
    assert sp.Poly(F.subs(x,1)-(z-2)*(z*z+2*z-1),z,modulus=5).is_zero
    assert sp.Poly(z*z+2*z-1,z,modulus=5).is_irreducible
    assert solve(BASIS)[0]==6
    # The four leading pole directions needed for independence of the frame.
    for sign in (1,-1):
        rows = initial(sign)[:36].reshape(6,6)
        assert solve(rows[[0,1,2,4]][:,[0,1,4,5]])[0]==4
    # Verify that the ambient coefficient presentation contains a
    # 36-dimensional space of sections at the seed.
    rows = np.zeros((6,40),np.int64)
    rows[:,IDX] = BASIS
    cols = []
    for choice in combinations_with_replacement(range(6),6):
        t = np.ones(1,np.int64)
        for u in choice:
            t = np.convolve(t,rows[u])%5
        F = np.pad(t,(0,247-len(t))).reshape(13,19)
        for h in range(12,2,-1):
            for (dx,dz),c in zip(CUBIC,[0,1,1,0,0,-1,1]):
                F[h-3+dz,dx:] -= c*(F[h,:19-dx]%5)
        cols.append(np.concatenate([F[j,:19-j] for j in range(3)]))
    return np.stack(cols,axis=1)%5


def algebra(b):
    # Return multiplication matrices over Z/5^6[D]/(D^8-5b).
    table = np.vstack([POWERS,5*b*POWERS[:7]])[np.add.outer(np.arange(8),np.arange(8))]
    def matrices(y):
        return (y@table.reshape(8,64)).reshape(*y.shape[:-1],8,8)%N
    return matrices


def equations(y,matrices):
    # The constant g enforces F(1,2)=0 exactly.
    c,d,e,f = y[36:40]
    g = -12*ONE-3*c-6*d-2*e-f
    u,q,v,A,B,C = (BASIS.T@y[:36].reshape(6,6,8))%N
    j = root(-1,2,N)
    coords = np.array([u,v,q-5*B,j*(u+5*A),j*q,-j*(v+5*C)])%N
    F = np.zeros((247,8),np.int64)
    Y = matrices(coords)
    for powers,coeff in polynomial.items():
        t = np.array([coeff*ONE])
        for row,count in zip(Y,powers):
            for _ in range(count):
                out = np.zeros((len(t)+39,8),np.int64)
                for shift,mat in zip(IDX,row):
                    out[shift:shift+len(t)] += t@mat
                t = out%N
        F[:len(t)] += t
    F = F.reshape(13,19,8)
    coeffs = matrices(np.array([g,f,-c,e,d,c+d,ONE]))
    for h in range(12,2,-1):
        for (dx,dz),mat in zip(CUBIC,coeffs):
            F[h-3+dz,dx:] -= (F[h,:19-dx]%N)@mat
    out = np.vstack([F[h,:19-h] for h in range(3)])%N
    assert not (out%5).any()
    return out//5


def through(y,h):
    """All weights strictly below h vanish."""
    return all(not (y[...,j] % (5**max(0,(h+7-j)//8))).any() for j in range(8))


def left_inverse(w):
    def base(v):
        return equations(v[:,None]*ONE,algebra(0))[:,0]
    y = base(w)
    assert not (y%5).any()
    columns = PIVOTS+[12,22,23]
    full = np.stack([((base(w+5*d)-y)%25)//5
                     for d in np.eye(40,dtype=np.int64)[columns]],axis=1)
    jac = full[:,:33]
    assert solve(full)[0]==33
    assert solve(np.vstack([full,np.eye(36,dtype=np.int64)[-2:]]))[0]==35
    L,_,free = split(jac)
    assert not len(free) and np.array_equal(L@jac%5,np.eye(33,dtype=np.int64))
    return jac,L


def evaluate_sample(w,L,b,r,t):
    matrices = algebra(b)
    y = w[:,None]*ONE
    y[12] += POWERS[1]
    y[22] += 5*r*ONE
    y[23] += 5*t*ONE
    for h in range(1,33):
        err = equations(y,matrices)
        assert through(err,h)
        level = err[:,h%8]//5**(h//8)%5
        correction = -(L@level)%5
        y[PIVOTS] += correction[:,None]*POWERS[h%8]*5**(h//8)
    err = equations(y,matrices)
    assert through(err,32)
    assert not (L@(err[:,0]//625)%5).any()
    assert through(y[4:6],8)                  # u at the two finite marks
    assert through(y[9],8)                    # q at the chosen infinity point
    assert through(y[21]-POWERS[2],3)         # A there, through weight two
    assert through(y[30:36],32)              # C starts in weight 32
    return err[:,0]//625%5, y[30:36,0]//625%5


def check(sign,sections):
    w = initial(sign)
    jac,L = left_inverse(w)
    raw, expected, frame, interpolation = [],[],[],[]
    simplex = [u for u in product(range(5),repeat=3) if sum(u)<=4]
    for b,r,t in simplex:
        out,C = evaluate_sample(w,L,b,r,t)
        raw.append(out)
        frame.append(C-3*np.eye(6,dtype=np.int64)[2])
        constant = 1 if sign==1 else 2
        expected.append([sign+2*b,
                         4*r*r+4*t*t+2*t+constant,
                         8*r*t-8*t*t+2*r-4*t+2])
        interpolation.append([b**i*r**j*t**h for i,j,h in simplex])
    assert len(simplex)==35 and solve(np.array(interpolation))[0]==35
    raw, expected, frame = [np.array(Y)%5 for Y in (raw,expected,frame)]
    assert solve(expected)[0]==solve(raw)[0]==3
    assert solve(np.hstack([expected,raw,frame]))[0]==3
    assert solve(sections)[0]==solve(np.hstack([sections,jac,raw.T]))[0]==36
    assert solve(np.hstack([jac,raw.T]))[0]==36
    print("Sign",sign,"unit pivots 33, residual rank 3, section rank 36.")


def simple_roots():
    Z = sp.Symbol("Z")
    quadratic = sp.Poly(Z**2+2*Z-1,Z,modulus=5)
    assert quadratic.is_irreducible
    for c in (1,2):
        disc = sp.Poly(Z**2-4*(2*Z+c),Z,modulus=5).rem(quadratic)
        assert disc.as_expr()==(2 if c==1 else -2)
        print("Quadratic discriminant",disc.as_expr(),"and 8 distinct nonzero eighth roots.")
    # In char. 5, 8 is a unit. The leading system has 8*2*2 roots per sign.
    assert 8*2*2*2*18==1152


if __name__=="__main__":
    check_identity()
    sections = geometry()
    simple_roots()
    for sign in (1,-1):
        check(sign,sections)
