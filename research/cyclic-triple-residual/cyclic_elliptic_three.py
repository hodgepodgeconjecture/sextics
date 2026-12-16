"""Three shared zeros on a plane cubic. See cyclic-elliptic-three.md."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import prod

import numpy as np
import sympy as sp

from cyclic_elliptic_branch import root
from cyclic_elliptic_digits import monomials
from cyclic_elliptic_drop import check_identity, solve
from small_denominator_bound import polynomial


# Exponents of s,d in homogeneous forms in s,t,d. The power of t is implicit.
M = [(i,j) for j in range(3) for i in range(3-j)]
K = [(i,j) for j in range(3) for i in range(8-j)]
TEST = [k for k,(i,j) in enumerate(K) if max(i,7-i-j) < 5]
PAIRS = list(combinations_with_replacement(range(6), 2))
FACTORS = ([0,1], [1], [-1,1], [1,1])
POINTS = ((0,1), (1,0), (1,1), (-1,1))


def factors(k):
    f = np.array([1])
    for i, p in enumerate(FACTORS):
        if i != k:
            f = np.convolve(f, p)
    return np.pad(f, (0,4-len(f))) % 5, FACTORS[k]


def matrix(k, qs, modulus=5):
    """For each Q, reduce the expression linear in 1, v_i and v_i v_j."""
    n = len(qs)
    f, ell = factors(k)
    Q = np.column_stack([qs, np.ones(n, dtype=int)])
    P = np.zeros((n,8,8,len(K)), dtype=np.int64)
    for index, (i,j) in enumerate(K):
        P[:,i,j,index] = 1
    # d^3 = -f - d(Q-d^2).
    for j in range(3,8):
        for i in range(8-j):
            P[:,i,j] = -sum(int(c)*P[:,i+a,j-3] for a,c in enumerate(f))
            P[:,i,j] -= sum(Q[:,h,None]*P[:,i+a,j-2+b]
                            for h,(a,b) in enumerate(M[:-1]))
            P[:,i,j] %= modulus
    L = np.empty((n,28,len(K)), dtype=np.int64)
    L[:,0] = P[:,3,1]
    for h, (i,j) in enumerate(M):
        L[:,1+h] = -P[:,4+i,j]
    for h, (a,b) in enumerate(PAIRS):
        i, j = M[a][0]+M[b][0], M[a][1]+M[b][1]
        L[:,7+h] = -(1+(a != b))*sum(
            int(c)*Q[:,p,None]*P[:,i+u+t,j+v]
            for t,c in enumerate(ell) for p,(u,v) in enumerate(M))
    return L % modulus


def products(V, modulus=5):
    return np.column_stack([np.ones(len(V), dtype=int), V,
                            *[V[:,i]*V[:,j] for i,j in PAIRS]]) % modulus


def candidates(k):
    V = np.indices((5,)*6).reshape(6,-1).T
    for n,(i,t) in enumerate(POINTS):
        if k != n:
            V = V[(V[:,:3]@np.array([t*t,t*i,i*i])) % 5 != 0]
    X = products(V)
    S = np.indices((5,)*5).reshape(5,-1).T
    assert len(V) == 8000 and len(S) == 3125 and len(TEST) == 9
    for q in np.array_split(S, 30):
        L = matrix(k,q)[:,:,TEST]
        i, j = np.nonzero(L[:,:,0]@X.T % 5 == 0)
        for t in range(1,9):
            keep = (L[i,:,t]*X[j]).sum(axis=1) % 5 == 0
            i, j = i[keep], j[keep]
        for a, b in zip(i,j):
            yield np.r_[q[a], V[b]]


def smooth(k, q):
    # Along d=0 the three roots of f are simple. Check d=1 geometrically.
    s, t = sp.symbols("s t")
    g = sum(int(c)*s**j*t**(3-j) for j,c in enumerate(factors(k)[0]))
    g += sum(int(c)*s**i*t**(2-i-j) for c,(i,j) in zip([*q,1],M))
    return list(sp.groebner([g,g.diff(s),g.diff(t)], s,t,modulus=5)) == [1]


def frame(k, p):
    L = np.vstack([p, p+5*np.eye(11, dtype=int)])
    # A step 5 evaluated modulo 25 gives the exact Jacobian modulo 5.
    values = (products(L[:,5:],25)[:,None,:]@matrix(k,L[:,:5],25))[:,0,:] % 25
    J = (values[1:,TEST]-values[0,TEST]) % 25
    assert not (values[0,TEST] % 5).any() and not (J % 5).any()
    R = values[0] % 5
    A = 3*R[[K.index((i+5,j)) for i,j in M]] % 5
    B = 3*R[[K.index((i,j)) for i,j in M]] % 5
    if k == 1 and not A[:3].any():
        # Append the two necessary conditions at +/-1 in the normalized chart.
        av = values[:,[K.index((i+5,0)) for i in range(3)]]
        h = av@np.array([[1,1],[1,-1],[1,1]])
        delta = (h[1:]-h[0]) % 25
        assert not (delta % 5).any()
        assert solve(np.column_stack([J,delta])//5)[0] == 9
    rows = np.vstack([np.eye(6,dtype=int)[[4,3]], p[5:], A, B, np.zeros(6,int)])
    return np.r_[rows.flatten(), factors(k)[0], p[:5]], solve(J//5)[0]


def equations(w, precision):
    """All 36 coefficients of 7F/5 for six quadratics and an arbitrary
    plane cubic monic in d. Only precision <= 3125 is used.
    """
    assert precision <= 3125
    n = 5*precision
    u, q, v, A, B, C = w[:36].reshape(6,6)
    j = root(-1,2,n)
    coords = np.array([u,v,q-5*B,j*(u+5*A),j*q,-j*(v+5*C)]) % n
    # Kronecker substitution with stride 13, as s has degree at most 12.
    rows = np.zeros((6,27), dtype=np.int64)
    rows[:,[a+13*b for a,b in M]] = coords
    F = np.zeros(169, dtype=np.int64)
    for powers, c in polynomial.items():
        term = np.array([c], dtype=np.int64)
        for row,i in zip(rows,powers):
            for _ in range(i):
                term = np.convolve(term,row) % n
        F[:len(term)] += term
    F = F.reshape(13,13)
    for k in range(12,2,-1):
        for l,h in enumerate((w[36:40],w[40:43],w[43:45])):
            out = np.convolve(F[k] % n,h % n)
            assert not (out[13:] % n).any()
            F[k-3+l] -= out[:13]
    assert not (F[1,12:] % n).any() and not (F[2,11:] % n).any()
    out = np.r_[F[0], F[1,:12], F[2,:11]] % n
    assert not np.any(out % 5)
    return out//5


def split(matrix):
    h, w = matrix.shape
    mat = np.column_stack([matrix, np.eye(h,dtype=int)]) % 5
    pivots = []
    for j in range(w):
        i = len(pivots)
        nz = np.flatnonzero(mat[i:,j])
        if not len(nz):
            continue
        k = nz[0]+i
        mat[[i,k]] = mat[[k,i]]
        mat[i] = mat[i]*pow(int(mat[i,j]), -1, 5) % 5
        c = mat[:,j].copy()
        c[i] = 0
        mat = (mat-c[:,None]*mat[i]) % 5
        pivots.append(j)
    r = len(pivots)
    I = np.zeros((w,h), dtype=int)
    I[pivots] = mat[:r,w:]
    free = np.array([j for j in range(w) if j not in pivots], dtype=int)
    return I, mat[r:,w:], free


def presentation(w):
    """Infinitesimal GL(3) on the six sections and monic cubic."""
    cols = []
    f = np.r_[w[36:],1]
    cubic = [(i,j) for j in range(4) for i in range(4-j)]
    for a,b in product(range(3),repeat=2):
        column = []
        for Z,T,k in [(w[:36].reshape(6,6),M,2), (f[None,:],cubic,3)]:
            D = np.zeros_like(Z)
            for j,(s,d) in enumerate(T):
                P = [s,k-s-d,d]
                if not P[a]:
                    continue
                z = P[a]
                P[a] -= 1
                P[b] += 1
                D[:,T.index((P[0],P[2]))] += z*Z[:,j]
            if k == 2:
                column.extend(D.flatten())
            else:
                column.extend((D[0]-D[0,-1]*f)[:-1])
        cols.append(column)
    return np.array(cols).T % 5


def family():
    # Work directly in the rational function field over F_5.
    field = sp.GF(5).frac_field("mu", "r")
    mu, r = field.gens
    lam = 1-mu
    delta = lam-mu
    M = (mu**2-1)/(2*mu-1)
    L = (lam**2-1)/(2*lam-1)
    D = -delta*r**2/((2*r**3+1)*M+L)
    p = (D-r**2+1/r)/r
    h = delta*r/D
    a = r+M*D**2/delta
    b = -M*r**2-h
    assert r**2+p*r-1/r == D
    assert (h+b+M*r**2).numer == 0
    assert (-h*a-b*r-M*(1-r**2*p)).numer == 0
    assert (-M*r**2*D**2-delta*(r-a)*r**2).numer == 0
    assert (-2*M*r**2*D*(2*r+p)+(M-L)*D
            -delta*(r**2+2*r*(r-a))) == 0
    assert (a*h+(p-r)*(b+h)+1+M).numer == 0
    assert M != 0
    print("Parameter identities and unequal slopes verified over F_5(mu,r).")


def parameters(mu, r, n):
    """Evaluate the formulas at a point or with a step 5 modulo 25."""
    def inv(t):
        return pow(int(t), -1, n)
    lam = 1-mu
    delta = lam-mu
    M0 = (mu**2-1)*inv(2*mu-1) % n
    L = (lam**2-1)*inv(2*lam-1) % n
    D = -delta*r**2*inv((2*r**3+1)*M0+L) % n
    p = (D-r**2+inv(r))*inv(r) % n
    h = delta*r*inv(D) % n
    a = (r+M0*D**2*inv(delta)) % n
    b = (-M0*r**2-h) % n
    return np.array([a,0,p-r,0,-inv(r)-r*p,b,0,h,0,mu+h*p,-h*inv(r)]) % n


def marked(w, p, J, G):
    # At these three points A = c q. Value derivatives at the moving
    # centers are dA - c dq, up to a nonzero frame factor.
    assert not w[18:21].any() and not w[22:24].any()
    mu, r = {(0,2,1): (0,1), (1,4,0): (0,2), (0,3,2): (2,2)}[tuple(p[[0,2,4]])]
    assert np.array_equal(p, parameters(mu,r,5))
    if (mu,r) == (2,2):
        beta = [(w[24:27] @ np.array([1,i,i*i]))*
                pow(int(w[12:15] @ np.array([1,i,i*i])), -1, 5) % 5 for i in (0,1,-1)]
        assert beta == [0,3,3]
    assert (2*w[21]-mu*(mu-1)) % 5 == 0
    row = np.zeros(45,dtype=int)
    row[18:21] = 1
    row[6:9] = -int(w[21])
    assert solve(np.vstack([J,row]))[0] == solve(J)[0]+1
    # Check independence on the sublist of Q and v and the fixed
    # cubic and u,q coefficients, together with the nine frame changes.
    base = parameters(mu,r,25)
    V = np.zeros((45,2), dtype=int)
    for j,(a,b) in enumerate([(mu+5,r),(mu,r+5)]):
        diff = (parameters(a,b,25)-base) % 25
        assert not (diff % 5).any()
        V[40:,j] = diff[:5]//5
        V[12:18,j] = diff[5:]//5
    assert solve(np.column_stack([G,V])[np.r_[0:18,36:45]])[0] == 11
    print("Marked ranks for", (mu,r), solve(J)[0], solve(J)[0]+1, "image rank 11.")


def digits(w,k,p):
    r = equations(w,25)
    assert not (r % 5).any()
    J = np.array([((equations(w+5*e,25)-r) % 25)//5
                  for e in np.eye(45,dtype=int)]).T
    I, C, free = split(J)
    G = presentation(w)
    assert not (J@G % 5).any()
    plus = [sum(int(a)*i**j for j,a in enumerate(w[18:21])) % 5
            for idx,i in ((2,1),(3,-1)) if k != idx]
    survivor = not any(plus)
    if survivor:
        assert k == 1
        marked(w,p,J,G)
    B = free[split(G[free].T)[2]]
    assert len(B) == len(C)
    rank = solve(J[:,:30])[0]
    assert rank+6 == 36-len(C)

    def evaluate(x, d):
        v = w.copy()
        v[B] += np.array(x)*5
        for j in range(1,d+1):
            z = I@equations(v,5**(j+1))
            assert not (z % 5**j).any()
            v -= 5**j*(z//5**j % 5)
        z = equations(v,5**(d+1))
        assert not (I@z % 5**(d+1)).any()
        return C@z % 5**(d+1), v

    # Pick the first failure at the zero tuple, then test all free digits.
    zero = (0,)*len(B)
    for d in range(1,5):
        y, v = evaluate(zero,d)
        if y.any():
            break
    assert y.any() and not equations(v,5**d).any()
    grid = [m for n in range(d+1) for m in monomials(n,len(B))]
    E = np.array([evaluate(x,d)[0] for x in grid])
    assert not (E % 5**d).any()
    X = sp.symbols("x:"+str(len(B)))
    # All degrees are <5, so the simplex Vandermonde is invertible.
    V = sp.Matrix([[prod(t**e for t,e in zip(x,m)) for m in grid] for x in grid])
    coeff = V.inv_mod(5)*sp.Matrix((E//5**d).tolist())
    P = [sum(int(c)%5*prod(t**e for t,e in zip(X,m)) for c,m in zip(col,grid))
         for col in coeff.T.tolist()]
    assert list(sp.groebner(P,*X,modulus=5,order="grevlex")) == [1]
    assert survivor == (d != 2)
    return rank+6, d+1


def main():
    check_identity()
    family()
    summary = Counter()
    for k in range(4):
        hits = list(candidates(k))
        good = [p for p in hits if smooth(k,p[:5])]
        print("Omitted factor", k, "hits", len(hits), "smooth", len(good))
        assert (len(hits),len(good)) == [(0,0),(44,36),(20,17),(20,17)][k]
        for p in good:
            w, r = frame(k,p)
            j, n = digits(w,k,p)
            summary[r,j,n] += 1
            if n == 5:
                print("Lift through 3125", k, "Q and v", p)
    assert summary == {(9,33,3):36, (8,33,3):31, (8,33,5):2, (8,32,2):1}
    print("Nine-equation rank, full rank, last exponent and counts", summary)


if __name__ == "__main__":
    main()
