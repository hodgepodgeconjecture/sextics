"""Special fiber of the exceptional three-mark point, through order three."""
from math import comb, factorial

import numpy as np

from cyclic_elliptic_three import equations, frame, parameters, presentation, solve, split


def marked(z, modulus):
    result = equations(z[:45], modulus).tolist()
    # Three moving centers in the affine chart t=1, with variables s,d.
    for i, (s,d) in enumerate(z[45:].reshape(3,2)):
        s, d = int(s), int(d)
        f = sum(int(c)*s**a*d**b for c,(a,b) in zip(
            [*z[36:45],1], [(l,j) for j in range(4) for l in range(4-j)]))
        u,q,v,A,B,C = z[:36].reshape(6,6)@np.array([1,s,s*s,d,s*d,d*d])
        result.extend([f,q])
        if i:
            result.append(A)
    return np.array(result) % modulus


def check():
    w = frame(1, parameters(2,2,5))[0]
    point = np.r_[w,[0,0,1,0,-1,0]]
    assert not marked(point,5).any()
    G = presentation(w)
    unused = split(G.T)[2]
    fixed = [j for j in range(45) if j not in unused]
    assert len(fixed) == 9 and solve(G[fixed])[0] == 9
    V = np.eye(51, dtype=int)[fixed]

    def system(z, modulus):
        return np.r_[marked(z,modulus), V@(z-point) % modulus]

    base = system(point,25)
    J = np.array([((system(point+5*e,25)-base) % 25)//5
                  for e in np.eye(51,dtype=int)]).T
    I, C, free = split(J)
    assert list(free) == [40,44,49] and C.shape == (5,53)
    assert not (C@J % 5).any()
    T = (np.eye(51,dtype=int)-I@J)[:,free].T % 5
    assert not (J@T.T % 5).any()

    def coefficient(terms, n):
        # Extract the coefficient of t^n in the special fiber via finite
        # differences of the integral lift sampled at t = 0,5,...,5n.
        modulus = 5**(n+1)
        values = np.array([system(point+sum(a*(5*t)**j
                           for j,a in enumerate(terms,1)), modulus)
                           for t in range(n+1)])
        diff = np.array([(-1)**(n-t)*comb(n,t) for t in range(n+1)])@values
        assert not (diff % 5**n).any()
        return diff//5**n*pow(factorial(n),-1,5) % 5

    def quad(x):
        return C@coefficient([x@T],2) % 5

    X, Y, Z = np.eye(3, dtype=int)
    for u in (X,Y,Z,X+Y):
        assert not quad(u).any()
    assert list(quad(X+Z)) == [0,3,1,4,0]
    assert list(quad(Y+Z)) == [0,4,3,2,0]
    c2 = coefficient([T[2]],2)
    correction = -I@c2 % 5
    assert not ((c2+J@correction) % 5).any() and not correction[free].any()
    c3 = C@coefficient([T[2],correction],3) % 5
    assert list(c3) == [0,0,3,2,0]
    assert solve(np.vstack([quad(X+Z),c3]))[0] == 2
    print("Nine fixed entries", fixed, "free entries", list(map(int,free)))
    print("Rank 48. Quadratic obstruction Z(3X+4Y) times (0,1,2,3,0).")
    print("Independent cubic on the Z axis", c3)


if __name__ == "__main__":
    check()
