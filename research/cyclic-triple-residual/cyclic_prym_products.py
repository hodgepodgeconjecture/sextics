"""Exact checks for the two-form test and small models of divisor extraction.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations

import sympy as sp


def split():
    # Covectors are in the order u,v,T,x,y,w.
    u, v, x, y, T, w = sp.symbols("u v x y T w")
    a, b, c, d, e, f = sp.symbols("a b c d e f")
    E = sp.Matrix([u, v, T, x, y, w])
    n = sp.eye(6)[:, 5]/f
    G = sp.Matrix([[a, b, c, 0, 0, 0]])
    H = sp.Matrix([[0, 0, 0, d, e, f]])
    tangent = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [-a/c, -b/c, 0, 0],
                         [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, -d/f, -e/f]])
    assert (G*tangent).is_zero_matrix and (H*tangent).is_zero_matrix
    assert ((G+H)*n)[0] == 1
    det = sp.Matrix.hstack(E, n, tangent).det(method="domain-ge")
    assert sp.cancel(det-(G*E)[0]/(c*f)) == 0
    assert sp.cancel(det.subs(T, (6-a*u-b*v)/c)-6/(c*f)) == 0
    print("Split residue determinant 6/(G_T H_w)")


def polarization():
    def pf(t):
        return t[0]*t[5]-t[1]*t[4]+t[2]*t[3]

    a = sp.symbols("a:6")
    b = sp.symbols("b:6")
    indices = list(combinations(range(4), 2))
    wedge = 0
    for s, i in zip(a, indices):
        for t, j in zip(b, indices):
            wedge += s*t*sp.LeviCivita(*(i+j))
    assert sp.expand(pf([s+t for s, t in zip(a, b)])-pf(a)-pf(b)-wedge) == 0
    print("Pfaffian polarization OK")


def widths():
    degrees = [-1]*41 + [0]*119 + [1]*26
    assert sum(degrees) == -15
    exterior = [sum(degrees[-j:])-sum(degrees[:j]) for j in range(1, 186)]
    assert exterior[0] == exterior[-1] == 2 and min(exterior[1:-1]) == 4
    assert degrees.count(-1)+degrees.count(1) == 67
    print("Widths of fundamental representations, endpoints 2, interior minimum 4")


def extract(n, m, r):
    # U = D + one inactive line + m copies of each standard and dual.
    k = r+1
    size = k+2*n*m
    form = sp.eye(size)
    form[k:, k:] = sp.Matrix.vstack(
        sp.Matrix.hstack(sp.zeros(n*m), sp.eye(n*m)),
        sp.Matrix.hstack(sp.eye(n*m), sp.zeros(n*m)))
    assert form*form == sp.eye(size)
    T = []
    for s in range(2):
        for i in range(n):
            out = sp.zeros(size)
            for j in range(m):
                out[k+(s*m+j)*n+i, j+s*(r-m)] = 1
            out = out + form*out.T*form
            assert form*out == out.T*form
            T.append(out)
    assert sp.Matrix.hstack(*T).rank() == size-1
    # Basis of I by tensor differences and pairs of contraction zero.
    constraints = []
    for i, a in enumerate(T):
        for j, b in enumerate(T):
            c = a*b
            if abs(i-j) == n:
                c -= T[(i//n)*n]*T[(j//n)*n]
            if not c.is_zero_matrix:
                constraints.append(c)
    Q = sp.Matrix.vstack(*constraints)
    assert Q[:, :k].is_zero_matrix and Q.rank() == size-k
    # K = D + inactive line. The joint image misses just the inactive line.
    assert all(t[r, :].is_zero_matrix and t[:, r].is_zero_matrix for t in T)
    assert all(t[:, :r].rank() == m for t in T)
    print("Dimension, multiplicity, extracted rank", n, m, r)


if __name__ == "__main__":
    split()
    polarization()
    widths()
    for pair in ((1, 1), (1, 2), (2, 2), (2, 3), (2, 4)):
        extract(4, *pair)
