"""Exterior checks for ordinary squares of kernel-bundle centers.

Run with assertions enabled. Prepared with OpenAI Codex assistance.
"""
from collections import defaultdict
from itertools import combinations

import sympy as sp


def plus(*args):
    out = defaultdict(int)
    for v in args:
        for e, c in v.items():
            out[e] += c
    return {e: sp.expand(c) for e, c in out.items() if sp.expand(c) != 0}


def scale(k, v):
    return {e: k*c for e, c in v.items()}


def wedge(*args):
    out = {(): 1}
    for a in args:
        fresh = defaultdict(int)
        for u, c in out.items():
            for v, d in a.items():
                if set(u).isdisjoint(v):
                    sign = (-1)**sum(i > j for i in u for j in v)
                    fresh[tuple(sorted(u+v))] += sign*c*d
        out = plus(fresh)
    return out


def contract(f, v):
    out = defaultdict(int)
    for e, c in v.items():
        for j, i in enumerate(e):
            out[e[:j]+e[j+1:]] += (-1)**j*f[i]*c
    return plus(out)


def pair(m, a, dependent, symbolic=False):
    # f is the first covector. Add arbitrary cycles to exterior primitives.
    b = m-2-a
    basis = [{(i,): 1} for i in range(m)]
    f = [1]+[0]*(m-1)
    indices = tuple(range(m))
    cols = basis[1:-1]
    if dependent:
        cols[-1] = plus(*cols[:-1])
    A, B = wedge(*cols[:a]), wedge(*cols[a:])

    def primitive(v, size, name):
        z = list(combinations(indices[1:], size+1))
        c = sp.symbols(name+"0:"+str(len(z))) if symbolic else [
            (s*s+13*s+7*size+ord(name)) % 23-11 for s in range(len(z))]
        return plus(wedge(basis[0], v), dict(zip(z, c)))

    def dual(v):
        return [wedge(v, x).get(indices, 0) for x in basis]

    U, V = primitive(A, a, "u"), primitive(B, b, "v")
    assert contract(f, U) == A and contract(f, V) == B
    Q, R = wedge(U, B), scale((-1)**a, wedge(A, V))
    assert contract(f, Q) == contract(f, R) == wedge(A, B)
    q, r = dual(Q), dual(R)
    correction = (-1)**(m+1+a)*wedge(U, V).get(indices, 0)
    assert all(sp.expand(y-x-correction*z) == 0 for x, y, z in zip(q, r, f))
    assert not contract(q, Q)
    assert all(not contract(q, c) for c in cols)
    W = wedge(contract(q, U), V)
    assert not contract(f, W)
    p = (-1)**a*dual(W)[0]
    if dependent:
        assert all(c == 0 for c in q[1:]+r[1:])
        assert sp.expand(p-q[0]*r[0]) == 0
        assert sp.expand((q[0]+r[0])**2-4*p-correction**2) == 0
    else:
        assert q[-1] in (1, -1)


def normal():
    m = 6
    all_indices = tuple(range(m))
    f = [1]+[0]*(m-1)
    basis = [{(i,): 1} for i in range(m)]
    H = sp.Symbol("H")
    cols = [plus(basis[i], scale(i*H, basis[0])) for i in range(1, 5)]
    A, B = wedge(*cols[:2]), wedge(*cols[2:])
    U = plus(wedge(basis[0], A), wedge(*[basis[j] for j in (2, 3, 5)]))
    V = plus(wedge(basis[0], B), wedge(*[basis[j] for j in (1, 4, 5)]))

    def error(t, v):
        return plus(scale(1/H, plus(t, scale(-1, contract(f, v)))))

    K, L = error(A, U), error(B, V)
    for i in (0, 1):
        Z = wedge(U, cols[i])
        G = plus(wedge(K, cols[i]), scale(i+1, U))
        assert not plus(contract(f, Z), scale(H, G))
        assert not contract(f, G)
        left = wedge(U, B, cols[i])
        right = scale(H, plus(wedge(G, V), wedge(Z, L)))
        assert not plus(left, scale(-1, right))
        assert not (left.keys()-{all_indices})


def derivative():
    # Scalar contractions u = g c, v = r c, z = f w, x = (df) beta c.
    a, u, v, z, x, t = sp.symbols("a u v z x t")
    dq = (u-a*v)*t+a*x
    dM = (v+z)*t-2*x
    assert sp.expand(2*a*dq+a**2*dM-(2*a*u+a**2*(z-v))*t) == 0


if __name__ == "__main__":
    for m, a in ((5, 1), (5, 2), (6, 2), (7, 2), (7, 3), (8, 3)):
        for dependent in (False, True):
            pair(m, a, dependent, m == 6)
    normal()
    derivative()
    print("Exterior splits in dimensions 5 through 8 verified")
    print("Symbolic six-form square, normal errors and differential verified")
