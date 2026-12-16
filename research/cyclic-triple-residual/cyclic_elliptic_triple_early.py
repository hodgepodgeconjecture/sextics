"""Checks for cyclic-elliptic-triple-early.md."""
import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_infinity import original, A, B, C, e, j, k, q, u, v
from cyclic_elliptic_triple_branched import minimum_order


def weights():
    # The pure v terms are a unit times C. They are treated by
    # quotient and restriction in the note. First extract q^4.
    F = original().subs(C, 0)
    phi = u**3+3*(u+e*A)**3
    H = sp.Poly(F-2*q*v**2*phi, q)
    low = sum(H.nth(i)*q**i for i in range(4))
    high = H.as_expr()-low
    # Vertices of 0 <= gamma <= min(delta, 1-3 delta), including
    # intersections with 5 delta + gamma = 1 for the bound on A.
    rat = sp.Rational
    for delta, gamma in [(0, 0), (rat(1, 6), rat(1, 6)), (rat(1, 5), 0),
                         (rat(1, 4), rat(1, 4)), (rat(1, 3), 0)]:
        w = {e: 1, u: 5*delta+gamma, q: 3*delta+gamma,
             A: max(0, 5*delta+gamma-1), B: 2*delta, v: 0, j: 0, k: 0}
        bound = 18*delta+4*gamma
        assert minimum_order(low, w) >= bound
        m = minimum_order(low.subs({j: 2, k: 3}), w)
        assert m > bound or (not delta and m == 0)
        if not gamma:
            err = high-2*q**4*(v*u-B*q)
            assert minimum_order(err, w) >= 17*delta
            assert minimum_order(err.subs({j: 2, k: 3}), w) >= 19*delta
    print("Original polynomial checked on both weight polygons.")


def constraints():
    F, Y, T, R, L = ring("Y,T,R,L", sp.GF(5))
    P = (T*Y+R)**3+3*(T*Y+R+L)**3
    assert P.coeff_wrt(Y, 2) == 3*T**2*(4*R+3*L)
    assert P.coeff_wrt(Y, 1) == 3*T*(R**2+3*(R+L)**2)
    assert P.coeff_wrt(Y, 0) == R**3+3*(R+L)**3
    # At a root with T a unit the last two positive rows force R=L=0.
    assert not (4*R+3*L).compose(L, 2*R)
    assert (R**2+3*(R+L)**2).compose(L, 2*R) == 3*R**2
    # Multiplicities of L and T at roots of Q when gamma < delta.
    for partition in [(1, 1, 1), (2, 1), (3,)]:
        from itertools import product
        possibilities = []
        for l in product(range(3), repeat=len(partition)):
            for t in product(range(3), repeat=len(partition)):
                if max(sum(l), sum(t)) > 2:
                    continue
                if all(min(3*i, 2*i+j, i+2*j) >= m
                       for i, j, m in zip(l, t, partition)):
                    possibilities.append((l, t))
        if partition == (1, 1, 1):
            assert not possibilities
        elif partition == (2, 1):
            assert possibilities and all(l == (1, 1) and t[0] for l, t in possibilities)
        else:
            assert possibilities and all(l[0] and t[0] for l, t in possibilities)
    print("Three coefficient identities and remaining root multiplicities verified.")


if __name__ == "__main__":
    weights()
    constraints()
