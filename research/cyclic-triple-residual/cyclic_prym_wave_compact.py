"""Compact numerators of the two-parameter family.

Python 3.10+, python-flint, SymPy, NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

from collections import Counter

from flint import nmod_mat
from sympy import QQ
from sympy.polys.rings import ring

from cyclic_prym_wave_jacobian import (
    R, Reduction, exps, inv, matrix, mons, prime, t, x, y,
)
from cyclic_prym_wave_targets import jet, labels


def invariant_basis():
    S, X, T, Y, L, z, a = ring("X T Y L z a", QQ)
    k = QQ(5, 7)
    w = z*z-4
    D = w-4*a*k*k
    b = w*L+(w+2*k)*X*T

    def mon(e):
        i, j, m, n = e
        return X**i*T**j*Y**m*L**n

    pure = {mon(e) for e in exps(5) if (e[1]+e[3]) % 2 == 0}
    even = {mon(e) for e in exps(2) if (e[1]+e[3]) % 2 == 0}
    odd = {mon(e) for e in exps(2) if (e[1]+e[3]) % 2}
    assert (len(pure), len(even), len(odd)) == (18, 4, 3)
    pure.remove(X**5)
    pure.remove(Y**5)
    slots = {1: odd.copy(), 4: odd.copy(), -1: even.copy()}
    counts = Counter()
    for e in labels:
        i, j, l, m, n, r = e
        H = X**m*T**j*Y**n*L**min(i, r)
        N = S.zero
        for (ix, iz, ia, ir, it, last), v in jet(e).items():
            assert last == 0
            N += v*X**ix*z**iz*a**ia*L**ir*T**it*Y**(5-ix-it-2*ir)
        assert all((v[1]+v[3]+v[4]) % 2 == 0 for v in N)
        assert N.degree(z) <= 2 and N.degree(a) <= 1
        if i == r and l == 1:
            assert N == D*H
            pure.remove(H)
            counts[0] += 1
            continue
        slot = 4 if l == 4 else (i-r)//3
        slots[slot].remove(H)
        factor = {4: w/(2*k), 1: S.one, -1: -z/2}[slot]
        assert N.compose(a, w/(4*k*k)) == Y*b*H*factor
        counts[slot] += 1
    assert not pure and not any(slots.values())
    assert counts == {0: 16, 4: 3, 1: 3, -1: 4}
    # Clear D in q and restrict the numerator of the moving square.
    square = k*k*Y**2*((X*T)**2+a*(w*(L+X*T)**2+4*k*X*T*(L+X*T)))
    assert square.compose(a, w/(4*k*k)) == Y**2*b**2/4
    print("Invariant labels 16 + 3 + 3 + 4 and residue of the square OK")


def vertical_limits(z):
    # R here denotes the shifted coordinate L in the note.
    k = 5*inv(7) % prime
    w = z*z-4
    h = (1+2*k*inv(w)) % prime
    u = k*k*inv(w) % prime
    c = w*w*inv(4) % prime
    assert (z*w*(4-z*z*h**6)) % prime

    def F(Y, L):
        r = L-h*x*t
        return x**6+t**6+Y**6-z*r**3+k*r**2*x*Y+k*t*r*Y**3+u*x*x*t*t*Y*Y

    square = c*y*y*R*R
    left = Reduction(F(y, 0)+square, 5)
    right = Reduction(F(0, R)+square, 5)
    assert left.size == right.size == 28
    omitted = [x**5, t**5, y*R*R, x*y*y*R, t*y*y*R, y**3*R]
    frame = [f for f in mons(5) if f not in omitted]
    before = F(y, R)
    limits = [before.derivative(i) for i in (0, 1)]+omitted[2:]
    assert matrix(limits+frame, 5).rank() == 34
    e = [f.monoms()[0] for f in frame]
    left0 = left.project([f if m[3] == 0 else 0*x for m, f in zip(e, frame)])
    right0 = right.project([f if m[2] == 0 else 0*x for m, f in zip(e, frame)])
    both = nmod_mat([i+j for i, j in zip(left0.tolist(), right0.tolist())], prime)
    assert (left0.rank(), right0.rank(), both.rank()) == (19, 10, 25)
    first = [y*R*g for g in (x*x, x*t, t*t)]
    assert all(m in frame for m in first)
    assert all(not any(both.tolist()[frame.index(m)]) for m in first)
    assert left.project(first).rank() == 3
    # Corner at infinity. No R^2 times a linear form dies modulo y(R+xt).
    for b in (x*t, R+x*t):
        space = [y*b*m for m in mons(2)]
        assert matrix(space+[R**2*m for m in mons(1)], 5).rank() == 10
    print(f"z={z} in F_{prime} limit ranks 19, 10, joint 25, first order 3")


if __name__ == "__main__":
    invariant_basis()
    for sample in (8, 3):
        vertical_limits(sample)
