"""The one-direction residue test, two independent reductions.

Python 3.10+, python-flint, SymPy, NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

from collections import defaultdict
from itertools import product

import sympy as sp
from flint import nmod_mat, nmod_mpoly_ctx

from cyclic_prym_wave_jacobian import (
    Reduction, exps, geometry, labels, matrix, mons, prime, target, weights, x,
)


def partitions():
    groups = defaultdict(list)
    for i, j, l in product(exps(5), exps(3), exps(6)):
        groups[tuple(map(sum, zip(i, j, l)))].append((i, j))

    def connected(pairs):
        reached = {pairs[0]}
        while True:
            left, right = map(set, zip(*reached))
            new = reached | {(i, j) for i, j in pairs if i in left or j in right}
            if new == reached:
                return len(new) == len(pairs)
            reached = new

    assert set(exps(14))-set(groups) == {(0, 0, 0, 7)}
    assert {k for k, v in groups.items() if not connected(v)} == {
        (1, 1, 0, 6), (0, 1, 1, 6), (1, 0, 1, 6)}
    for d in (4, 5):
        bad = [a for a in exps(14-d)
               if not any(all(i >= j for i, j in zip(a, b)) for b in exps(3))]
        assert bad == ([(0, 0, 0, 5)] if d == 4 else [])
    print("Socle products, 371 exponents, three disconnected partitions")


def samples():
    return [(3+i, 1+(i**3) % 37) for i in range(26)]


def dense():
    rows = []
    for z, a in samples():
        q, (dz, dA), _ = geometry(z, a)
        if (z, a) == (3, 1):
            assert Reduction(q, 11).project(
                [target(e, z, a)*dA for e in labels]).rank() == 13
        jac = matrix([q.derivative(i)*f for i, w in enumerate(weights)
                      for f in mons(8+w)], 14)
        m, size = jac.nullspace()
        assert size == 1
        column = nmod_mat([[int(v[0])] for v in m.tolist()], prime)
        assert int(column[len(exps(14))-1, 0]) == 1
        tests = [target(e, z, a)*x**3*dA for e in labels]
        rows.append([int(u) for u in (matrix(tests, 14)*column).entries()])
    assert int(nmod_mat(rows, prime).det()) == 191
    return rows


def sparse(z, a, p):
    # Assemble directly from the affine velocity table, with weights restored.
    ctx = nmod_mpoly_ctx.get(("x", "t", "y", "R"), p, "deglex")
    x, t, y, R = ctx.gens()
    k = 5*pow(7, -1, p) % p
    w = z*z-4
    D = w-4*a*k*k
    assert w % p and D % p and a*(1+4*a) % p
    f = pow(D, -1, p)
    b = w*R+(w+2*k)*x*t
    q = (x**6+t**6+y**6-z*R**3+k*R**2*x*y+k*t*R*y**3
         + f*k*k*y*y*(x*x*t*t+a*(w*(R+x*t)**2+4*k*x*t*(R+x*t))))
    dA = b*b*y*y*pow(w, -2, p)

    def velocity(e):
        i, j, l, m, n, r = e
        H = R**min(i, r)*t**j*x**m*y**n
        if i == r and l == 1:
            return H
        if i == r:
            return H*y*2*a*k*b*f
        return H*y*(2 if i > r else -z)*k*(t*x+2*a*k*(R+t*x))*f

    powers = {e: i for i, e in enumerate(exps(14))}
    rows = {}
    for j, wgt in enumerate(weights):
        deriv = list(q.derivative(j).to_dict().items())
        for m in exps(8+wgt):
            col = {powers[tuple(map(sum, zip(t, m)))]: int(v) for t, v in deriv}
            while col:
                h = min(col)
                c = col[h]
                if h not in rows:
                    rows[h] = {i: t*pow(c, -1, p) % p for i, t in col.items()}
                    break
                for i, v in rows[h].items():
                    col[i] = (col.get(i, 0)-c*v) % p
                    if not col[i]:
                        del col[i]
    coord = {}
    assert len(rows) == len(powers)-1
    for i in reversed(range(len(powers))):
        coord[i] = (1 if i not in rows else
                    -sum(t*coord[j] for j, t in rows[i].items() if j > i) % p)
    assert coord[len(powers)-1] == 1
    return [sum(int(v)*coord[powers[t]] for t, v in
                (velocity(e)*dA*x**3).to_dict().items()) % p for e in labels]


def opposite():
    for z, a, det in [(8, 1, 894), (3, 4, 422), (5, 1, 955)]:
        q, d, _ = geometry(z, a)
        low, high = Reduction(q, 3), Reduction(q, 9)
        assert (low.size, high.size) == (13, 28)
        m = high.project([f*g for g in d for f in low.basis])
        assert int(nmod_mat([row[2:] for row in m.tolist()], prime).det()) == det
        print("Opposite pair at", z, a, "rank 26, minor", det)


def example():
    x, A = sp.symbols("x A")
    p = x**4-1
    q = (x+A)**4-1
    k = sp.QQ.frac_field(A)

    def residue_sum(g, num, den):
        a, b, c = [sp.Poly(f, x, domain=k) for f in (g, num, den)]
        return (b*c.invert(a)).rem(a).nth(a.degree()-1)/a.LC()

    first = -4*residue_sum(q, 1, p)
    f = (x+A-1)**2+A
    second = 4*(residue_sum(p, f.diff(A), q*f.diff(x)) +
                residue_sum(q*f.diff(x), 1, p))
    answer = -80*A/((A**4-16)*(A**4+4))
    assert sp.cancel(first-answer) == sp.cancel(second-answer) == 0
    assert answer.subs(A, 3) == -sp.Rational(48, 1105)
    print("Elliptic example, both sums at A=3", answer.subs(A, 3))


if __name__ == "__main__":
    example()
    partitions()
    opposite()
    for p, det in [(1009, 191), (1013, 945)]:
        rows = [sparse(z, a, p) for z, a in samples()]
        if p == prime:
            assert dense() == rows
        assert int(nmod_mat(rows, p).det()) == det
        print("Single test B*x^3, determinant modulo", p, det)
