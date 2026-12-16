"""An isolated nodal curve on the fixed sextic. See cyclic-nodal-twist.md.

The imported record reader checks the instance. The seed, all block matrices
and the socle computation are over F_29. The slice uses only unit pivots.
"""

from collections import defaultdict
from itertools import combinations, product
from functools import cache

import numpy as np
import sympy as sp

from small_denominator_bound import add, echelon, monomials, polynomial, source, sub

PRIME = 29
DEGS = (1, 2, 2, 3, 5, 4, 4, 3)
CHARS = (0, 4, 4, 3, 0, 2, 2, 3)
X = sp.symbols('u v T x y w')
u, v, T, x, y, w = X
SEED = (0, 23, 19, 9, 21, 6, 18)


def rank(M):
    return len(echelon(M, False, PRIME)[1])


def reduce_poly(t):
    return {tuple(m): int(c) % PRIME for m, c in sp.Poly(t, *X).terms() if int(c) % PRIME}


def weight(m):
    return (2*(m[0]+m[2]) + 3*(m[3]+m[4]) + m[5]) % 6


@cache
def terms(d, h):
    return [m for m in monomials(d) if weight(m) == h % 6] if d >= 0 else []


def model(s=SEED):
    k = 5*pow(7, -1, PRIME) % PRIME
    j = 12
    assert (j*j + 1) % PRIME == 0
    a, b, d, e, f, h, c = s
    inv = pow(c, -1, PRIME)
    alpha, beta = c + inv, j*(c-inv)
    P, Q = a*u**2+b*u*T+d*T**2, e*u**2+f*u*T+h*T**2
    L, M = c*(x**3+j*y**3), inv*(x**3-j*y**3)
    R, S = w*x, w*y
    G = [v, R-P, S-Q, w**3+L, v**5+k*((u**3+T**3)*x*y+u*y**3*w),
         k*u**2*S-alpha*(R**2+R*P+P**2),
         k*(u**2*P+u*T**3)-beta*(S**2+S*Q+Q**2), w**3+M]
    assert reduce_poly(sum(G[i]*G[i+4] for i in range(4))) == {
        m: int(t)*pow(7, -1, PRIME) % PRIME for m, t in polynomial.items()}
    binary = [u**2, u*T, T**2]
    vectors = [(k*u**2*Q-3*alpha*P**2)*b for b in binary]
    vectors += [(k*(u**2*P+u*T**3)-3*beta*Q**2)*b for b in binary]
    vectors.append(-(1-inv**2)*P**3-j*(1+inv**2)*Q**3)
    r = rank([[reduce_poly(t).get((6-i, 0, i, 0, 0, 0), 0) for i in range(7)] for t in vectors])
    assert r == 7
    for D in [P**3+j*Q**3, P**3-j*Q**3]:
        z = sp.Poly(D.subs(u, 1), T, modulus=PRIME)
        assert z.degree() == 6 and z.gcd(z.diff()).degree() == 0

    def dehomogenize(expr):
        return sp.Poly(expr.subs(u, 1), T, modulus=PRIME)

    assert dehomogenize(P).gcd(dehomogenize(Q)).degree() == 0
    assert d != 0
    both = dehomogenize((c-inv)*P**3 + j*(c+inv)*Q**3)
    g2 = dehomogenize(k*(u**2*P + u*T**3) - 3*beta*Q**2)
    assert both.degree() == 6 and both.gcd(g2).degree() == 0
    print("Exact instance modulo 29. Rank seven, simple branch and two opens verified.")
    return list(map(reduce_poly, G))


def unpack(cols, v):
    a = [{} for _ in range(8)]
    for (i, m), c in zip(cols, v):
        if c:
            a[i ^ 4][m] = int(c) % PRIME
    return a


def mult(a, b):
    c = defaultdict(int)
    for m, r in a.items():
        for n, s in b.items():
            c[add(m, n)] += r*s
    return c


class Block:
    def __init__(self, G, h):
        self.rows = rows = terms(6, h)
        self.cols = cols = [(i, m) for i in range(8) for m in terms(6-DEGS[i], h-CHARS[i])]
        ri = {r:i for i, r in enumerate(rows)}
        ci = {c:i for i, c in enumerate(cols)}
        L = np.zeros((len(rows), len(cols)), dtype=np.int64)
        for j, (i, m) in enumerate(cols):
            for n, c in G[i].items():
                L[ri[add(m, n)], j] = c
        K = []
        for i, j in combinations(range(8), 2):
            for t in terms(6-DEGS[i]-DEGS[j], h-CHARS[i]-CHARS[j]):
                v = np.zeros(len(cols), dtype=np.int64)
                for m, c in G[i].items():
                    v[ci[j, add(m, t)]] = c
                for m, c in G[j].items():
                    v[ci[i, add(m, t)]] = -c
                K.append(v)
        assert not np.any((L @ np.array(K).T) % PRIME)
        cut = echelon(K, False, PRIME)[1]
        keep = [i for i in range(len(cols)) if i not in cut]
        A = L[:,keep]
        R, piv = echelon(np.column_stack((A, np.eye(len(rows), dtype=np.int64))), True, PRIME)
        self.cols = [cols[i] for i in keep]
        # Use row reduction of the augmented matrix also on the complement.
        self.piv = [j for j in piv if j < len(keep)]
        r = len(self.piv)
        self.basis = []
        for j in range(len(keep)):
            if j in self.piv:
                continue
            v = np.zeros(len(keep), dtype=np.int64)
            v[j] = 1
            v[self.piv] = -R[:r,j] % PRIME
            assert not np.any(A @ v % PRIME)
            self.basis.append(unpack(self.cols, v))
        self.proj = R[:, len(keep):]
        self.n = len(rows)-r
        self.data = (len(rows), len(cols), len(cut), r, self.n, len(self.basis))

    def solve(self, f):
        u = self.proj @ np.array([f.get(m, 0) for m in self.rows], dtype=np.int64) % PRIME
        r = len(self.piv)
        v = np.zeros(len(self.cols), dtype=np.int64)
        v[self.piv] = -u[:r] % PRIME
        return unpack(self.cols, v), u[r:]


@cache
def mons(d):
    return [a + b for j in range(d//2+1) for a in monomials(d-2*j, 3)
            for b in monomials(j, 2)]


def trace(G, S):
    # Degree-nine socle of f0,...,f3,g2,g3. Test the minor
    # of the two motions in f0,f1 on the protected numerator.
    rows = terms(9, 5)
    index = {m: j for j, m in enumerate(rows)}
    cols = []
    for i in (0, 1, 2, 3, 6, 7):
        for m in terms(9-DEGS[i], 5-CHARS[i]):
            v = np.zeros(len(rows), dtype=np.int64)
            for n, c in G[i].items():
                v[index[add(m, n)]] = c
            cols.append(v)
    r, s = S
    assert source == (3, 0, 0, 3, 0, 0)
    out = np.zeros(len(rows), dtype=np.int64)
    for a, b, sign in [(r, s, 1), (s, r, -1)]:
        for m, t in mult(a[0], b[1]).items():
            out[index[add(m, source)]] += sign*t
    assert (rank(cols), rank(cols + [out]), len(rows)) == (332, 333, 333)
    print("Nonzero pairing on u^3 x^3 in shift two. Socle ranks 332 and 333.")


def jets(blocks):
    """Solve the pivot rows by increasing weight in three small and two large variables."""
    series = dict(zip(mons(1), blocks[1].basis))
    equations = []
    for d in range(2, 6):
        block = blocks[d]
        forms = [dict() for _ in range(block.n)]
        for m in mons(d):
            f = defaultdict(int)
            for a, A in series.items():
                b = tuple(x-y for x, y in zip(m, a))
                if b not in series:
                    continue
                for i in range(4):
                    for k, t in mult(A[i], series[b][i+4]).items():
                        f[k] += t
            V, r = block.solve(f)
            if d == 2 and not sum(m[:3]):
                assert not f
                V = block.basis[m[-2]]
            series[m] = V
            for row, c in zip(forms, r):
                if c:
                    row[m] = int(c)
        if d == 4:
            # Restrict the quartics to the two variables of weight two.
            assert rank([[row.get(m, 0) for m in mons(d) if not sum(m[:3])]
                         for row in forms]) == 3
        equations.extend((d, f) for f in forms)
    return equations


def lengths(equations):
    dims = [len(mons(d)) for d in range(3)]
    for d in range(3, 7):
        index = {m: i for i, m in enumerate(mons(d))}
        rows = []
        for e, f in equations:
            if e > d:
                continue
            for n in mons(d-e):
                v = np.zeros(len(index), dtype=np.int64)
                for m, c in f.items():
                    v[index[add(m, n)]] = c
                rows.append(v)
        dims.append(len(index)-rank(rows))
    assert dims == [1, 3, 8, 12, 14, 4, 0]
    print("Weighted quotient through degree six", dims, "with length", sum(dims))


def arithmetic():
    """Eight velocities. Five vanish to second order along the marked hyperplane."""
    def word(s):
        return tuple(map(int, s))

    fixed = {m for m in polynomial if max(m) < 5}
    first = set(map(word, ['303000', '200112', '103011']))
    other = set(map(word, ['020040', '020400', '022002', '220002', '330000']))
    assert first == {m for m in fixed if not m[1]}
    assert all(m[1] == 1 for m in fixed-first) and all(m[1] >= 2 for m in other)
    assert all(polynomial[m] == 5 for m in fixed) and len(fixed) == 6
    assert all(not weight(m) for m in set(polynomial) | other)
    box = {m for m in product(range(5), repeat=6)
           if sum(m) % 6 == 0 and weight(m) == weight(source)}
    assert [sum(sum(m) == d for m in box) for d in range(0, 25, 6)] == [0, 73, 288, 68, 0]
    seen, front = set(), {source}
    while front:
        seen |= front
        front = {n for a in front for e in first | other for n in [add(a, e), sub(a, e)]
                 if n in box and n not in seen}
    assert seen == box
    print("Eight velocities connect all 429 labels. Five are multiples of v^2.")


def main():
    arithmetic()
    G = model()
    blocks = [Block(G, h) for h in range(6)]
    table = [b.data for b in blocks]
    assert table == [
        (82, 119, 37, 82, 0, 0), (74, 109, 32, 74, 0, 3),
        (78, 111, 31, 78, 0, 2), (77, 109, 36, 73, 4, 0),
        (76, 111, 39, 72, 4, 0), (75, 105, 32, 73, 2, 0)]
    print("All six blocks verified. Tangent shifts 1 and 2 have dimensions 3 and 2.")
    trace(G, blocks[2].basis)
    lengths(jets(blocks))


if __name__ == '__main__':
    main()
