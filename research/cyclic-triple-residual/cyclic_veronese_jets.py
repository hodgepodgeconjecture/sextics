"""Veronese incidence through order two and the end-layer obstruction.

All tuples indexing the incidence refer to the original order of the six
quadrics. An assignment lists their indices in ambient coordinate order.
"""
from collections import Counter, defaultdict
from functools import cache, reduce
from itertools import combinations_with_replacement, permutations

import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order, maximum_flow

from cyclic_veronese import M, blocks, character, layers, p, plus, powers, q, residue, restrict, scale
from small_denominator_bound import add, monomials, sub, weight


def word(t):
    return ''.join(map(str, t))


def digits(s):
    return tuple(map(int, s))


def ambient(m, perm):
    return tuple(m[i] for i in perm)


def transport(m, perm):
    return tuple(m[perm.index(i)] for i in range(6))


def assignments(swap=False):
    """Quotient by permutations of a,b,c and optionally by x <-> y."""
    group = [tuple(M.index(ambient(m, g)) for m in M) for g in permutations(range(3))]
    all_perms = set(permutations(range(6)))
    while all_perms:
        perm = min(all_perms)
        orbit = {ambient(g, perm) for g in group}
        if swap:
            orbit |= {ambient(t, (0, 1, 2, 4, 3, 5)) for t in orbit}
        assert len(orbit) == (12 if swap else 6) and orbit <= all_perms
        all_perms -= orbit
        yield perm


class Incidence:
    """Linear splittings. The columns match cyclic_veronese.blocks in order."""

    def __init__(self, point=None):
        self.rows = defaultdict(list)
        self.cols = defaultdict(list)
        for r in monomials(12, 3):
            self.rows[residue(r)].append(r)
        for i, m in enumerate(M):
            for b in M:
                self.cols[residue(sub(b, m))].append((i, b))
        for i in (6, 7):
            for b in monomials(6, 3):
                self.cols[residue(b)].append((i, b))
        self.z = [sp.sympify(z).subs(point or {}) for z in powers]
        self.cok = {}
        self.inverses = {}
        self.kernels = {}
        for w, matrix in blocks():
            a = matrix.subs(point or {})
            pivots = a.rref()[1]
            assert a.shape == (len(self.rows[w]), len(self.cols[w]))
            assert len(pivots) == min(a.shape)
            if a.rows > a.cols:
                f, = a.T.nullspace()
                assert all(f) and f[-1] == 1
                self.cok[w] = dict(zip(self.rows[w], f))
                self.inverses[w] = (pivots, a[:-1, :].inv())
            else:
                self.inverses[w] = (pivots, a[:, pivots].inv())
            if a.cols > a.rows:
                self.kernels[w] = [self.vector(w, v) for v in a.nullspace()]
        assert len(self.cok) == 17 and sum(map(len, self.kernels.values())) == 18
        assert not {plus(i, j) for i in self.kernels for j in self.kernels} & self.cok.keys()

    def vector(self, w, values):
        return {k: sp.factor(v) for k, v in zip(self.cols[w], values) if v}

    def solve(self, w, error):
        """Cancel the pivot rows, leaving the last row in obstructed blocks."""
        assert all(residue(r) == w for r in error)
        pivots, inv = self.inverses[w]
        if not pivots:
            return {}
        values = -inv * sp.Matrix([error.get(r, 0) for r in self.rows[w][:len(pivots)]])
        return {self.cols[w][j]: sp.factor(v) for j, v in zip(pivots, values) if v}

    @cache
    def lift(self, m):
        return self.solve(character(m), {restrict(m): 1})

    def second(self, v, u):
        """The full Hessian of F_0(phi)-gh on two curve/factor variations."""
        out = defaultdict(int)
        for (i, b), x in v.items():
            for (j, d), y in u.items():
                if i == j and i < 6:
                    out[add(add(b, d), scale(M[i], 4))] += 30*self.z[i]*x*y
                if {i, j} == {6, 7}:
                    out[add(b, d)] -= x*y
        return out

    @staticmethod
    def derivative(m, v):
        out = defaultdict(int)
        for (i, b), c in v.items():
            if i < 6 and m[i]:
                out[add(sub(restrict(m), M[i]), b)] += m[i]*c
        return out

    def project(self, w, *terms):
        f = self.cok[w]
        return sp.cancel(sum(f[r]*v for t in terms for r, v in t.items()))

    @cache
    def mixed(self, m, n):
        w = plus(character(m), character(n))
        u, v = self.lift(m), self.lift(n)
        return self.project(w, self.second(u, v), self.derivative(m, v), self.derivative(n, u))


def forced_pairs(inc, forms):
    """Necessary zero products indexed by row weight, before kernel terms."""
    chunks = defaultdict(list)
    moves = []
    for m in sorted(forms):
        w = character(m)
        if w in inc.cok:
            # A free second derivative of the ambient family.
            chunks[m].append((None, inc.cok[w][restrict(m)]))
        elif max(m) < 5:
            moves.append(m)
    for m, n in combinations_with_replacement(moves, 2):
        w = plus(character(m), character(n))
        if w not in inc.cok:
            continue
        t = inc.mixed(m, n)
        if t:
            e = add(m, n)
            carry = sp.prod(z**(i//6) for z, i in zip(inc.z, e))
            chunks[residue(e)].append(((m, n), sp.cancel(t*carry)))
    edges = defaultdict(set)
    for k, chunk in chunks.items():
        if len(chunk) == 1:
            kernel = []
        else:
            # Linear relations over the constants, not over Q(p,q).
            den = reduce(sp.lcm, (sp.denom(sp.cancel(v)) for _, v in chunk))
            polys = [sp.Poly(sp.cancel(den*v), p, q) for _, v in chunk]
            mons = sorted(set().union(*(f.monoms() for f in polys)))
            matrix = sp.Matrix([[f.coeff_monomial(r) for f in polys] for r in mons])
            kernel = matrix.nullspace()
        for i, (pair, _) in enumerate(chunk):
            if pair and not any(v[i] for v in kernel):
                edges[character(k)].add(pair)
    return edges


FIRST, MIDDLE, LAST = layers()
INVARIANT = [m for m in monomials(6) if weight(m) == (0, 0, 0)]


@cache
def arrows(s):
    return [(i, LAST.index(add(m, s))) for i, m in enumerate(FIRST) if max(add(m, s)) <= 4]


def deficient(perm, support):
    """Find a set of end labels violating normalized expansion. Check it directly."""
    neighbors = np.zeros((41, 26), dtype=bool)
    for m, n in combinations_with_replacement(sorted(support), 2):
        for i, j in arrows(ambient(add(m, n), perm)):
            neighbors[i, j] = True
    graph = np.zeros((69, 69), dtype=np.int32)
    graph[0, 1:42] = 26
    graph[1:42, 42:68] = 1067*neighbors
    graph[42:68, 68] = 41
    network = csr_matrix(graph)
    result = maximum_flow(network, 0, 68)
    if result.flow_value == 1066:
        return False
    residual = network - result.flow
    residual.eliminate_zeros()
    cut = breadth_first_order(residual, 0, return_predecessors=False)
    subset = [i-1 for i in cut if 1 <= i <= 41]
    # Even a faulty cut finder cannot certify a false exclusion.
    assert 41*neighbors[subset].any(axis=0).sum() < 26*len(subset)
    return True


def exclude(inc, perm):
    forms = [transport(m, perm) for m in INVARIANT]
    allowed = frozenset(m for m in forms if max(m) <= 4 and character(m) not in inc.cok)
    if deficient(perm, allowed):
        return 1
    edges = forced_pairs(inc, forms)
    if perm == tuple(range(6)):
        assert len(allowed) == 19
        fixed = edges[digits('222')] | edges[digits('444')]
        killed = {i for i, j in fixed if i == j}
        assert set(map(word, killed)) == {'000213', '103011', '200112'}
        assert len([(i, j) for i, j in fixed if i not in killed and j not in killed]) == 9

    @cache
    def visit(s):
        if deficient(perm, s):
            return True
        # Keep a row only if no free kernel correction can affect it.
        possible = {plus(k, character(m)) for k in inc.kernels for m in s}
        bad = [(i, j) for w, pairs in edges.items() if w not in possible
               for i, j in pairs if i in s and j in s]
        zeros = {i for i, j in bad if i == j}
        if zeros:
            return visit(s - zeros)
        if not bad:
            raise AssertionError((word(perm), sorted(map(word, s))))
        counts = Counter(i for pair in bad for i in pair)
        x = max(counts, key=lambda i: (counts[i], i))
        adjacent = {i for pair in bad if x in pair for i in pair if i != x}
        return visit(s - {x}) and visit(s - adjacent)

    assert visit(allowed)
    return 2


def verify():
    assert len(INVARIANT) == 49 and list(map(len, (FIRST, MIDDLE, LAST))) == [41, 119, 26]
    inc = Incidence()
    outcomes = Counter(exclude(inc, perm) for perm in assignments(swap=True))
    assert outcomes == {1: 30, 2: 30}
    print('60 orbits of 12 assignments. End expansion fails in 30 at first order,')
    print('and in the remaining 30 after necessary polarized second-order tests.')


if __name__ == '__main__':
    verify()
