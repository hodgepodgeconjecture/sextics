"""Full map deformations at the mixed degree-eighteen reductions.

Two nontrivial character blocks include the four line bundle directions.
Quadratics suffice except at four data, where only invariant tangents
remain and the binary calculation goes through degree fifteen.
"""
from collections import Counter, defaultdict
from functools import lru_cache

import numpy as np

from cyclic_genus_four import kernel, rank
from cyclic_mixed_branch import mul
from cyclic_mixed_eighteen import ONES, SPLIT, frame, models
from small_denominator_bound import echelon, monomials


def moving_blocks(f, weights=ONES):
    """Order of columns: base slots, u, w, cubic, two Picard variables."""
    *v, ell, u, b, c = f
    base = [k*mul(*([a]*5)) % 5 for a, k in zip(v, weights)]
    du = mul(b, c, c, c, *([u]*5))    # additional factor r
    dw = mul(b, b, b, c, *([ell]*5))  # additional factor s
    cubic = (2*mul(b, b, b, c, *([ell]*6))-2*mul(b, c, c, c, *([u]*6))) % 5
    blocks = []
    for h in (1, 2):
        partials = base + ([mul(du, b), dw] if h == 1 else [du, mul(dw, c)]) + [cubic]
        cols = [np.pad(g, (i, 34-len(g)-i)) for g in partials for i in range(35-len(g))]
        for j in (1, 2):
            # Nonnegative part of t^(-j) times s or r times each section.
            def keep(a):
                return np.array([0 if i < j else x for i, x in enumerate(a)])
            value = sum(mul(g, keep(a)) for g, a in zip(base, v))
            if h == 1:
                value += mul(du, b, keep(mul(c, u))) + mul(dw, keep(mul(b, c, ell)))
            else:
                value += mul(du, keep(mul(b, c, u))) + mul(dw, c, keep(mul(b, ell)))
            value %= 5
            assert not np.any(value[:j]) and not np.any(value[j+34:])
            cols.append(value[j:j+34])
        m = np.column_stack(cols)
        assert m.shape == (34, 33) and rank(m) <= 32
        blocks.append(m)
    return blocks


def tangent(f, jac):
    red, piv = echelon(np.column_stack([jac, np.eye(37, dtype=np.int64)]), True, 5)
    free = [i for i in range(44) if i not in piv]
    fixed = echelon(frame(f)[:, free], prime=5)[1]
    vectors = kernel(jac)[[i for i in range(len(free)) if i not in fixed]]
    assert rank(np.vstack([frame(f), vectors])) == len(free)
    r = 44-len(free)
    return vectors, piv[:r], red[:r, 44:]


def all_tangents(f, jac, blocks):
    tangents = [np.pad(tangent(f, jac)[0], ((0, 0), (0, 66)))]
    for h, matrix in enumerate(blocks):
        # Eliminate one coefficient of D or E by the second projective frame.
        omit = 27+next(i for i, x in enumerate(f[6+h]) if x)
        keep = [i for i in range(33) if i != omit]
        k = kernel(matrix[:, keep])
        assert len(k) == 32-rank(matrix)
        v = np.zeros((len(k), 110), dtype=np.int64)
        v[:, 44+33*h+np.array(keep)] = k
        tangents.append(v)
    return np.vstack(tangents)


# A scalar here is a polynomial in t with coefficients modulo epsilon^3.
def jet(x):
    return np.array([np.asarray(x), np.zeros_like(x), np.zeros_like(x)], dtype=np.int64)


def add(*terms):
    n = max(x.shape[1] for x in terms)
    result = np.zeros((3, n), dtype=np.int64)
    for x in terms:
        result[:, :x.shape[1]] += x
    return result % 5


def times(a, b):
    return np.stack([sum(np.convolve(a[i], b[k-i]) for i in range(k+1)) % 5 for k in range(3)])


def second(f, weights, direction):
    """Actual order-two error on the first chart, with no global second correction."""
    fixed, one, two = np.split(direction, [44, 77])
    basic = [jet(a) for a in f]
    for x, y in zip(basic, np.split(fixed, SPLIT)):
        x[1] = y
    *v, ell, u, b, c = basic
    d, e = jet([0]*4), jet([0]*4)
    d[1], e[1] = one[27:31], two[27:31]
    bc, cd, be = times(b, c), times(c, d), times(b, e)

    def product(a, z):
        # s^2 = Cr - Es - CD, sr = BC, r^2 = Bs + Dr + BE.
        a0, a1, a2 = a
        z0, z1, z2 = z
        ss, rr = times(a1, z1), times(a2, z2)
        sr = add(times(a1, z2), times(a2, z1))
        return [add(times(a0, z0), times(bc, sr), -times(cd, ss), times(be, rr)),
                add(times(a1, z0), times(a0, z1), -times(e, ss), times(b, rr)),
                add(times(a2, z0), times(a0, z2), times(c, ss), times(d, rr))]

    def empty():
        return [jet([0]*7), jet([0]*4), jet([0]*4)]

    slots = [empty() for _ in range(6)]
    for slot, x in zip(slots[:4], v):
        slot[0] = x
    slots[4][1], slots[5][2] = u, ell
    pic = [jet([0]), jet([0, 0]), jet([0, 0])]
    for h, vec in enumerate((one, two), 1):
        for i in range(4):
            slots[i][h][1] = vec[4*i:4*i+4]
        cut = 20 if h == 1 else 23
        slots[4][(1+h) % 3][1] = vec[16:cut]
        slots[5][(2+h) % 3][1] = vec[cut:27]
        pic[h][1] = vec[31:33][::-1]

    def restriction(slot):
        # The transition is 1 - pic/t^2. Solve by two iterations.
        a = slot
        for _ in range(2):
            parts = product(a, pic)
            a = [add(x, y[:, 2:]) for x, y in zip(slot, parts)]
        sq = product(a, a)
        return product(product(sq, sq), sq)

    values = [restriction(x) for x in slots]
    out = []
    for i, size in enumerate((37, 34, 34)):
        val = add(*(w*x[i] for w, x in zip((*weights, 1, 1), values)))
        assert not np.any(val[:2]) and not np.any(val[2, size:])
        out.append(val[2, :size])
    return out


def quadrics(f, weights, matrices, vectors):
    left = [kernel(m.T) for m in matrices]

    def value(x):
        return np.concatenate([m @ v % 5 for m, v in zip(left, second(f, weights, x))])

    diag = [value(v) for v in vectors]
    rows = [{} for _ in range(len(diag[0]))]
    for i, v in enumerate(vectors):
        for j in range(i+1):
            a = tuple(int(i == k)+int(j == k) for k in range(len(vectors)))
            col = diag[i] if i == j else (value(v+vectors[j])-diag[i]-diag[j]) % 5
            for row, c in zip(rows, col):
                if c:
                    row[a] = int(c)
    return rows


@lru_cache(None)
def mons(h, k):
    return list(monomials(k, h))


def total(x, y):
    return tuple(i+j for i, j in zip(x, y))


def invariant_series(f, weights, jac, plane, order):
    """Eliminate the linear image in three variables on a tangent hyperplane."""
    mot, piv, inverse = tangent(f, jac)
    # Index the eight binary forms by the parameter monomial.
    jets = {(0, 0, 0): f}
    for a, x in zip(np.eye(3, dtype=int), plane @ mot % 5):
        jets[tuple(a)] = np.split(x, SPLIT)
    left = kernel(jac.T)
    rows = [{} for _ in left]
    for k in range(2, order+1):
        def product(x, y):
            out = defaultdict(int)
            for a, v in x.items():
                for b, w in y.items():
                    if sum(a)+sum(b) <= k:
                        out[total(a, b)] += np.convolve(v, w)
            return {a: v % 5 for a, v in out.items() if np.any(v % 5)}

        def sixth(x):
            fifth = {}
            for a, v in x.items():
                if 5*sum(a) <= k:
                    y = np.zeros(5*len(v)-4, dtype=np.int64)
                    y[::5] = v
                    fifth[tuple(5*i for i in a)] = y
            return product(fifth, x)

        *base, ell, u, b, c = [{a: s[i] for a, s in jets.items() if any(s[i])} for i in range(8)]
        b2, c2 = product(b, b), product(c, c)
        common = product(b2, c2)
        terms = [sixth(v) for v in base] + [product(common, product(b2, sixth(ell))),
                                           product(common, product(c2, sixth(u)))]
        for a in mons(3, k):
            v = np.zeros(37, dtype=np.int64)
            for term, w in zip(terms, (*weights, 1, 1)):
                if a in term:
                    v += w*term[a]
            x = np.zeros(44, dtype=np.int64)
            x[piv] = -inverse @ v % 5
            assert not np.any(inverse @ (jac @ x + v) % 5)
            jets[a] = np.split(x, SPLIT)
            for row, c0 in zip(rows, left @ v % 5):
                if c0:
                    row[a] = int(c0)
    return rows


def truncated(rows, h, n):
    """Cumulative monomial order by degree. Compute each graded quotient size."""
    basis = [a for k in range(n+1) for a in mons(h, k)]
    index = {a: i for i, a in enumerate(basis)}
    pivots = {}
    counts = Counter()
    for row in rows:
        if not row:
            continue
        order = min(map(sum, row))
        for k in range(n-order+1):
            cols = [(b, c) for b, c in row.items() if sum(b)+k <= n]
            for a in mons(h, k):
                v = {index[total(a, b)]: c for b, c in cols}
                while v:
                    j = min(v)
                    x = v.pop(j)
                    if j not in pivots:
                        inv = pow(x, -1, 5)
                        pivots[j] = {i: y*inv % 5 for i, y in v.items()}
                        counts[sum(basis[j])] += 1
                        break
                    for i, y in pivots[j].items():
                        z = (v.get(i, 0)-x*y) % 5
                        if z:
                            v[i] = z
                        else:
                            v.pop(i, None)
    return tuple(len(mons(h, k))-counts[k] for k in range(n+1))


def check_germ(f, w, jac):
    blocks = moving_blocks(f, w)
    matrices = (jac, *blocks)
    dims = (rank(jac), *map(rank, blocks))
    vectors = all_tangents(f, jac, blocks)
    n = len(vectors)
    if n == 1:
        return dims, (1,)
    if dims == (34, 32, 32):
        plane = np.column_stack([np.eye(3, dtype=np.int64), [2, 2, 3]])
        equations = invariant_series(f, w, jac, plane, 15)
        result = truncated(equations, 3, 15)
        assert result[-1] == 0
        return dims, result
    for col in ([4, 3, 2, 1], [3, 4, 4, 2], [2, 2, 3, 4], [1, 1, 1, 1], [0, 0, 0, 0]):
        plane = np.column_stack([np.eye(n-1, dtype=np.int64), col[:n-1]])
        equations = quadrics(f, w, matrices, plane @ vectors % 5)
        result = truncated(equations, n-1, n)
        if result[-1] == 0:
            return dims, result
    raise AssertionError((dims, f, w))


if __name__ == '__main__':
    counts = Counter(check_germ(f, w, jac) for f, w, jac in models())
    assert counts == {
        ((37, 32, 32), (1,)): 26,
        ((36, 32, 32), (1, 1, 0)): 16,
        ((35, 31, 31), (1, 4, 6, 4, 1, 0)): 8,
        ((37, 30, 30), (1, 4, 2, 0, 0, 0)): 6,
        ((37, 30, 30), (1, 4, 6, 4, 1, 0)): 2,
        ((34, 32, 32), (1, 3, 6, 10, 15, 19, 21, 21, 19, 15, 11, 7, 4, 2, 1, 0)): 2,
        ((34, 32, 32), (1, 3, 6, 10, 15, 19, 21, 21, 19, 15, 10, 6, 3, 1, 0, 0)): 2,
    }
    for (ranks, hilbert), count in sorted(counts.items()):
        print(count, 'data with ranks', ranks, 'and finite slice', hilbert)
    print('All 62 full map germs have dimension one.')
