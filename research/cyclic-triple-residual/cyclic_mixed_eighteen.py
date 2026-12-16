"""Mixed cyclic covers of degree eighteen on the reduction at five.

The slots are V,P,X,Y,L,U,B,C. Keep B,C,U,L over F_5 and allow the first
four rows over F_25. A diagonalized Gram matrix is represented by four rows
over F_5 and four nonzero weights. This avoids field extension arithmetic.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations

import numpy as np
import sympy as sp

from cyclic_genus_four import kernel, rank
from cyclic_mixed_branch import branch_pairs, forms, mul
from small_denominator_bound import echelon, polynomial, source

SPLIT = (7, 14, 21, 28, 32, 36, 40)
ONES = (1, 1, 1, 1)


def exponents(t):
    """Substitute (sU,V,P,X,Y,rL), using s^3=BC^2, r^3=B^2C, sr=BC."""
    i, j, k, h, m, n = t
    assert (i-n) % 3 == 0
    return j, k, h, m, n, i, (i+2*n)//3, (2*i+n)//3


def gram_map():
    i, j = np.tril_indices(7)
    sym = np.array([[int(5*r+s == k)+int(r != s and 5*s+r == k)
                     for r, s in zip(i, j)] for k in range(37)], dtype=np.int64)
    skew = np.array([[int(5*r+s == k)-int(5*s+r == k)
                      for r, s in zip(i, j) if r != s] for k in range(37)], dtype=np.int64)
    assert rank(sym) == 27 and rank(skew) == 21
    red, piv = echelon(np.column_stack([sym, np.eye(37, dtype=np.int64)]), True, 5)
    inverse = np.zeros_like(sym.T)
    inverse[piv[:27]] = red[:27, 28:]
    return sym, i, j, kernel(sym.T), inverse, kernel(sym)[0]


def batch_rank(matrices):
    """Eliminate the 7 by 7 symmetric matrices in batches, with separate pivots."""
    g = matrices.copy()
    n = len(g)
    rr = np.zeros(n, dtype=np.int64)
    ii = np.arange(n)
    for j in range(7):
        available = (g[:, :, j] != 0) & (np.arange(7) >= rr[:, None])
        k = np.where(available.any(axis=1), available.argmax(axis=1), rr)
        g[ii, rr], g[ii, k] = g[ii, k], g[ii, rr]
        row = g[ii, rr]
        scale = np.array([0, 1, 3, 2, 4])[row[:, j]]
        mult = g[:, :, j]*scale[:, None]
        mult[ii, rr] = 0
        g = (g-mult[:, :, None]*row[:, None, :]) % 5
        rr += scale != 0
    return rr


def diagonalize(g):
    basis = np.eye(7, dtype=np.int64)
    for k in range(4):
        v = basis.T @ g @ basis % 5
        j = next((i for i in range(k, 7) if v[i, i]), None)
        if j is None:
            i, j = next((i, j) for i in range(k, 7) for j in range(i+1, 7) if v[i, j])
            basis[:, j] = (basis[:, j]+basis[:, i]) % 5
        basis[:, [k, j]] = basis[:, [j, k]]
        row = basis[:, k] @ g @ basis % 5
        basis[:, k+1:] = (basis[:, k+1:]-np.outer(basis[:, k], row[k+1:])*pow(int(row[k]), -1, 5)) % 5
    weights = np.diag(basis.T @ g @ basis % 5)[:4]
    rows = echelon(np.column_stack([basis, np.eye(7, dtype=np.int64)]), True, 5)[0][:4, 7:]
    assert rank(rows) == 4 and not np.any((rows.T @ np.diag(weights) @ rows-g) % 5)
    return rows, weights


def census():
    assert {m: c % 5 for m, c in polynomial.items() if c % 5} == {
        tuple(6*int(i == j) for i in range(6)): 2 for j in range(6)}
    assert source == (3, 0, 0, 3, 0, 0)
    sym, i, j, constraints, inverse, direction = gram_map()
    us, ls = list(forms(3)), list(forms(3, False))
    u6, l6 = (np.stack([mul(*([v]*6)) for v in pool]) for pool in (us, ls))

    def shifted(sixth, cube):
        h = mul(cube, cube)
        return sixth @ np.stack([np.pad(h, (k, 18-k)) for k in range(19)]) % 5

    pairs = list(branch_pairs())
    assert (len(pairs), len(us), len(ls)) == (285, 156, 624)
    counts, dependent = Counter(), Counter()
    for b, c in pairs:
        x = shifted(u6, mul(b, c, c))
        y = shifted(l6, mul(b, b, c))
        table = defaultdict(list)
        for k, w in enumerate(y @ constraints.T % 5):
            table[tuple(w)].append(k)
        matches = [(h, k) for h, w in enumerate(-x @ constraints.T % 5) for k in table[tuple(w)]]
        if not matches:
            continue
        h, k = np.array(matches).T
        rhs = -(x[h]+y[k]) % 5
        sol = rhs @ inverse.T % 5
        assert not np.any((sol @ sym.T-rhs) % 5)
        values = (sol[:, None, :]+np.arange(5)[None, :, None]*direction) % 5
        g = np.zeros((5*len(matches), 7, 7), dtype=np.int64)
        g[:, i, j] = g[:, j, i] = values.reshape(-1, len(i))
        ranks = batch_rank(g)
        counts.update(ranks.tolist())
        for ix in np.flatnonzero(ranks < 4):
            h, k = matches[ix//5]
            ell, u = ls[k], us[h]
            if ranks[ix] == 2:
                assert u == c and ell in (b, tuple(-z % 5 for z in b))
                a, d = mul(b, b), mul(c, c)
                assert not np.any((g[ix]+np.outer(a, d)+np.outer(d, a)) % 5)
                dependent['cone'] += 1
            else:
                # In rank three the rows of the Gram matrix span all base forms.
                data = tuple(g[ix])+(ell, u, b, c)
                if base_point(binary(data)):
                    dependent['base'] += 1
                else:
                    assert ell[0] == u[0] == 0 and b[0]*c[0]
                    dependent['collision'] += 1
        for ix in np.flatnonzero(ranks == 4):
            rows, weights = diagonalize(g[ix])
            h, k = matches[ix//5]
            yield tuple(rows)+(ls[k], us[h], b, c), weights
    assert dependent == {'cone': 570, 'base': 372, 'collision': 4}
    assert counts == {2: 570, 3: 376, 4: 1146, 5: 3886, 6: 28948, 7: 88714}
    print('24,728 matches. Gram ranks 2 through 7:', [counts[k] for k in range(2, 8)])


def binary(f):
    t = sp.Symbol('t')
    return [sp.Poly(sum(int(x)*t**j for j, x in enumerate(z)), t, modulus=5) for z in f]


def common(polys, degrees):
    # Test also at infinity by keeping track of homogeneous degrees.
    return reduce(sp.Poly.gcd, polys).degree() > 0 or all(
        p.degree() < d for p, d in zip(polys, degrees))


def base_point(polys):
    *v, ell, u, b, c = polys
    return common(v+[u, ell], [6]*len(v)+[3, 3]) or common(v+[b*c], [6]*(len(v)+1))


def collision(polys):
    """Find distinct base points in one orbit of image points over the closure."""
    *v, ell, u, b, c = [a.as_expr() for a in polys]
    t, z = sp.symbols('t z')
    eq = [sp.cancel((a*q.subs(t, z)-q*a.subs(t, z))/(t-z)) for a, q in combinations(v, 2)]
    first, last = sp.groebner(eq, t, z, modulus=5)
    root = t-first
    assert not root.has(t) and not last.has(t)
    g = sp.Poly(last, z, modulus=5)

    def value(f, x):
        # Evaluate f(x) in F_5[z]/g by Horner's rule.
        y = sp.Poly(0, z, modulus=5)
        for coeff in sp.Poly(f, t, modulus=5).all_coeffs():
            y = (y*x+int(coeff)).rem(g)
        return y

    p, q = [sp.Poly(x, z, modulus=5) for x in (root, z)]
    assert g.gcd(p-q).degree() == 0
    pairs = [(value(a, p), value(a, q)) for a in v]
    for (a, d), (x, y) in combinations(pairs, 2):
        assert (a*y-d*x).rem(g).is_zero
    for a, d in ((b*c*ell*u, 2), (b*b*c*ell**3, 3), (b*c*c*u**3, 3)):
        left, right = value(a, p), value(a, q)
        for x, y in pairs:
            g = g.gcd(left*y**d-right*x**d)
    assert g.degree() > 0


def map_type(f):
    polys = binary(f)
    *v, ell, u, b, c = polys
    if base_point(polys):
        return 'base'
    if common([b, u], (3, 3)) or common([c, ell], (3, 3)):
        return 'branch'
    assert not common(v, [6]*4)
    if image_span(f, 4) == 25:
        assert not common([u, ell], (3, 3))
        return 'embedded'
    if rank(np.stack([z[-2:] for z in f[:4]])) == 2 and reduce(
            sp.Poly.gcd, (a.diff()*q-a*q.diff() for a, q in combinations(v, 2))).degree() == 0:
        collision(polys)
        return 'immersed'
    # A stationary point of the base map, away from u*w=0. Here u^3,w^3
    # may replace u,w in the projective differential.
    stationary = reduce(sp.Poly.gcd, (a.diff()*q-a*q.diff() for a, q in combinations(v, 2)))
    for g in (b*c**2*u**3, b**2*c*ell**3):
        for a in v:
            stationary = stationary.gcd(g.diff()*a-3*g*a.diff())
    assert stationary.degree() > 0 and stationary.gcd(b*c*u*ell).degree() == 0
    return 'stationary'


def image_span(f, d):
    """Rank of invariant degree-d ambient forms on the quotient line."""
    *v, ell, u, b, c = f
    gens = [(a, 1) for a in v] + [(mul(b, c, ell, u), 2), (mul(b, b, c, ell, ell, ell), 3),
                                  (mul(b, c, c, u, u, u), 3)]
    spans = [np.array([[1]], dtype=np.int64)]
    for i in range(1, d+1):
        rows = np.stack([mul(g, a) for g, k in gens if k <= i for a in spans[i-k]])
        red, piv = echelon(rows, prime=5)
        spans.append(red[:len(piv)])
    return len(spans[-1])


def jacobian(f, weights=ONES):
    *v, ell, u, b, c = f
    a, h = mul(b, b, c), mul(b, c, c)
    partials = [w*mul(*([x]*5)) for w, x in zip(weights, v)] + [
        mul(a, a, *([ell]*5)), mul(h, h, *([u]*5)),
        4*mul(a, b, c, *([ell]*6))+2*mul(h, c, c, *([u]*6)),
        2*mul(a, b, b, *([ell]*6))+4*mul(h, b, c, *([u]*6))]
    return np.column_stack([np.pad(df, (i, len(z)-1-i))
                            for df, z in zip(partials, f) for i in range(len(z))]) % 5


def frame(f):
    def linear(z):
        a = np.array([(len(z)-1-i)*c for i, c in enumerate(z)])
        b = np.array([i*c for i, c in enumerate(z)])
        return np.stack([a, np.roll(a, 1), np.roll(b, -1), b])
    scales = [(0, 0, 0, 0, -1, 0, 2, -1), (0, 0, 0, 0, 0, -1, -1, 2)]
    return np.vstack([np.column_stack([linear(v) for v in f])]
                     + [np.concatenate([i*np.array(v) for i, v in zip(s, f)]) for s in scales]) % 5


def models():
    stats = Counter()
    for f, w in census():
        split = int(np.prod(w)) % 5 in (1, 4)
        kind = map_type(f)
        stats[split, kind] += 1
        if kind not in ('immersed', 'embedded'):
            continue
        j = jacobian(f, w)
        assert j.shape == (37, 44) and rank(frame(f)) == 6 and not np.any(j @ frame(f).T % 5)
        twisted = np.delete(j[:-1], np.cumsum(list(map(len, f)))-1, axis=1)
        stats[split, rank(j), 36-rank(twisted)] += 1
        yield f, w, j
    assert stats == {
        (True, 'base'): 312, (True, 'branch'): 6, (True, 'stationary'): 6,
        (True, 'immersed'): 6, (True, 'embedded'): 36,
        (False, 'base'): 744, (False, 'branch'): 16, (False, 'immersed'): 4, (False, 'embedded'): 16,
        (True, 37, 2): 20, (True, 36, 2): 10, (True, 35, 3): 8, (True, 34, 4): 4,
        (False, 37, 2): 14, (False, 36, 2): 6,
    }
    print('62 immersed data including 52 embeddings. Ranks 37,36,35,34 occur 34,16,8,4 times.')


if __name__ == '__main__':
    assert len(list(models())) == 62
