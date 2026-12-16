"""Quadratic-field Gram search and the rank-one jet calculation.

See cyclic-quartic-field.md. Integers a + 5*b encode a + b*lambda, lambda^2=3.
Binary forms have ascending t-degree on s = 1. The C++ helper is compiled
in a temporary directory. Every returned candidate is checked by coefficients.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np

import cyclic_quartic_full as full
import cyclic_quartic_low as low
import cyclic_quartic_radical_lift as large
from cyclic_quartic_double import D, ST, record
from cyclic_quartic_double_unitary import jac, mm, neg, red, times as mul, twist_three
from cyclic_quartic_exchanges import IDX, THIRDS, UNITS, products, vectors
from cyclic_quartic_full import ev, inv, ker, pair_ring, rank25, up
from cyclic_quartic_radical import inverse, plus, pw, times


def enumerate_pairs():
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'field')
        src = Path(__file__).with_suffix('.cpp')
        subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra', str(src), '-o', exe],
                       check=True)
        p = subprocess.run([exe], text=True, capture_output=True, check=True)
    nb, nz = (25**5-1)//12, (13**4*25**3-1)//3
    assert p.stderr.split() == ['b', str(nb), 'count', str(nz), 'hits', '3410']
    data = np.fromstring(p.stdout, sep=' ', dtype=int).reshape(-1, 8)
    assert len(data) == len(np.unique(data, axis=0)) == 3410
    print(f'{nb:,} quartics and {nz:,} sextics. {len(data):,} matches before smoothness.')
    return data


def gcd(a, b):
    a, b = a.copy(), b.copy()
    while np.any(b):
        n = np.flatnonzero(b)[-1]
        for j in range(len(a)-1, n-1, -1):
            a[j-n:j+1] = plus(a[j-n:j+1], neg[times(a[j], inverse[b[n]], b[:n+1])])
        a, b = b, a
    return a[:np.flatnonzero(a)[-1]+1]


def squarefree(z):
    return np.any(z[5:]) and len(gcd(z, times(np.arange(1, 7) % 5, z[1:]))) == 1


def gram_data(data):
    # Decode values at 0,1,2,3,4,lambda,infinity by interpolation.
    grid = np.ones((7, 7), int)
    for j in range(1, 7):
        grid[:6, j] = times(np.arange(6), grid[:6, j-1])
    grid[-1, :-1] = 0
    b = data[:, 0, None]//25**np.arange(5) % 25
    first = b[np.arange(len(b)), np.argmax(b != 0, axis=1)]
    assert np.all(np.isin(first, [1, 5]))
    z = mm(data[:, 1:], inv(grid).T)
    assert np.array_equal(mm(z, grid.T), data[:, 1:])
    vals = data[:, [1, 3, 4, 7, 2, 5, 6]]
    first = vals[np.arange(len(z)), np.argmax(vals != 0, axis=1)]
    assert np.all(first) and np.all(first == times(first[:, None], THIRDS).min(axis=1))
    phi = plus(products(b, b, b, D[None, :]), neg[times(3, products(z, z, z))])
    grams = phi[:, IDX]
    assert not np.any(phi[:, [4, 9, 14]])
    assert np.array_equal(grams, pw(grams.transpose(0, 2, 1), 5))
    count, old = Counter(), Counter()
    cases, additional = [], []
    for f, h, g in zip(z, b, grams):
        if not squarefree(f):
            continue
        r = rank25(g)
        count[r] += 1
        if np.all(h < 5) and any(np.all(times(a, f) < 5) for a in THIRDS):
            old[r] += 1
        elif r in (2, 3):
            additional.append((f, h, g))
        if r == 1:
            i = np.flatnonzero(g.diagonal())[0]
            u = np.flatnonzero(pw(np.arange(25), 6) == inverse[g[i, i]])[0]
            k = times(u, g[i])
            assert np.array_equal(times(pw(k[:, None], 5), k), g)
            cases.append((f, h, k))
    assert count == {1: 4, 2: 18, 3: 374, 4: 1480}
    assert old == {2: 4, 3: 30, 4: 56}
    print('Smooth pairs by rank', dict(sorted(count.items())), 'over five', dict(sorted(old.items())))
    return cases, additional


def divide(f, k):
    assert k[0] and k[-1]
    a = f.copy()
    out = np.empty(len(f)-len(k)+1, int)
    for j in range(len(out)):
        out[j] = times(inverse[k[0]], a[j])
        a[j:j+len(k)] = plus(a[j:j+len(k)], neg[times(out[j], k)])
    assert not np.any(a)
    return out


def linearization(z, b, k):
    g, l = divide(z, k), divide(b, k)
    assert np.array_equal(plus(mul(k, k, k), times(3, mul(g, g, g))), mul(D, l, l, l))
    for t in (1, 4):
        assert plus(*times(k, ev(3, t))) and plus(*times(z, ev(6, t)))
    assert np.count_nonzero([plus(*times(l, ev(1, t))) for t in (1, 4)]) == 1
    zero = np.zeros(4, int)
    grad = [mul(*[k]*5), np.zeros(16, int), np.zeros(16, int),
            times(4, mul(z, z)), times(2, mul(D, b, b)), np.zeros(12, int)]
    j = jac([grad], 0)[:, :24]
    odd = twist_three(j, [k, zero, zero, z, b])
    j = np.c_[j[:, :4], j[:, 12:]]
    tangent = np.array([np.r_[v, times(2, mul(g, v)), times(2, mul(l, v))]
                        for v in np.eye(4, dtype=int)]).T
    assert rank25(j) == 12 and rank25(odd) == 6
    assert not np.any(mm(j, tangent))
    return j, odd, tangent


def solve(a, rhs):
    u, p = red(np.c_[a, rhs])
    assert a.shape[1] not in p
    v = np.zeros(a.shape[1], int)
    v[p] = u[:len(p), -1]
    assert np.array_equal(mm(a, v[:, None]).ravel(), rhs)
    return v


def coefficient(rows, n):
    """Coefficient of tau^n of A^6+3 Z^3-D B^3 in characteristic five."""
    a, z, b = np.split(rows, [4, 11], axis=1)
    out = np.zeros(19, int)
    for i in range(n//5+1):
        fifth = np.zeros(16, int)
        fifth[::5] = pw(a[i], 5)
        out = plus(out, mul(fifth, a[n-5*i]))
    for i in range(n+1):
        for j in range(n-i+1):
            h = n-i-j
            out = plus(out, times(3, mul(z[i], z[j], z[h])), neg[mul(D, b[i], b[j], b[h])])
    return out


def jets(z, b, k):
    j, _, tangent = linearization(z, b, k)
    basis = np.eye(4, dtype=int)[:3]  # representatives modulo k
    k4 = mul(k, k, k, k)
    products2 = np.stack([mul(k4, r, s) for r, s in product(basis, repeat=2)]).T
    obstruction = mm(ker(j.T), products2)
    assert rank25(obstruction) == 1
    q = obstruction[np.any(obstruction, axis=1)][0].reshape(3, 3)
    assert np.array_equal(q, q.T) and rank25(q) == 3
    vs = vectors(3, 25)[1:]
    vs = vs[vs[np.arange(len(vs)), np.argmax(vs != 0, axis=1)] == 1]
    vs = vs[plus(*times(mm(vs, q), vs).T) == 0]
    assert len(vs) == 26
    multiples = np.stack([mul(k, k, w) for w in np.eye(13, dtype=int)]).T
    assert rank25(np.c_[multiples, j]) == 13
    for v in vs:
        r = np.r_[v, 0]
        rows = np.zeros((6, 16), int)
        rows[0] = np.r_[k, z, b]
        rows[1] = mm(tangent, r[:, None]).ravel()
        err = coefficient(rows, 2)
        assert np.array_equal(err, times(3, mul(k4, r, r)))
        rows[2] = solve(j, neg[err])
        # Change the previous coefficient along the kernel. The cross
        # coefficient is 2*3=1 in this field.
        cross = np.stack([mul(k4, r, s) for s in basis]).T
        aug = np.c_[j, cross]
        assert rank25(aug) == 13
        for n in (3, 4):
            step = solve(aug, neg[coefficient(rows, n)])
            rows[n] = step[:16]
            rows[n-1] = plus(rows[n-1], mm(tangent[:, :3], step[16:, None]).ravel())
        assert all(not np.any(coefficient(rows, n)) for n in range(5))
        assert rank25(np.c_[multiples, coefficient(rows, 5)]) == 14
    print('K', k.tolist(), 'ranks 12, 6 and 3. All 26 projective jets pass order 4 and fail order 5.')


def phase_triples():
    field = np.arange(1, 25)
    phases = set()
    for eta, p, q in product(field[pw(field, 6) == 4], UNITS, UNITS):
        roots = field[times(field, field, eta, q) == pw(p, 3)]
        assert len(roots) == 2
        for h in roots:
            phases.add((times(pw(p, 3), q), times(h, pw(q, 3)), times(eta, h, q)))
    assert len(phases) == 72
    return np.array(sorted(phases))


def marked_frames(z, k):
    # At both marks z has two nonzero values over the quadratic field.
    field = np.arange(25)
    zm = np.concatenate([field[pw(field, 2) == plus(*times(z, ev(6, t)))] for t in (1, 4)])
    assert len(zm) == 4 and np.all(zm)
    km = np.repeat([plus(*times(k, ev(3, t))) for t in (1, 4)], 2)
    signs = np.array([1, 1, 4, 4])
    coeff = vectors(2, 25)
    norm = plus(pw(coeff[:, 0], 6), times(2, pw(coeff[:, 1], 6)))
    coeff = coeff[norm == 1]
    first = coeff[np.arange(len(coeff)), np.argmax(coeff != 0, axis=1)]
    coeff = coeff[first == np.min(times(first[:, None], UNITS), axis=1)]
    assert len(coeff) == 20
    for a, b in coeff:
        c, d = neg[times(2, pw(b, 5))], pw(a, 5)
        norm = plus(pw(c, 6), times(2, pw(d, 6)))
        c, d = times(field[pw(field, 6) == inverse[norm]][0], np.array([c, d]))
        frame = np.array([[a, b], [c, d]])
        assert np.array_equal(mm(pw(frame.T, 5), frame), np.diag([1, 3]))
        tm, ym = mm(frame, np.stack([km, zm]))
        if not np.all(ym):
            assert np.all(tm[ym == 0])
            continue
        targets = times(4, pw(tm, 3), inverse[ym])
        # Allow all square roots, including nonrational ones.
        ext = np.arange(625)
        roots = [ext[large.times(ext, ext) == w] for w in targets]
        for vals in product(*roots):
            if large.plus(*large.times(np.array(vals), large.INV[zm], signs)):
                continue
            h = np.array(vals)
            assert np.all(h < 25)
            nc = times(3, plus(h[0], neg[h[1]]), inverse[zm[0]])
            h0, h1 = plus(h[::2], neg[times(nc, zm[::2])])
            na, nb = times(3, plus(h0, h1)), times(3, plus(h0, neg[h1]))
            assert np.array_equal(plus(na, times(nb, signs), times(nc, zm)), h)
            # f=T/v and X=y/v have slope (p/q)*b/d along Delta.
            # The phases have sixth power one.
            assert b and d and pw(times(b, inverse[d]), 6) == 2
            yield (a, b, c, d), (na, nb, nc)


def vx_test(z, b, k, phases):
    even, odd, _ = linearization(z, b, k)
    le, lo = ker(even.T), ker(odd.T)
    pair = pair_ring(up(z))

    def project(u, r=1):
        return np.r_[mm(le, u.a.code(r, 19)[:, None]).ravel(),
                     mm(lo, u.b.code(r, 16)[:, None]).ravel()]

    frames = list(marked_frames(z, k))
    assert len(frames) == 8 and len({a for a, _ in frames}) == 2
    counts = Counter()
    for (a0, a1, c0, c1), (na, nb, nc) in frames:
        t = pair(up(times(a0, k)), up(a1))
        y = pair(up(times(c0, k)), up(c1))
        r = pair(up(mul(ST, b)))
        e = project(7*(t**6+y**6+pair(-1*up(D)*up(b)**3)), 5)
        fix = project(r*t**3*y)
        n = pair(up(np.array([na, nb, 0, 0])), up(nc))
        u = pair(up(np.array([1, 0, 4, 0])))
        v = pair(up(np.array([0, 1, 0, 4])))
        f = t**3*y
        # Coefficients in 1,i,j,i^2,ij,j^2. The first mixed term is
        # (n+i*u+j*v)^2 T^3 y after absorbing the phases in the marks.
        base = np.array([plus(e, project(n**2*f)), project(2*n*u*f), project(2*n*v*f),
                         project(u**2*f), project(2*u*v*f), project(v**2*f)])
        lin = np.array([[project(m*w) for m in (n, u, v)] for w in (r*y**3, r**2*y)])
        terms = mm(phases[:, 1:], lin.reshape(2, -1)).reshape(-1, 3, 17)
        eq = np.broadcast_to(base, (len(phases), 6, 17)).copy()
        eq[:, :3] = plus(eq[:, :3], terms)
        eq[:, 0] = plus(eq[:, 0], times(phases[:, 0, None], fix))
        for m in eq:
            line = ker(m.T)
            assert len(line) == 1 and line[0, 0]
            i, j, ii, ij, jj = times(line[0, 1:], inverse[line[0, 0]])
            counts[sum([int(times(i, i) == ii), int(times(i, j) == ij),
                        int(times(j, j) == jj)])] += 1
    assert counts == {0: 528, 1: 48}
    print('Both marked frames have slope of sixth power 2 along the divisor.')
    print('Support v,x. All 576 tests fail the three required product identities jointly.')


def split(g):
    """Split a Hermitian form, including a possible zero diagonal."""
    h, rows = g.copy(), []
    while np.any(h):
        if np.any(h.diagonal()):
            j = np.flatnonzero(h.diagonal())[0]
            w, r = h[j], h[j, j]
        else:
            i, j = np.argwhere(h != 0)[0]
            a = 1 if h[i, j] % 5 else 5
            w = plus(h[i], times(a, h[j]))
            r = plus(w[i], times(pw(a, 5), w[j]))
        assert 0 < r < 5
        v = times(np.flatnonzero(pw(np.arange(25), 6) == inverse[r])[0], w)
        h = plus(h, neg[times(pw(v[:, None], 5), v)])
        rows.append(v)
    k = np.stack(rows)
    assert np.array_equal(mm(pw(k.T, 5), k), g)
    return k


def normal(z, b):
    c = b[np.flatnonzero(b)[0]]
    u = times(1 if pw(c, 12) == 1 else 5, inverse[c])
    return (*times(u, b), *min(tuple(times(u, t, z)) for t in THIRDS))


def orbit(z, b):
    for conj, ex, sign in product((1, 5), (1, -1), (1, 4)):
        yield normal(*[times(pw(x[::ex], conj), np.array([1, sign]*(len(x)//2)+[1]))
                       for x in (z, b)])


def free_pairs(data):
    table = {2: [], 3: []}
    excluded = Counter()
    for z, b, g in data:
        k = split(g)
        common = z
        for row in k:
            common = gcd(common, row)
        infinity = int(not z[-1] and not np.any(k[:, -1]))
        if len(common)-1+infinity:
            # A shared branch point is a base point of all four rows.
            assert len(common)-1+infinity == 1
            assert len(gcd(common, b)) == len(common) and not (infinity and b[-1])
            excluded[len(k)] += 1
        else:
            table[len(k)].append((z, b, g))
    assert excluded == {2: 8, 3: 4}
    assert len(table[2]) == 6 and len(table[3]) == 340
    return table[2], table[3]


def other_ranks(data):
    small, big = free_pairs(data)
    index = {normal(z, b): i for i, (z, b, _) in enumerate(big)}
    assert len(index) == len(big)
    seen, ranks, hits = set(), np.zeros(5, int), np.zeros(5, int)
    reps = single = frames = 0
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'frames')
        src = Path(__file__).with_name('cyclic_quartic_full.cpp')
        subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra', str(src), '-o', exe],
                       check=True)

        def count(args, packed):
            p = subprocess.run([exe, *args], input=' '.join(map(str, packed)), text=True,
                               capture_output=True, check=True)
            stats = np.fromstring(p.stderr, sep=' ', dtype=int)
            assert len(stats) == 11 and stats[0] == 406
            rows = np.fromstring(p.stdout, sep=' ', dtype=int).reshape(-1, 19)
            assert len(rows) == len(np.unique(rows, axis=0))
            assert np.array_equal(np.bincount(rows[:, 0], minlength=5), stats[6:])
            return stats, rows

        for z, b, g in small:
            matrices = low.prepare(z, b, g, split)
            assert matrices[-1][0] == 2
            stats, rows = count(['--rank-three'], matrices[-1])
            assert not len(rows) and not np.any(stats[2:])
            frames += stats[1]
        for i, (z, b, g) in enumerate(big):
            group = {index[key] for key in orbit(z, b)}
            assert i in group
            if i != min(group):
                continue
            assert seen.isdisjoint(group)
            seen.update(group)
            reps += 1
            k, even, odd = full.unmarked(z, b, g, split)
            n, gram, co, proj, change, y_inv = full.prepare(k, even, odd, z)
            single += int(n == 1)
            packed = np.hstack([n, z, b, gram.ravel(), co.ravel(), proj.ravel(), change.ravel()])
            stats, rows = count([], packed)
            ranks += stats[1:6]
            hits += stats[6:]
            for row in rows:
                # Includes the rank-four versus augmented rank-five test.
                assert not full.lift_test((z, b, g), (k, even, odd), y_inv, row)
    assert len(seen) == 340 and reps == 60 and single == 1
    assert frames == 4068
    assert ranks.tolist() == [0, 2166, 111906, 24960, 173280]
    assert hits.tolist() == [0, 0, 12, 0, 0]
    print('New rank two. 4,068 frames and no hits after projection.')
    print('New rank three. 312,312 frames, 12 odd hits. All fail the second odd test.')


def main():
    record()
    assert pw(2, 6) == 4 and pw(10, 6) == 3
    cases, additional = gram_data(enumerate_pairs())
    assert len(cases) == 4
    phases = phase_triples()
    for case in cases:
        jets(*case)
        vx_test(*case, phases)
    other_ranks(additional)


if __name__ == '__main__':
    main()
