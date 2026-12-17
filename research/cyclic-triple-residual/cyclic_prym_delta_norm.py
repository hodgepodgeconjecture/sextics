"""Transversality of the discriminant on weighted lines. Prepared with OpenAI Codex assistance."""
from functools import cache
import argparse
from multiprocessing import Pool

import sympy as sp
from flint import nmod_mpoly_ctx, nmod_mat as Mat, nmod_poly as Poly
import numpy as np
from cyclic_prym_root_lines import pair, check_input

P = 65519
K = 5*pow(7, -1, P) % P
DEGREES = (4, 5, 6)
A = (0, 1, 3, 7, 4)
B = (1, 0, 5, 17, 11)
RING = nmod_mpoly_ctx.get(("x", "y", "z", "t"), P)


@cache
def indices(n, variables=3):
    if variables == 1:
        return [(n,)]
    return [(i,) + e for i in range(n+1) for e in indices(n-i, variables-1)]


def minus(e, j, d=1):
    return tuple(u - d*int(k == j) for k, u in enumerate(e))


def plus(e, f):
    return tuple(u+v for u, v in zip(e, f))


def divisors(e, degrees):
    return [i for i, d in enumerate(degrees) if e[i] >= d]


@cache
def macaulay(degrees):
    n = len(degrees)
    degree = sum(degrees)-n+1
    mons = indices(degree, n)
    pos = {e: i for i, e in enumerate(mons)}
    nonreduced, maps = [], []
    for j, d in enumerate(degrees):
        rows, cols = [], []
        for i, e in enumerate(mons):
            div = divisors(e, degrees)
            if div[0] == j:
                if len(div) >= 2:
                    nonreduced.append(i)
                rows.append(i)
                g = minus(e, j, d)
                cols.append([pos[plus(g, h)] for h in indices(d, n)])
        maps.append((np.array(rows)[:, None], np.array(cols)))
    return len(mons), maps, np.ix_(nonreduced, nonreduced)


def determinant(a):
    return int(Mat(a.tolist(), P).det())


class BadChart(Exception):
    pass


def resultant(forms, degrees):
    size, maps, ext = macaulay(degrees)
    a = np.zeros((size, size), dtype=np.int64)
    for (r, c), f, d in zip(maps, forms, degrees):
        a[r, c] = [f.get(h, 0) for h in indices(d, len(degrees))]
    den = determinant(a[ext])
    if not den:
        raise BadChart
    return determinant(a)*pow(den, -1, P) % P


@cache
def reducer():
    # The 4*5*6 box. Write down one multiple for each monomial outside the box.
    labels = [e for k in range(14) for e in indices(k)]
    box = [e for e in labels if not divisors(e, DEGREES)]
    piv = [e for e in labels if divisors(e, DEGREES)]
    assert len(piv) == 440 and len(box) == 120 and max(map(sum, box)) == 12
    pos = {e: i for i, e in enumerate(piv+box)}
    maps = []
    for j, d in enumerate(DEGREES):
        rows, cols = [], []
        mons = [e for k in range(d+1) for e in indices(k)]
        for i, e in enumerate(piv):
            if divisors(e, DEGREES)[0] == j:
                rows.append(i)
                g = minus(e, j, d)
                cols.append([pos[plus(g, h)] for h in mons])
        maps.append((np.array(rows)[:, None], np.array(cols), mons))
    coords = np.array([[pos[minus(e, j, -1)] for e in box] for j in range(3)])
    small = [e for i in range(4) for e in indices(i)]
    wanted = [[plus(e, h) for e in box] for h in small]
    extra = set(sum(wanted, [])) - set(pos)
    extension = []
    for degree in [14, 15]:
        for j in range(3):
            x = sorted(e for e in extra if sum(e) == degree and e[j] and e not in pos
                       and minus(e, j) in pos)
            if x:
                extension.append((j, [pos[minus(e, j)] for e in x]))
                for e in x:
                    pos[e] = len(pos)
    return maps, coords, small, extension, np.array([[pos[e] for e in row] for row in wanted])


def multiply(forms, polys):
    maps, coords, small, extension, take = reducer()
    rows = np.zeros((440, 560), dtype=np.int64)
    for (r, c, mon), f in zip(maps, forms):
        rows[r, c] = [f.get(h, 0) for h in mon]
    u, rank = Mat(rows.tolist(), P).rref()
    a = np.array(u.tolist(), dtype=np.int64)
    if rank != 440 or not a[439, 439]:
        raise BadChart
    assert np.array_equal(a[:, :440], np.eye(440, dtype=np.int64))
    normal = np.vstack((-a[:, 440:] % P, np.eye(120, dtype=np.int64)))
    for j, prev in extension:
        normal = np.vstack((normal, normal[prev] @ normal[coords[j]] % P))
    coefficients = np.array([[f.get(h, 0) for h in small] for f in polys], dtype=np.int64)
    data = coefficients @ normal[take].reshape(len(small), -1) % P
    return [Mat(v.tolist(), P) for v in data.reshape(-1, 120, 120)]


def disc(a, b, c, d):
    return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def norm(a, b, c, d):
    # Determinant of multiplication by three times the cubic discriminant.
    r = b*c-d*(9*a % P)
    return int((4*(b*b-c*(3*a % P))*(c*c-3*b*d)-r*r).det())


def strip(q):
    return {e[:3]: int(c) for e, c in q.to_dict().items()}


def values(s, verify=False):
    y = [(a+s*b) % P for a, b in zip(A, B)]
    m0, l0 = pair(y, K)
    l0 %= P
    d0 = (l0*l0-4*m0) % P
    h = pow(d0, (P+1)//4, P)
    if not h or h*h % P != d0:
        return None
    u, v, w, t = RING.gens()
    m, l = pair([z+t*p for z, p in zip(y, (u, 0, v, w, 1))], K)

    def split(f, n):
        r = [{} for j in range(n+1)]
        for e, coeff in f.to_dict().items():
            r[e[3]][e[:3]+(0,)] = int(coeff)
        return [RING.from_dict(p) for p in r]

    z = split(l, 3)
    f = split(l*l-4*m, 6)
    r = pow(2*h, -1, P)
    a = r*f[1]
    b = r*(f[2]-a*a)
    c = r*(f[3]-2*a*b)
    eqs = [f[4]-b*b-2*a*c, f[5]-2*b*c, f[6]-c*c]
    forms = list(map(strip, eqs))
    at_infinity = resultant(forms, DEGREES)
    if not at_infinity:
        raise BadChart
    matrices = multiply(forms, list(map(strip, [a, b, c]+z[1:])))
    val = pow(d0, 1320, P)
    for k in [1, -1]:
        q0 = (h-k*l0) % P
        remaining = [m-k*n for m, n in zip(matrices, matrices[3:])]
        res = pow(at_infinity, 6, P)*norm(q0, *remaining) % P
        if verify:
            q = [h-k*l0, a-k*z[1], b-k*z[2], c-k*z[3]]
            full = forms+[strip(3*disc(*q))]
            deg = (4, 5, 6, 6)
            full = [{e+(d-sum(e),): u for e, u in poly.items()} for poly, d in zip(full, deg)]
            direct = resultant(full, deg)
            assert direct == res, (res, direct)
        val = val*res % P
    return s, val


def product_tree(rows):
    levels = [[Poly([-s, 1], P) for s, y in rows]]
    while len(levels[-1]) > 1:
        q = levels[-1]
        levels.append([q[i]*q[i+1] if i+1 < len(q) else q[i] for i in range(0, len(q), 2)])
    return levels


def interpolate(rows):
    levels = product_tree(rows)
    weights = [levels[-1][0].derivative()]
    for level in reversed(levels[:-1]):
        weights = [weights[i//2] % q for i, q in enumerate(level)]
    pol = [Poly([y*pow(int(v[0]), -1, P) % P], P) for (s, y), v in zip(rows, weights)]
    for level in levels[:-1]:
        pol = [level[i+1]*pol[i]+level[i]*pol[i+1] if i+1 < len(level) else pol[i]
               for i in range(0, len(level), 2)]
    return pol[0]


def batch(i):
    out = []
    for s in range(775*i, 775*(i+1)):
        try:
            row = values(s, verify=s in (0, 4062, 9990, 14126, 18598))
        except BadChart:
            assert s == 671
            continue
        if row is not None:
            out.append(row)
    return out


def check(rows):
    assert len(rows) == 9246
    assert [s for s, _ in rows] == sorted(set(s for s, _ in rows))
    q = interpolate(rows[:8929])
    assert q.degree() == 8928 and int(q.leading_coefficient()) == 53042
    assert all(int(q(s)) == y for s, y in rows)
    assert [int(q(i)) for i in (0, 1, 2, 3, -1)] == [10781, 9917, 42614, 16200, 7121]
    x = Poly([0, 1], P)
    m, l = pair([a+b*x for a, b in zip(A, B)], K)
    assert q.gcd(q.derivative()) == 1 and q.gcd(l*l-4*m) == 1
    print("9246 values, degree 8928, leading coefficient 53042, both gcds one")


def main():
    check_input()
    assert sp.isprime(P) and P % 4 == 3
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--part", type=int, choices=range(24))
    group.add_argument("--merge", nargs="+")
    opts = parser.parse_args()
    if opts.part is not None:
        for row in batch(opts.part):
            print(*row)
        return
    if opts.merge is not None:
        rows = []
        for file in opts.merge:
            with open(file) as f:
                rows.extend(tuple(map(int, line.split())) for line in f)
        check(sorted(rows))
        return
    if opts.jobs > 1:
        with Pool(opts.jobs) as pool:
            check(sum(pool.map(batch, range(24), chunksize=1), []))
    else:
        check(sum(map(batch, range(24)), []))


if __name__ == "__main__":
    main()
