"""Connected torus kernels on X/H of curve genus at most six.

The polygon is in the character lattice of the two-dimensional kernel.
Coordinates of its marked points are in record order. See cyclic-prym.md.
"""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd

WEIGHTS = (2, 0, 0, 3, 3, 1)
INDICES = (0, 2, 3, 4, 5)
ORDER = tuple(combinations(INDICES, 2))


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def hull(points):
    def chain(seq):
        out = []
        for t in seq:
            while len(out) >= 2 and det(sub(out[-1], out[-2]), sub(t, out[-2])) <= 0:
                out.pop()
            out.append(t)
        return out[:-1]

    pp = sorted(set(points))
    v = chain(pp) + chain(reversed(pp))
    return list(zip(v, v[1:]+v[:1]))


def invariants(points):
    edges = hull(points)
    area2 = sum(det(x, y) for x, y in edges)
    boundary = sum(gcd(*sub(x, y)) for x, y in edges)
    return (area2-boundary+2)//2, area2, boundary


def lattice_images(points):
    """Images of 6 e_w and e_i - g_i e_w in the v=1 chart."""
    w = points[5]
    ret = [w]
    for i in INDICES[:-1]:
        z = tuple(x-WEIGHTS[i]*y for x, y in zip(points[i], w))
        assert all(t % 6 == 0 for t in z)
        ret.append(tuple(t//6 for t in z))
    return ret


def index(v):
    return gcd(*(det(x, y) for x, y in combinations(v, 2)))


def classify(limit=6):
    bound = 3*(limit+1)//2
    for m in range(6, 2*limit-1+3*bound, 6):
        for a in range(1, bound+1):
            if m % a:
                continue
            k = m//a
            for b in range(k):
                A, B = (a, 0), (b, k)
                if max(gcd(*B), gcd(*sub(A, B))) > bound:
                    continue
                if invariants([(0, 0), A, B])[0] > limit:
                    continue
                choices = defaultdict(list)
                for x in range(-a-b, a+b+1):
                    for y in range(-k, k+1):
                        if abs(x*k-y*b) <= m:
                            choices[x % 6, y % 6].append((x, y))
                for s, t in tuple(choices):
                    sets = [choices[s*h % 6, t*h % 6] for h in WEIGHTS]
                    if any(not v for v in sets):
                        continue
                    sets[1] = [(0, 0)]
                    for i, j in ORDER:
                        if A not in sets[i] or B not in sets[j]:
                            continue
                        pp = sets[:]
                        pp[i], pp[j] = [A], [B]
                        for p in product(*pp):
                            if any(abs(det(p[u], p[v])) > m-int((u, v) < (i, j))
                                   for u, v in ORDER):
                                continue
                            if index(lattice_images(p)) != 1:
                                continue
                            if invariants(p)[0] <= limit:
                                yield p


def deck(points):
    basis = lattice_images(points)
    for i, j in product(range(3), repeat=2):
        if [(i*x+j*y) % 3 for x, y in basis] == [0, 0, 1, 0, 0]:
            edges = hull(points)
            ranges = [range(min(v), max(v)+1) for v in zip(*points)]
            counts = Counter((i*x+j*y) % 3 for x, y in product(*ranges)
                             if all(det(sub(v, u), sub((x, y), u)) > 0
                                    for u, v in edges))
            assert sum(counts.values()) == invariants(points)[0]
            return tuple(counts[h] for h in range(3))
    return None


def main():
    cases = list(classify())
    assert len(cases) == len(set(cases)) == 16
    tally = Counter(invariants(p) for p in cases)
    assert tally == {(4, 12, 6): 4, (4, 18, 12): 10, (5, 18, 10): 2}
    print("genus, twice area, boundary:", sorted(tally.items()))
    vertical = {p: deck(p) for p in cases if deck(p)}
    assert vertical == {
        ((0, 2), (0, 0), (6, 0), (0, 3), (0, 3), (0, 1)): (1, 2, 1),
        ((0, 0), (0, 0), (6, 0), (0, 3), (0, 3), (0, 3)): (1, 2, 1),
    }
    for row in vertical.items():
        print("deck over base, dimensions:", row)


if __name__ == "__main__":
    main()
