"""Special-fiber plane intersections. Prepared with OpenAI Codex assistance."""

from collections import Counter
from itertools import product
from math import comb


# F_25 = F_5(theta), theta^2=2. Encode x+y theta by x+5y.
def add(x, y):
    return (x % 5 + y % 5) % 5 + 5*((x//5 + y//5) % 5)


def neg(x):
    return (-x % 5) + 5*(-(x//5) % 5)


def mul(x, y):
    a, b, c, d = x % 5, x//5, y % 5, y//5
    return (a*c+2*b*d) % 5 + 5*((a*d+b*c) % 5)


def power(x, e):
    if e < 0:
        assert x
        e %= 24
    result = 1
    for _ in range(e):
        result = mul(x, result)
    return result


def total(xs):
    s = 0
    for x in xs:
        s = add(s, x)
    return s


def rank(rows):
    a = [list(v) for v in rows]
    r = 0
    for j in range(3):
        k = next((i for i in range(r, 3) if a[i][j]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        for i in range(r+1, 3):
            a[i] = [add(mul(x, a[r][j]), neg(mul(y, a[i][j])))
                    for x, y in zip(a[i], a[r])]
        r += 1
    return r


def diagonal(entries):
    return [[value if i == j else 0 for j in range(3)]
            for i, value in enumerate(entries)]


def subtract(a, b):
    return [[add(x, neg(y)) for x, y in zip(v, w)] for v, w in zip(a, b)]


def check_planes():
    eta = 6
    zeta = power(eta, 2)
    assert [i for i in range(1, 13) if power(eta, i) == 1] == [12]
    assert power(eta, 6) == neg(1)
    assert all(power(x, 24) == 1 for x in range(1, 25))
    a = ((1, 1, 2), (2, 1, 1), (1, 2, 1))
    q = [[mul(zeta, x) if i == 0 else x for x in row] for i, row in enumerate(a)]
    for j, k in product(range(3), repeat=2):
        assert total(mul(power(row[j], 5), row[k]) for row in q) == int(j == k)
    excess = [0] + [sum(comb(l, i)*(-6)**(l-1-i) for i in range(l)) for l in range(1, 4)]
    assert excess == [0, 1, -4, 21]

    def orbit(test, weights):
        rows = []
        for j in range(3):
            row = []
            for i in range(6):
                exps = [i*w - 2*j*int(t == 1) for t, w in enumerate(weights)]
                d = diagonal([power(zeta, ex) for ex in exps])
                row.append(excess[3-rank(subtract(test, d))])
            rows.append(row)
        return rows

    identity = diagonal((1, 1, 1))
    for name, test, want in (
        ("L", identity, (19, -8, -8)),
        ("L prime", diagonal((1, 1, zeta)), (-1, 2, 2)),
        ("Q", q, (0, 1, 2)),
    ):
        rows = orbit(test, (-2, 3, -2))
        if name == "Q":
            assert rows == [[0]*6, [0]*5+[1], [1, 0, 0, 0, 1, 0]]
        got = tuple(map(sum, rows))
        assert got == want
        print(name, got)
    assert 2*6*(19+8) == 324
    for a0, b0 in ((1, 0), (0, 1)):
        coeffs = (0, 1, 2)
        v = [a0*coeffs[j]+b0*coeffs[(j+1) % 3] for j in range(3)]
        assert (v[0]-v[1], v[2]-v[1]) == (-a0-b0, a0-2*b0)
    assert tuple(map(sum, orbit(identity, (-2, 1, 0)))) == (21, -9, -9)
    print("Delta square 324 and both mixed coefficients passed")


def enumerate_planes():
    """Independent check by enumerating the full projective planes over F_25."""
    from flint import fq_default_ctx

    k = fq_default_ctx(5, 2, "t")
    elements = [i+k.gen()*j for i, j in product(range(5), repeat=2)]
    eta = next(a+1 for a in elements if a*a == k(2))
    zeta = eta**2
    points = ([(k(1), a, b) for a, b in product(elements, repeat=2)]
              + [(k(0), k(1), b) for b in elements] + [(k(0), k(0), k(1))])
    assert len(points) == 651
    tests = [
        (lambda a, b, c: (a, b, c), [19, -8, -8]),
        (lambda a, b, c: (a, b, zeta*c), [-1, 2, 2]),
        (lambda a, b, c: (zeta*(a+b+2*c), 2*a+b+c, a+2*b+c), [0, 1, 2]),
    ]
    for transform, expected in tests:
        chart = [(p, tuple(eta*x for x in transform(*p))) for p in points]
        assert all(sum(z**6 for z in p+q) == 0 for p, q in chart)
        sums = []
        for j in range(3):
            degree = 0
            for i in range(6):
                row = (zeta**(2*i), zeta**(2*j), zeta**(3*i))
                col = (k(1), zeta**(3*i), zeta**i)
                count = sum(all(eta*p[c]*col[c] == row[c]*v[c] for c in range(3))
                            for p, v in chart)
                degree += {0: 0, 1: 1, 26: -4, 651: 21}[count]
            sums.append(degree)
        assert sums == expected
    print("independent plane counts passed at 651 points per plane")


def check_join():
    labels = [a for a in product(range(1, 6), repeat=3) if sum(a) % 6 == 0]
    pairs = Counter((a[1] % 3, (sum(a)+sum(b))//6)
                    for a, b in product(labels, repeat=2)
                    if (2*a[0]+3*a[2]+3*b[1]+b[2]) % 6 == 0)
    assert [[pairs[j, k] for k in (2, 3, 4)] for j in (1, 2)] == [
        [11, 14, 5], [5, 14, 11]]
    diff = 6*3*sum(pairs[1, k] for k in (2, 3, 4))*6
    assert diff == 3240 and diff % 3348 != 0
    counts = []
    for j in range(3):
        row = []
        for i in range(6):
            distinct = len({(-2*i) % 6, (i-2*j) % 6, 0})
            row.append({1: -18, 2: 6, 3: 0}[distinct])
        counts.append(sum(row))
    assert counts == [0, 18, 18]
    print("Fermat join difference", diff, "curve intersections", counts)


if __name__ == "__main__":
    check_planes()
    enumerate_planes()
    check_join()
