"""Two points on the elliptic cubic, exact reduction and full trace.

Run with Python 3.10 or later and python-flint 0.9. Prepared with OpenAI
Codex assistance. All finite calculations use one prime. The note explains
what the nonzero minors and traces prove in characteristic zero.
"""

from itertools import product

from flint import nmod_mat, nmod_poly

P = 101
K = 5 * pow(7, -1, P) % P
X = nmod_poly([0, 1], P)
ONE = X**0
SMALL = list(product(range(2), range(5)))
LARGE = list(product(range(5), range(11)))
LABELS = [
    q
    for q in product(range(5), repeat=6)
    if sum(q) == 6 and (q[0] - q[5]) % 3 == 0 and (q[3] + q[4] + q[5]) % 2 and q[2] != 2
]
TARGET = LABELS.index((3, 0, 0, 3, 0, 0))
assert len(LABELS) == 67


def inv(x, m):
    g, s, _ = (ONE * x).xgcd(m)
    assert g == 1
    return s % m


def other_points(l, r, t, e):
    """Return H, monic modulus for the other eleven V, and U modulo it."""
    h = (r**6 * pow(l, -2, P) + K * (l + r)) % P
    w = t * l * l + K * r + K * e * (l + t * r * r)
    g = -K * e * pow(t, -1, P) % P
    b = (w - K * X - K * e * t * X**2) * pow(t, -1, P)
    c = K * (g * g + b) + (K * X - h) * g
    d = K * g * b + (K * X - h) * b + X**6
    full = d * d + g * c * d - b * c * c
    assert full.degree() == 12 and full.gcd(full.derivative()) == 1
    m, rem = divmod(full, X - r)
    assert rem == 0
    u = -d * inv(c, m) % m
    assert (t * u * u + K * X + K * e * (u + t * X * X) - w) % m == 0
    assert (u - l).gcd(m) == 1
    assert (h * (432 * h**3 + K**4)) % P and (u * X).gcd(m) == 1
    assert (l**2 * (K * (l + r) - h) + r**6) % P == 0
    return h, m, u


def basis_matrix(polys, keys, modulus):
    """Expand linear algebra over the finite etale algebra in a power basis."""
    d = modulus.degree()

    def block(y):
        z = y % modulus
        values = []
        for j in range(d):
            values.append([int(z[i]) for i in range(d)])
            z = z * X % modulus
        return [list(row) for row in zip(*values)]

    zero = [[0] * d for _ in range(d)]
    rows = []
    for key in keys:
        data = [block(col[key]) if key in col else zero for col in polys]
        rows.extend([[x for piece in r for x in piece] for r in zip(*data)])
    return nmod_mat(rows, P)


def right_matrix(polys, keys, modulus):
    return nmod_mat(
        [
            [int((col.get(key, 0 * X) % modulus)[i]) for col in polys]
            for key in keys
            for i in range(modulus.degree())
        ],
        P,
    )


def shifted(f, j, i, c=1):
    return {(y + j, t + i): c * u for (y, t), u in f.items()}


def times(a, b):
    f = {}
    for (i, j), v in a.items():
        for (l, h), w in b.items():
            key = i + l, j + h
            f[key] = f.get(key, 0) + v * w
    return f


def subtract(a, b):
    return {
        key: a.get(key, 0 * X) - b.get(key, 0 * X)
        for key in a.keys() | b.keys()
        if a.get(key, 0) != b.get(key, 0)
    }


def columns(f):
    """Return ambient double-pole columns and their simple-pole remainders."""
    a = {(y, t - 1): v * t for (y, t), v in f.items() if t}
    b = {(y - 1, t): v * y for (y, t), v in f.items() if y}
    a0 = {(y, t): v * (6 - t) for (y, t), v in f.items() if t < 6}
    b0 = {(y, t): v * (3 - y) for (y, t), v in f.items() if y < 3}
    for g, M, N in [(a, 1, 5), (a0, 1, 5), (b, 2, 4), (b0, 2, 4)]:
        for j, i in product(range(M + 1), range(N + 1)):
            if g is a:
                rem = {(j, i - 1): i * ONE} if i else {}
            elif g is a0:
                rem = {(j, i): (5 - i) * ONE} if i < 5 else {}
            elif g is b:
                rem = {(j - 1, i): j * ONE} if j else {}
            else:
                rem = {(j, i): (2 - j) * ONE} if j < 2 else {}
            yield shifted(g, j, i), rem
    ab = {(y, t - 1): v * t for (y, t), v in b.items() if t}
    yield subtract(times(f, ab), times(a, b)), {}


INTERP = nmod_mat([[pow(i, j, P) for j in range(11)] for i in range(11)], P).inv().tolist()


def data(h, l, r, m, u):
    """Work in V, lifting U along H to two derivatives by Newton iteration."""
    big = m**3
    assert (l**2 * (K * (l + r) - h) + r**6) % P == 0
    assert (X**6 + (K * (u + X) - h) * u * u) % m == 0
    for _ in range(2):
        f = X**6 + (K * (u + X) - h) * u * u
        u = (u - f * inv(K * u * u + 2 * u * (K * (u + X) - h), big)) % big
    assert (X**6 + (K * (u + X) - h) * u * u) % big == 0

    def partials(a, b):
        return (K - 2 * b**6 * inv(a, big) ** 3) % big, (K + 6 * b**5 * inv(a, big) ** 2) % big

    hl, hr = partials(l, ONE * r)
    hu, hv = partials(u, X)
    speed = -hu * inv(hv, big) % big
    assert speed.gcd(m) == 1 and hr.gcd(m) == 1
    assert (speed * u.derivative() - 1) % (m * m) == 0
    area_inv = inv(hr * hv, big)

    def jac(h1, h2, v, w, n, d, t):
        return (h1 * (K * d + 2 * K * n * t * w) - h2 * (2 * v * t * d + K * n)) % big

    def values(t):
        n = (-t * (l * l - u * u) - K * (r - X)) % big
        d = K * (l - u + t * (r * r - X * X)) % big
        jl = jac(hl, hr, l, r, n, d, t)
        ju = jac(hu, hv, u, X, n, d, t)
        a = ONE * (1 + t**6)
        b = (t**4 * h * d * d + K * t**3 * n * d) % big
        c = t * ((t * l * l + K * r) * d + K * n * (l + t * r * r)) * d**3 % big
        o = (d**6 + n**6) % big
        return (a, b, c, o), (n, d, jl, ju)

    def interp(vals):
        return [sum((v * int(c) for v, c in zip(vals, row)), 0 * X) % big for row in INTERP]

    table = [values(i) for i in range(11)]
    q = {}
    for y in range(4):
        row = interp([polys[y] for polys, _ in table])
        assert all(f == 0 for f in row[7:])
        for t, v in enumerate(row[:7]):
            q[y, t] = v

    def num(label):
        a, b, c, x, y, g = label
        j = (2 * a + 3 * x + 3 * y + g + 9) // 6
        z = (a - g) // 3
        assert 2 <= j <= 4 and 2 * j - 2 >= x and z <= 1
        first = r**g * pow(l, z - 1, P)
        second = X**g * inv(u, big) ** (1 - z) % big
        row = interp(
            [
                t ** (1 + g + z + c)
                * n**x
                * d ** (2 * j - 2 - x)
                * (first * ju - second * jl)
                * area_inv
                % big
                for t, (_, (n, d, jl, ju)) in enumerate(table)
            ]
        )
        assert all(v == 0 for v in row[11 - b :])
        return {(j - 1, t): v for t, v in enumerate(row)}

    return q, [num(w) for w in LABELS], speed, values, area_inv


def reduce_form(args):
    m = args[3]
    q, N, speed, val, area_inv = data(*args)

    def diff(f):
        return {key: x.derivative() * speed % m**2 for key, x in f.items()}

    first = list(columns(q))
    assert all(set(z) <= set(LARGE) and set(y) <= set(SMALL) for z, y in first)
    pick = list(range(39)) + list(range(49, 55))
    C, B = map(list, zip(*(first[i] for i in pick)))
    dq = diff(q)
    C.extend([shifted(dq, j, i) for j, i in SMALL])
    A = basis_matrix(C, LARGE, m)
    Y = right_matrix(N, LARGE, m)
    Ainv = A.inv()
    T = Ainv * Y
    assert A * T == Y
    Y1 = right_matrix(list(map(diff, N)), LARGE, m)
    A1 = basis_matrix(list(map(diff, C)), LARGE, m)
    T1 = Ainv * (Y1 - A1 * T)
    d = m.degree()
    motion = nmod_mat(T.tolist()[45 * d :], P)
    fixed = nmod_mat(T.tolist()[: 45 * d], P)
    result = basis_matrix(B, SMALL, m) * fixed + nmod_mat(T1.tolist()[45 * d :], P)
    return motion, result, val, area_inv


def small(h, l, r, u, v):
    return (h, l, r, X - v, u * ONE)


FIX = [
    (3, 12, 4, 5, 6),
    (3, 86, 7, 84, 9),
    (3, 84, 9, 42, 11),
    (3, 77, 11, 11, 12),
    (3, 11, 12, 84, 13),
    (3, 32, 14, 99, 15),
    (3, 99, 15, 29, 16),
]


def trace_test(l, r, t, e):
    h, m, u = other_points(l, r, t, e)
    _, ans, val, area_inv = reduce_form((h, l, r, m, u))
    q, (n, d, _, ju) = val(t)
    assert (n - d * e) % m == 0
    a = 1 + t**6
    b = h * t**4 + K * e * t**3
    c = t * (t * l * l + K * r + K * e * (l + t * r * r))
    o = 1 + e**6
    assert a * o * l * r * e * t * disc(a, b, c, o) % P
    assert all((z - f * d ** (2 * i)) % m == 0 for i, (z, f) in enumerate(zip(q, (a, b, c, o))))
    factor = inv(area_inv * ju, m)
    d_inv = inv(d, m)
    w = m.derivative() * factor % m
    coeff = [
        [
            int(((w * t**i * d_inv ** (2 * j) * X**v) % m)[10] / m[11]) if j == y else 0
            for j, i in SMALL
            for v in range(11)
        ]
        for y in range(2)
    ]
    return nmod_mat(coeff, P) * ans


def disc(a, b, c, d):
    return b * b * c * c - 4 * a * c**3 - 4 * b**3 * d - 27 * d * d * a * a + 18 * a * b * c * d


def smoothness():
    h, l, r, u, v = FIX[0]
    t = X
    n = -t * (l * l - u * u) - K * (r - v)
    d = K * (l - u + t * (r * r - v * v))
    assert n.gcd(d) == 1
    a = 1 + t**6
    b = t**4 * h * d * d + K * t**3 * n * d
    c = t * ((t * l * l + K * r) * d + K * n * (l + t * r * r)) * d**3
    o = d**6 + n**6
    delta = disc(a, b, c, o)
    assert delta.degree() == 24 and delta.gcd(delta.derivative()) == 1
    assert delta.gcd(o * a * d * t) == 1 and a.gcd(o * t * d) == 1 and o.gcd(t * d) == 1
    assert o.degree() == 6 and o.gcd(o.derivative()) == 1
    assert int(delta[24]) == 84
    print("Simple branch points", delta.degree())


def main():
    smoothness()
    before = []
    after = []
    for pt in FIX:
        w, z, _, _ = reduce_form(small(*pt))
        assert w.rank() == z.rank() == 10
        before.extend(w.tolist())
        after.extend(z.tolist())
        print("Pair", pt, nmod_mat(before, P).rank(), nmod_mat(after, P).rank())
    assert nmod_mat(before, P).rank() == nmod_mat(after, P).rank() == 67
    rows = []
    for i in range(83):
        if i in {4, 8, 19, 20, 30, 31, 37, 42, 43, 56, 58, 62, 64, 65, 79, 80}:
            continue
        l, r, t, e = [x % P for x in (12 + 3 * i, 4 + 5 * i, 2 + 7 * i, 3 + 11 * i)]
        mat = trace_test(l, r, t, e)
        rows.append([int(v) * pow(1 + e**6, -1, P) % P for v in mat.tolist()[1]])
        if i == 0:
            assert (
                int(mat[0, TARGET]) == 54 and int(mat[1, TARGET]) == 69 and rows[0][TARGET] == 3
            )
            print("Protected trace", mat[0, TARGET], mat[1, TARGET], rows[0][TARGET])
    mat = nmod_mat(rows, P)
    assert len(rows) == 67 and int(mat.det()) == 17
    print("Single moment", mat.rank(), mat.det())


if __name__ == "__main__":
    main()
