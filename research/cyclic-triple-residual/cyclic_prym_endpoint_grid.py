"""Complete-intersection grids on Fermat. Prepared with OpenAI Codex assistance."""

from itertools import product

import sympy as sp


PRIME = 11
s = sp.Symbol("s")
X, Y, Z = sp.symbols("X Y Z")

# Each row gives R(s) with its leading 1 omitted, then the three L_i(s).
# All tuples list coefficients in ascending powers.
U = (
    ((3, 1, 8, 5, 3, 2), (1, 4, 8), (9, 10, 3), (2, 10, 4)),
    ((3, 0, 7, 2, 10, 1), (1, 7, 8), (1, 10, 5), (9, 6, 4)),
    ((8, 3, 1, 3, 3, 8), (8, 4, 0), (1, 3, 9), (1, 0, 2)),
    ((9, 0, 7, 1, 5, 3), (6, 0, 0), (9, 1, 9), (1, 0, 1)),
    ((9, 0, 7, 1, 5, 3), (6, 0, 0), (2, 10, 2), (1, 0, 1)),
    ((7, 0, 3, 0, 8, 8), (10, 10, 10), (8, 1, 6), (3, 1, 8)),
    ((1, 1, 7, 0, 0, 8), (10, 8, 8), (3, 2, 8), (3, 0, 7)),
    ((3, 1, 4, 10, 3, 4), (0, 0, 4), (0, 4, 0), (10, 0, 1)),
    ((2, 10, 6, 7, 4, 0), (1, 0, 0), (7, 0, 10), (1, 1, 3)),
    ((5, 2, 7, 9, 10, 0), (8, 0, 2), (0, 4, 8), (1, 8, 2)),
)
W = (
    ((3, 2, 2, 10, 4, 5), (0, 9, 0), (3, 0, 5), (1, 0, 7)),
    ((9, 2, 1, 5, 2, 4), (0, 1, 0), (4, 0, 3), (1, 0, 10)),
    ((1, 3, 7, 5, 0, 10), (10, 3, 3), (0, 2, 8), (1, 0, 3)),
    ((10, 10, 8, 1, 4, 2), (10, 8, 3), (0, 2, 3), (1, 0, 3)),
    ((4, 8, 6, 10, 8, 2), (9, 3, 4), (5, 4, 7), (4, 9, 4)),
    ((4, 7, 5, 3, 5, 5), (3, 8, 2), (1, 0, 3), (4, 6, 9)),
    ((8, 8, 7, 2, 0, 6), (7, 10, 8), (8, 4, 6), (0, 9, 4)),
    ((5, 8, 9, 5, 0, 2), (7, 10, 8), (3, 0, 0), (0, 2, 10)),
    ((6, 10, 3, 9, 7, 5), (10, 0, 8), (10, 1, 10), (6, 2, 4)),
    ((5, 3, 7, 10, 3, 5), (10, 0, 6), (0, 2, 7), (1, 7, 6)),
)


def poly(expr):
    return sp.Poly(expr, s, modulus=PRIME)


def binary(row):
    return poly(sum(v * s**i for i, v in enumerate(row)))


def lift_cubic(f):
    return sum(
        f.nth(i) * X ** (i // 2) * Y ** (i % 2) * Z ** (3 - (i + 1) // 2)
        for i in range(7)
    )


def lift_x(f):
    """X derivative of the chosen cubic lift on (s²,s,1)."""
    return poly(sum((i // 2) * f.nth(i) * s ** (i - 2) for i in range(2, 7)))


def kernel(matrix):
    rows = [[int(c) % PRIME for c in row] for row in matrix.tolist()]
    cols = matrix.cols
    pivots = []
    for j in range(cols):
        i = len(pivots)
        h = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if h is None:
            continue
        rows[i], rows[h] = rows[h], rows[i]
        scalar = pow(rows[i][j], -1, PRIME)
        rows[i] = [x * scalar % PRIME for x in rows[i]]
        for k in range(len(rows)):
            if k != i:
                a = rows[k][j]
                rows[k] = [(x - a * y) % PRIME for x, y in zip(rows[k], rows[i])]
        pivots.append(j)
    basis = []
    for j in range(cols):
        if j in pivots:
            continue
        vector = [0] * cols
        vector[j] = 1
        for i, k in enumerate(pivots):
            vector[k] = -rows[i][j] % PRIME
        v = sp.Matrix(vector)
        assert (matrix * v) % PRIME == sp.zeros(matrix.rows, 1)
        basis.append(v)
    return basis


def quartics(side, a, b, c):
    if side == "U":
        return (a**3 + c**3) * b, a * c**3
    assert side == "W"
    return a * b * c**2, b**3 * c


def derivative(side, row, direction):
    a, b, c = row
    x, y, z = direction
    if side == "U":
        return (
            (a**3 + c**3) * y + 3 * b * (a**2 * x + c**2 * z),
            x * c**3 + 3 * a * c**2 * z,
        )
    return (x * b + a * y) * c**2 + 2 * a * b * c * z, 3 * b**2 * y * c + b**3 * z


def check_ternary(side, data, r, h, coeffs):
    """Independently verify the two quartic identities in the ternary ideal."""
    frame = [c * X + b * Y + a * Z for a, b, c in data[1:]]
    fermat = sum(v**6 for v in frame)
    conic = X * Z - Y**2
    cubic = lift_cubic(r)
    residual = lift_cubic(h)

    def tri(expr):
        return sp.Poly(expr, X, Y, Z, modulus=PRIME)

    q = tri(fermat - cubic * residual).exquo(tri(conic)).as_expr()
    ideal = sp.groebner([conic, cubic], X, Y, Z, modulus=PRIME)
    for form, vec in zip(quartics(side, *frame), coeffs):
        a, b, c, d = vec
        discrepancy = form - (a * Z + b * Y + c * X) * residual - d * q
        assert ideal.reduce(sp.expand(discrepancy))[1] == 0


def endpoint(side, data):
    r = binary(data[0] + (1,))
    row = [binary(values) for values in data[1:]]
    assert sp.Matrix(data[1:]).det() % PRIME
    g = sum(f**6 for f in row)
    assert g.degree() == 12 and g.gcd(g.diff()).degree() == 0
    h = g.exquo(r)
    hinv = h.invert(r)
    gx = sum(6 * f.nth(2) * f**5 for f in row)
    q = gx - lift_x(r) * h
    sources = [poly(s**i) * h for i in range(3)] + [q]
    targets = quartics(side, *row)

    def column(f):
        v = f.rem(r)
        return sp.Matrix([v.nth(i) for i in range(6)])

    matrix = sp.Matrix.hstack(*(column(f) for f in sources))
    dual = sp.Matrix.hstack(*kernel(matrix.T)).T
    assert dual.shape == (2, 6)
    coeffs = []
    for f in targets:
        basis = kernel(matrix.row_join(-column(f)))
        assert len(basis) == 1
        v = basis[0]
        assert v[4]
        coeffs.append((v[:4, :] * pow(int(v[4]), -1, PRIME)) % PRIME)
    check_ternary(side, data, r, h, coeffs)

    columns = []
    for k in range(5):
        # Vary X for k=0,1,2 and Z for k=3,4.
        direction = [
            poly(f.nth(2) * s**k if k < 3 else f.nth(0) * s ** (k - 2)) for f in row
        ]
        dg = sum(6 * f**5 * z for f, z in zip(row, direction))
        dgx = sum(
            30 * f.nth(2) * f**4 * z + 6 * z.nth(2) * f**5
            for f, z in zip(row, direction)
        )
        dr = (hinv * dg).rem(r)
        dh = (dg - dr * h).exquo(r)
        dq = dgx - lift_x(dr) * h - lift_x(r) * dh

        def dcol(f, df):
            return column(df - f.quo(r) * dr)

        dmatrix = sp.Matrix.hstack(
            *(dcol(sources[i], poly(s**i) * dh) for i in range(3)), dcol(q, dq)
        )
        col = []
        for f, df, v in zip(targets, derivative(side, row, direction), coeffs):
            col.extend((dual * (dcol(f, df) - dmatrix * v)) % PRIME)
        columns.append(sp.Matrix(col))
    jac = sp.Matrix.hstack(*columns)
    tangent = kernel(jac)
    assert len(tangent) == 1
    motion = binary(tangent[0])
    traces = []
    for i, j, k in product(range(4), repeat=3):
        if i + j + k == 3:
            form = row[0] ** i * row[1] ** j * row[2] ** k
            traces.append(int((form * motion * hinv).rem(r).nth(5)) % PRIME)
    return traces


def replay():
    left = sp.Matrix([endpoint("U", row) for row in U])
    right = sp.Matrix([endpoint("W", row) for row in W])
    dets = int(left.det()) % PRIME, int(right.det()) % PRIME
    assert dets == (3, 7)
    assert (left[0, 9], right[6, 9]) == (1, 3)
    print("mod 11, 20 conic Jacobian ranks 4, trace determinants", dets)
    print("first U and seventh W, normalized u³ and x³ traces", left[0, 9], right[6, 9])
    n = sum(
        sum(m[:3]) == sum(m[3:]) == 3 and (m[0] - m[5]) % 3 == 0 and m[2] % 3 < 2
        for m in product(range(4), repeat=6)
    )
    assert n == 30
    print("protected first-layer labels in the grid block", n)


if __name__ == "__main__":
    replay()
