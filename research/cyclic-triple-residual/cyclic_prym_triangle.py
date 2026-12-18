"""Checks for cyclic-prym-triangle.md. Prepared with OpenAI Codex assistance."""
from itertools import product
from math import factorial

from sympy import Matrix, Poly, Rational, diff, expand, symbols


p = 1009
k = Rational(5, 7)
r, s, d, e, a, w = symbols("r s d e a w")
values = {r: 2, s: 3, d: 1, e: 7}
F = w**2 + (k*a+r)*w + a**2 + s*a + e + d/a**2
letters = "RSZD"
coords = (r, s, d, e)


def mod(x):
    return int(x.p) * pow(int(x.q), -1, p) % p if isinstance(x, Rational) else x % p


def elimination(rows):
    basis, det = {}, 1
    for original in rows:
        row = [mod(x) for x in original]
        for i in sorted(basis):
            if row[i]:
                row = [(c-row[i]*b) % p for c, b in zip(row, basis[i])]
        if not any(row):
            det = 0
            continue
        j = next(i for i, x in enumerate(row) if x)
        inv = pow(row[j], -1, p)
        det = det * row[j] * (-1)**sum(i > j for i in basis) % p
        basis[j] = [x*inv % p for x in row]
    return len(basis), det


def words(n):
    return [t for t in product(range(n+1), repeat=4) if sum(t) == n]


def normal(terms, left=""):
    """Multiply an operator on the left by a word, with the product rule."""
    terms = list(terms)
    for c in reversed(left):
        terms = ([(diff(v, coords[letters.index(c)]), f) for v, f in terms]
                 + [(v, c+f) for v, f in terms])
    return [(v, f) for v, f in terms if v != 0]


def operators():
    first = [(-r, "RS"), (-Rational(1, 3), "S")]
    second = [(-s, "RS"), (2*d, "RZ"), (-1, "R")]
    hr, hs = ([(b*v/(4-k*k), f) for b, terms in zip(pair, (first, second))
               for v, f in terms] for pair in [(2, -k), (-k, 2)])
    hz = [(-s/k, "SZ"), (2*d/k, "ZZ"), (1/k, "Z"), (-2/k, "DD")]

    def mul(x, terms):
        return [(x*v, f) for v, f in terms]

    return [
        [(r, "R"), (s, "S"), (4*d, "Z"), (2*e, "D"), (Rational(8, 3), "")],
        [(2, "RR"), (k, "RS"), (r, "RD"), (Rational(1, 3), "D")],
        [(k, "RS"), (2, "SS"), (s, "SD"), (-2*d, "ZD"), (1, "D")],
        [(1, "SSZ"), (-1, "DDD")],
        normal(hr, "Z") + mul(-1, normal(hz, "R")),
        normal(hs, "Z") + mul(-1, normal(hz, "S")),
        mul(2*d, normal(hz, "Z")) + mul(-s, normal(hz, "S"))
        + [(-2, "DRS"), (-k, "RRD")],
    ]


def sample(x):
    return mod(expand(x).subs(values))


def symbols_check(ops):
    ranks = []
    for n in (1, 2, 3):
        cols, rows = words(n), []
        for op in ops:
            order = max(len(f) for _, f in op)
            for m in words(n-order):
                row = [0]*len(cols)
                for v, f in op:
                    if len(f) == order:
                        tag = tuple(i+f.count(c) for i, c in zip(m, letters))
                        row[cols.index(tag)] += sample(v)
                rows.append(row)
        ranks.append(len(cols)-elimination(rows)[0])
    print("Symbol dimensions", ranks)
    assert ranks == [3, 4, 0]


def mons(h):
    return [(i, j) for j in range(2*h) for i in range(-2*h+j+1, 2*h-j)]


def gradients(h):
    cols, rows = mons(h), []
    for i, j in mons(h-1):
        for c in (0, 1):
            row = [0]*len(cols)
            for (m, n), v in Poly(a**2 * F.subs(values), a, w).terms():
                m -= 2
                multiplier = (i-(h-1)*m, 3*j+1-3*(h-1)*n)[c]
                row[cols.index((i+m, j+n))] += multiplier*mod(v)
            rows.append(row)
    return rows


def jet(h, f):
    n = len(f)
    x = 1+f.count("S")-2*f.count("Z")
    y = f.count("R")
    power = h-2-n
    poly = Poly((a**2 * F.subs(values))**power, a, w)
    row, cols = [0]*len(mons(h)), mons(h)
    for (i, j), v in poly.terms():
        row[cols.index((x+i-2*power, y+j))] += (-1)**n * factorial(n+1)*mod(v)
    return row


# Eight raw numerator coordinates. The first has a second monomial.
raw = [(1, 2), (1, 1), (0, 1), (-1, 1), (2, 0), (1, 0), (0, 0), (-1, 0)]


def torus_check(ops):
    rows = gradients(2)
    for tag in raw:
        row = [int(t == tag) for t in mons(2)]
        if tag == raw[0]:
            row[mons(2).index((2, 1))] = 2/k
        rows.append(row)
    raw_rank = elimination(rows)[0]
    jets = ["", "D", "S", "R", "DD", "SD", "SS", "RD"]
    jet_rank = elimination(gradients(4) + [jet(4, f) for f in jets])[0]
    rows = gradients(5)
    rank = elimination(rows)[0]
    for op in ops:
        terms = [[sample(v)*x for x in jet(5, f)] for v, f in op]
        rows.append(list(map(sum, zip(*terms))))
    final = elimination(rows)[0]
    print("Raw and jet ranks, gradients before and after", raw_rank, jet_rank, rank, final)
    assert [raw_rank, jet_rank, rank, final] == [16, 64, 92, 92]


def moving():
    # w = T^3, z = h^3. The common factor 3 h^2 is suppressed.
    t, z, tau, j, dr, ds = symbols("t z tau j dr ds")
    point_e = -z**2-(k*t+r)*z-t**2-s*t-t**-2
    f = F.subs({d: 1, e: point_e})
    u = k*t+r+z
    g = w+u
    ell = k*w+a+t+s-(a+t)/(a**2*t**2)

    def delta(x):
        inputs = {t: tau*t, z: j*z, a: tau*a, w: j*w, r: dr, s: ds}
        return sum(b*diff(x, y) for y, b in inputs.items())

    assert expand(f-(w-z)*g-(a-t)*ell) == 0
    row = expand(a*((j*g+delta(g))*ell - g*(delta(ell)+tau*ell)))
    assert expand((a-t)*row-a*((j*g+delta(g))*f-g*delta(f))) == 0
    coeff = {(i-1, q): b for (i, q), b in Poly(expand(a*row), a, w).terms()}
    assert set(coeff) == set(raw) | {(2, 1)}
    assert expand(k*coeff[2, 1]-2*coeff[1, 2]) == 0

    marks = [(1, 255), (2, 651), (3, 320), (8, 747),
             (9, 472), (10, 51), (13, 536), (14, 107)]
    answer = []
    for motion in [0, 1]:
        rows = []
        for index, (b, c) in enumerate(marks):
            at = {**values, t: b, z: c}
            assert mod(point_e.subs(at)-7) == 0
            columns = []
            for y in (r, s, e):
                rates = {dr: int(y == r), ds: int(y == s),
                         tau: Rational(motion*index*int(y == e), b)}
                rate = delta(point_e).subs(rates).subs(at)
                pivot = diff(rate, j)
                assert mod(pivot)
                rates[j] = (int(y == e)-rate.subs(j, 0))/pivot
                columns.append([mod(3*coeff[tag].subs(rates).subs(at)) for tag in raw])
            x1, x2, x3 = columns
            rows.extend([[0]*8+x3+[-v for v in x2],
                         [-v for v in x3]+[0]*8+x1,
                         x2+[-v for v in x1]+[0]*8])
        answer.append(elimination(rows))
    print("Wedge ranks and determinants", answer)
    assert answer == [(16, 0), (24, 213)]


def planes():
    u, m, n = symbols("u m n")
    f = u**4*m*n**2 + u*m*n**4
    q = [1, 2, 3]
    weights = Matrix([[Rational(1, t**i) for t in q] for i in range(3)]).inv()
    parts = weights * Matrix([diff(f, u, 2), diff(f, u, n), diff(f, n, 2)])
    out = 0
    for t, piece in zip(q, parts):
        beta = diff(piece, m)-diff(piece, n)/t**2
        gamma = -diff(piece, u)+t*diff(piece, n)
        assert expand(diff(beta, u)-t*diff(beta, n)
                      + diff(gamma, m)-diff(gamma, n)/t**2) == 0
        out += beta-gamma*(a+t)/(a**2*t**2)
    assert expand(out) == expand(diff(f, u, 2, m)-diff(f, n, 3)) != 0
    print("Six points", expand(out))


if __name__ == "__main__":
    equations = operators()
    symbols_check(equations)
    torus_check(equations)
    moving()
    planes()
