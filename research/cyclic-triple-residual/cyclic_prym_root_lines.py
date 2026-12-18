"""Geometric lines through a branch point. Prepared with OpenAI Codex assistance."""
from functools import cache
from math import comb, factorial
from pathlib import Path

import numpy as np
import sympy as sp
import yaml
from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly


def pair(point, k):
    u, v, x, y, w = point
    return (sum(a**6 for a in point) + k*(u**3*v*x*y + u**2*x*y*w**2 + u*v*y**3*w),
            k*(u**3 + u*y*w + v*x*y))


def equation(point, z, k):
    m, l = pair(point, k)
    return m + z*(l+z)


def check_input():
    path = Path(__file__).resolve().parents[2] / "data/cyclic-triple-residual/instance.rec"
    u, v, t, x, y, w = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
    record = yaml.safe_load(path.read_text())
    assert sp.expand(sp.sympify(record["F"]) -
                     equation((u, v, x, y, w), t**3, sp.Rational(5, 7))) == 0
    assert record["q"] == 1 and sp.sympify(record["A"]) == u**3*x**3


def mat(a, p):
    return nmod_mat(np.atleast_2d(a).tolist(), p)


def array(a):
    return np.array(a.tolist(), dtype=np.int64)


@cache
def mons(n):
    return [(i, j, d-i-j) for d in range(n, -1, -1)
            for i in range(d+1) for j in range(d+1-i)]


def slopes(equations, p):
    # Degree 13 after homogenization. The first 105 columns test infinity.
    labels = mons(13)
    pos = {e: i for i, e in enumerate(labels)}
    rows = []
    for f, deg in zip(equations, (4, 5, 6)):
        assert f.total_degree() == deg
        terms = [(*e[:3], int(co)) for e, co in f.to_dict().items()]
        for i, j, k in mons(13-deg):
            row = [0]*len(pos)
            for a, b, c, co in terms:
                row[pos[i+a, j+b, k+c]] = co
            rows.append(row)
    reduced, rk = nmod_mat(rows, p).rref()
    assert len(pos) == 560 and rk == 440
    r = array(reduced)[:rk]
    pivots = [int(i) for i in np.argmax(r != 0, axis=1)]
    free = sorted(set(range(len(pos))) - set(pivots))
    assert len(free) == 120 and free[0] >= 105
    normal = np.zeros((len(pos), 120), dtype=np.int64)
    normal[free] = np.eye(120, dtype=np.int64)
    normal[pivots] = -r[:, free] % p
    matrices = []
    for j in range(3):
        indices = [pos[tuple(e+int(i == j) for i, e in enumerate(labels[h]))]
                   for h in free]
        matrices.append(mat(normal[indices], p))
    assert all(a*b == b*a for a in matrices for b in matrices)
    return matrices, normal[pos[0, 0, 0]]


def all_directions(p, point):
    k = 5*pow(7, -1, p) % p
    m, ell = (v % p for v in pair(point, k))
    assert not m and ell and point[1] == 1
    ring = nmod_mpoly_ctx.get(("a", "b", "c", "t"), p)
    a, b, c, t = ring.gens()
    gradient = []
    for i in range(5):
        pol = pair([v + t*int(i == j) for j, v in enumerate(point)], k)[0]
        gradient.append(int(pol.to_dict().get((0, 0, 0, 1), 0)))
    pivot = next(i for i in range(5) if i != 1 and gradient[i])
    variables = iter((a, b, c))
    d = [next(variables) if i not in (1, pivot) else 0*a for i in range(5)]
    d[pivot] = (-ell-sum(g*v for g, v in zip(gradient, d)))*pow(gradient[pivot], -1, p)

    def coeffs(f):
        parts = [{} for _ in range(7)]
        for e, v in f.to_dict().items():
            parts[e[3]][e[:3]+(0,)] = int(v)
        return [ring.from_dict(part) for part in parts]

    m, l = map(coeffs, pair([u+t*v for u, v in zip(point, d)], k))
    assert m[0] == 0 and m[1] == (-ell) % p and l[0] == ell
    q = -(m[2] + l[1] + 1)*pow(ell, -1, p)
    r = -(m[3] + l[2] + (l[1]+2)*q)*pow(ell, -1, p)
    eqs = [m[4]+l[3]+q*l[2]+r*l[1]+q*q+2*r,
           m[5]+q*l[3]+r*l[2]+2*q*r,
           m[6]+r*l[3]+r*r]
    h = r-pow(4, -1, p)*q*q
    matrices, unit = slopes(eqs, p)
    identity = mat(np.eye(120, dtype=np.int64), p)

    @cache
    def power(e):
        if not any(e):
            return identity
        j = next(i for i in range(3) if e[i])
        return power(tuple(v-int(i == j) for i, v in enumerate(e)))*matrices[j]

    op = sum((int(co)*power(e[:3]) for e, co in h.to_dict().items()), identity*0)
    poly = op.charpoly()
    assert poly.degree() == 120 and poly.gcd(poly.derivative()).degree() == 0
    vectors, v, mul = [], unit, array(op)
    for _ in range(120):
        vectors.append(v)
        v = v @ mul % p
    inv = mat(vectors, p).inv()
    roots = [nmod_poly([int(x) for x in (mat(unit, p)*b*inv).entries()], p)
             for b in matrices]

    def evaluate(f):
        return sum((int(co)*((roots[0]**i * roots[1]**j * roots[2]**r) % poly)
                    for (i, j, r, _), co in f.to_dict().items()), nmod_poly([], p)) % poly

    # Verify all 120 lines independently in the single-generator algebra.
    z = nmod_poly([0, 1], p)
    assert evaluate(h) == z and all(evaluate(f) == 0 for f in eqs)
    values = [(evaluate(b)-evaluate(q)*u*pow(2, -1, p)) % poly for b, u in zip(d, point)]
    for s in range(7):
        A = [u+s*b for u, b in zip(point, values)]
        assert equation(A, s+z*s**3, k) % poly == 0
    return poly, values


def directions(p, point):
    poly, values = all_directions(p, point)
    return poly, [int(v[0]) for v in values]


def factor_degrees(pol, p):
    lc, factors = pol.factor()
    assert lc == 1
    product = nmod_poly([1], p)
    x = nmod_poly([0, 1], p)
    for b, power in factors:
        assert power == 1
        product *= b
        n = b.degree()
        z = x % b
        for j in range(1, n+1):
            z = z.pow_mod(p, b)
            if j <= n//2:
                assert (z-x).gcd(b).degree() == 0
        assert z == x % b
    assert product == pol
    return sorted(b.degree() for b, _ in factors)


def transverse(point, d):
    p, k = 13, 5*pow(7, -1, 13) % 13
    assert d == [12, 11, 5, 9, 9]
    columns = []
    for j in range(11):
        z = [nmod_poly([v, int(i == j)], p) for i, v in enumerate(point+d+[0])]
        vals = [equation([z[i]+s*z[i+5] for i in range(5)], s+z[10]*s**3, k)
                for s in range(7)]
        columns.append([int(v[1]) for v in vals])
    jac = np.array(columns, dtype=np.int64).T
    # Subtract the value at zero from all other values.
    jac[1:] = (jac[1:]-jac[0]) % p
    der = -array(mat(jac[1:, 5:], p).inv()) @ jac[1:, :5] % p
    assert list(der[-1]) == [3, 2, 10, 2, 9]
    assert mat(np.vstack((der[-1], jac[0, :5])), p).rank() == 2


def group_checks():
    samples = [(13, [12, 1, 8, 12, 1], [1, 9, 13, 18, 79]),
               (31, [15, 1, 7, 7, 8], [3, 5, 112]),
               (13, [7, 1, 12, 4, 4], [1, 2, 7, 23, 87]),
               (13, [12, 1, 2, 12, 1], [1, 4, 4, 7, 13, 28, 31, 32])]
    possible = set(range(1, 120))
    for i, (p, point, expected) in enumerate(samples):
        poly, d = directions(p, point)
        degrees = factor_degrees(poly, p)
        print(p, point, degrees)
        assert degrees == expected and (poly[0] == 0) == (i == 3)
        sizes = {0}
        for n in degrees:
            sizes |= {x+n for x in sizes}
        possible &= sizes
        if i == 1:
            assert not possible
        if i == 3:
            transverse(point, d)
    assert min(6**j*comb(120, j) for j in range(2, 121)) == 257040
    assert all(257040 % d for d in range(1, 360) if d*719 >= 257040)
    assert 359*719 < 2*257040
    assert factorial(359) % (factorial(120)*3**119) != 0
    print("degree 120, simple Kummer zero, permutation and field bounds checked")


if __name__ == "__main__":
    check_input()
    group_checks()
