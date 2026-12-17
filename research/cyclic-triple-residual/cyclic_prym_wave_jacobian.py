"""The line cylinder, its two Higgs maps and a closed pair.

Use Python 3.10+, python-flint, SymPy, NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

from functools import lru_cache

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly

from cyclic_prym_wave_lines import SEEDS, check
from cyclic_prym_wave_targets import jet, labels


@lru_cache(None)
def exps(n):
    return [(i, j, n-2*l-i-j, l) for l in range(n//2+1)
            for i in range(n-2*l+1) for j in range(n-2*l-i+1)]


def pivots(matrix):
    echelon, rank = matrix.rref()
    return [next(i for i, x in enumerate(row) if x)
            for row in echelon.tolist()[:rank]]


def line_jets(seed):
    check(seed)
    p, z, a, s, c0, r0, b0, det, *_ = seed
    length = 41

    def poly(data):
        return nmod_poly(data, p)

    def inv(n):
        return pow(int(n), -1, p)

    def row(g, i):
        return [g[8*i+j] for j in range(7)]

    k = 5*inv(7) % p
    w = z*z-4
    A = a*k*k*w*inv(w-4*a*k*k) % p
    h = (1+2*k*inv(w)) % p
    u = k*k*inv(w) % p
    # Store t^j delta^i at 8*i+j. No t-degree in a product exceeds 6.
    t = poly([0, 1])
    delta = t**8
    c, r, b = poly([c0]), poly(r0), poly(b0)
    assert r.degree() == b.degree() == 2 and r.gcd(b) == 1
    assert r.discriminant()

    def data():
        x = (s+delta)*t+c
        g = r+h*x*t
        eq = x**6+t**6+1-z*r**3+k*r**2*x+k*t*r+u*x*x*t*t+A*g**2-b**3
        f = 6*x**5+k*r**2+2*u*x*t*t+2*A*h*t*g
        d = -3*z*r*r+2*k*r*x+k*t+2*A*g
        jac = [f]+[v*t**i for v in (d, -3*b**2) for i in range(3)]
        return x, eq, jac

    x, eq, jac = data()
    initial = nmod_mat([row(g, 0) for g in jac], p)
    assert int(initial.det()) == det and not any(row(eq, 0))
    inverse = initial.inv()
    for i in range(1, length):
        v = (-nmod_mat([row(eq, i)], p)*inverse).entries()
        c += int(v[0])*delta**i
        r += poly(v[1:4])*delta**i
        b += poly(v[4:7])*delta**i
        x, eq, jac = data()
    assert not eq.truncate(8*length)
    assert (4*b[0]*b[2]-b[1]**2 or
            4*b[8]*b[2]+4*b[0]*b[10]-2*b[1]*b[9])

    # Solve J ell = e_3 as series. Multiplying by 3 b_2^2 is a unit.
    matrices = [nmod_mat([row(g, i) for g in jac], p) for i in range(length)]
    columns = []
    for i in range(length):
        v = nmod_mat(7, 1, p)
        v[3, 0] = int(i == 0)
        for j in range(1, i+1):
            v -= matrices[j]*columns[-j]
        columns.append(inverse*v)
    ell = [poly([g[j, 0] for g in columns]) for j in range(7)]

    def contract(f):
        return sum(poly([f[j+8*i] for i in range(length)])*ell[j]
                   for j in range(7)).truncate(length)

    assert [contract(f) for f in jac] == [int(i == 3) for i in range(7)]
    combined = []
    for n, factor, rank in [(5, 1, 28), (3, b, 13)]:
        values = [contract(x**i*t**j*r**l*factor) for i, j, _, l in exps(n)]
        mat = nmod_mat([[g[i] for i in range(length)] for g in values], p)
        assert pivots(mat) == list(range(rank))
        combined.extend(mat.tolist())
    assert nmod_mat(combined, p).rank() == 41
    print(f"p={p} cylinder jet ranks 28, 13, combined 41")


prime = 1009
ring = nmod_mpoly_ctx.get(("x", "t", "y", "R"), prime, "deglex")
x, t, y, R = ring.gens()
weights = (1, 1, 1, 2)


def inv(n):
    return pow(int(n), -1, prime)


@lru_cache(None)
def mons(n):
    return [ring.from_dict({e: 1}) for e in exps(n)]


def matrix(forms, n):
    rows = []
    for f in forms:
        terms = f.to_dict()
        row = [int(terms.get(e, 0)) for e in exps(n)]
        assert sum(bool(i) for i in row) == len(terms)
        rows.append(row)
    return nmod_mat(rows, prime)


class Reduction:
    def __init__(self, q, n):
        rows = [(i, m, q.derivative(i)*m) for i, w in enumerate(weights)
                for m in mons(n-6+w)]
        jac = matrix([f for i, m, f in rows], n)
        self.relations = [rows[j] for j in pivots(jac.transpose())]
        cols = set(pivots(jac))
        self.basis = [m for j, m in enumerate(mons(n)) if j not in cols]
        self.n = n
        self.size = len(self.basis)
        self.inverse = matrix([f for i, m, f in self.relations]+self.basis, n).inv()

    def project(self, forms):
        coords = matrix(forms, self.n)*self.inverse
        return nmod_mat([row[-self.size:] for row in coords.tolist()], prime)

    def lift(self, f):
        row = (matrix([f], self.n)*self.inverse).entries()
        assert not any(row[-self.size:])
        U = [0*x for i in weights]
        for v, (i, m, _) in zip(row, self.relations):
            U[i] += int(v)*m
        return U


def div(U):
    return sum(f.derivative(i) for i, f in enumerate(U))


def action(U, f):
    return sum(g*f.derivative(i) for i, g in enumerate(U))


def geometry(z, a):
    k = 5*inv(7) % prime
    w = z*z-4
    d = inv(w)
    h = (1+2*k*d) % prime
    hz = -4*k*z*d**2 % prime
    hzz = (-4*k*d**2+16*k*z*z*d**3) % prime
    u = k*k*d % prime
    uz = -2*k*k*z*d**2 % prime
    uzz = (-2*k*k*d**2+8*k*k*z*z*d**3) % prime
    A = a*k*k*w*inv(w-4*a*k*k) % prime
    g = R+h*x*t
    q = (x**6+t**6+y**6-z*R**3+k*R**2*x*y+k*t*R*y**3
         + u*x*x*t*t*y*y+A*g**2*y*y)
    dz = -R**3+uz*x*x*t*t*y*y+2*A*hz*x*t*y*y*g
    dA = g**2*y*y
    dzz = uzz*x*x*t*t*y*y+2*A*hzz*x*t*y*y*g+2*A*hz**2*x*x*t*t*y*y
    dzA = 2*hz*x*t*y*y*g
    return q, (dz, dA), ((dzz, dzA), (dzA, 0*x))


def target(e, z, a):
    k = 5*inv(7) % prime
    D = z*z-4-4*a*k*k
    g = 0*x
    for (i, iz, ia, l, j, last), c in jet(e).items():
        n = i+j+2*l
        assert last == 0 and n <= 5
        v = (int(c.numerator)*inv(c.denominator)*inv(D)*z**iz*a**ia) % prime
        g += v*x**i*t**j*R**l*y**(5-n)
    return g


def higgs(z, a):
    q, d, dd = geometry(z, a)
    # Check the polynomial equations of closedness after dividing out Z.
    factor = inv(3*z)
    P = (d[0]-factor*R*q.derivative(3)) // y
    Q = d[1] // y
    assert P*y == d[0]-factor*R*q.derivative(3) and Q*y == d[1]
    U = factor*R*Q
    assert Q*d[0]-P*d[1] == U*q.derivative(3)
    assert factor*Q*y+dd[0][1]-(dd[1][0]-factor*R*d[1].derivative(3)) == U.derivative(3)*y
    for n, dimensions, rank in [(5, (28, 13), 26), (3, (13, 28), 13)]:
        low, high = Reduction(q, n), Reduction(q, n+6)
        assert (low.size, high.size) == dimensions
        m1, m2 = [high.project([f*v for f in low.basis]) for v in d]
        both = nmod_mat([i+j for i, j in zip(m1.tolist(), m2.tolist())], prime)
        assert (m1.rank(), m2.rank(), both.rank()) == (13, 13, rank)
        if n == 3:
            continue
        forms = [target(e, z, a) for e in labels]
        assert low.project(forms).rank() == low.project(forms+[P, Q]).rank() == 20
        assert low.project([P, Q]).rank() == 2
        kernel, size = both.transpose().nullspace()
        assert size == 2
        second = []
        for row in kernel.transpose().tolist()[:size]:
            f = sum(int(v)*m for v, m in zip(row, low.basis))
            lifts = [high.lift(f*v) for v in d]
            assert all(action(L, q) == f*v for L, v in zip(lifts, d))
            obs = [high.project([div(lifts[i])*d[j]+dd[i][j]*f-action(lifts[j], d[i])])
                   for i in range(2) for j in range(2)]
            assert obs[1] == obs[2]
            second.append(obs[0].entries())
        det = int(nmod_mat([row[:2] for row in second], prime).det())
        assert det != 0
    print(f"z={z} a={a} targets 20, joint 26 and 13, second zz minor {det}")


if __name__ == "__main__":
    for seed in SEEDS:
        line_jets(seed)
    for point in [(8, 1), (3, 4)]:
        higgs(*point)
