"""Protected velocities and their scaling lift. Prepared with OpenAI Codex assistance."""
from itertools import product

import sympy as sp

from cyclic_prym_rulings import B, L, C, D, a, coefficients, k, octic
from small_denominator_bound import polynomial

u = sp.Symbol("k")
A, E, J, N = coefficients(C, D, a, u)
e = sp.Matrix([A, E, J, N])
W = sp.Matrix([6*A, 5*E, 4*J, 6*N])
M = e.jacobian([C, D, a]).row_join(W)
groups = {
    (2, 1, 4): (1, C, D),
    (2, 1, 3): (C, D, C**2, C*D, D**2, C**3, C**2*D, C*D**2, D**3),
    (3, 1, 5): (C*D**4, C**2*D**3, C**3*D**2, C**4*D),
    (1, 4, 1): (1, C, D),
}


def velocities():
    labels = {key: [] for key in groups}
    for r, v, j, c, d, w in product(range(5), repeat=6):
        if r+v+j+c+d+w != 6 or (r+2*w) % 3 or (c+d+w) % 2 != 1 or j % 3 != 1:
            continue
        i, rem = divmod(3+2*r+3*c+3*d+w, 6)
        assert rem == 0
        b = r+c+d
        if (i, j, b) in labels:
            labels[i, j, b].append(C**c*D**d)
    rows = []
    for key, values in groups.items():
        i, j, b = key
        assert len(values) == len(labels[key]) and set(values) == set(labels[key])
        for h in values:
            vel = B**(5-b)*h
            if j == 4:
                vel *= 2*a*u*(1+(1+C)*D*B)/B**3
            if i == 3:
                assert vel == h
                rows.append([0, 0, 0, vel])
            else:
                v = sp.Poly(vel, B)
                assert v.nth(0) == 0 and v.degree() <= 2
                rows.append([0, v.nth(1), v.nth(2), 0])
    return sp.Matrix(rows).T


def original(b):
    axes = U, v, T, x, y, w = sp.symbols("u v T x y w")
    F = sum((1 if z == 7 else u)*sp.prod(t**j for t, j in zip(axes, ex))
            for ex, z in polynomial.items())
    assert set(polynomial.values()) == {5, 7}
    labels = []
    for (i, j, degree), values in groups.items():
        for h in values:
            c0, d0 = sp.Poly(h, C, D).monoms()[0]
            i0 = degree-c0-d0
            w0 = 6*i-3-2*i0-3*c0-3*d0
            v0 = 6-j-degree-w0
            assert min(i0, v0, w0) >= 0
            labels.append(U**i0*v**v0*T**j*x**c0*y**d0*w**w0)
    N9 = sp.Matrix(labels).dot(b)
    L0 = U**3+y*(U*w+v*x)
    assert sp.expand(y*N9/T-U*F.diff(U)+T*F.diff(T)-6*(T**6-L0**2)) == 0
    print("Nine-term identity in the original coordinates")


def identities(Y):
    args = sp.symbols("A E J N")
    aa, ee, jj, nn = args
    H = aa+ee*B+jj*B**2
    delta = B**6*H**2-4*H**3-4*nn*B**12+18*nn*B**6*H-27*nn**2*B**6
    P = L**2*octic(*args)
    for x, w, poly in ((L, 3, P), (B, 1, delta)):
        total = w*x*poly.diff(x)
        total += sum(y*i*poly.diff(y) for y, i in zip(args, (6, 5, 4, 6)))
        assert sp.expand(total-6*(w+2)*poly) == 0

    v = sp.Matrix([-C/D, -1, -6*A/(u**2*D), 1/D])
    b = sp.Matrix([-12, 3*u-12, 0, 2*u, -6, 0, -12, u, 0, -6, 0, 0,
                   0, 0, 0, 0, -2*u, -3*u, 0])
    assert sum(x != 0 for x in b) == 9
    original(b)
    assert all(sp.cancel(x) == 0 for x in M*v-Y*b)
    twist = a**4*(a+sp.Rational(1, 4))**5
    log = twist.diff(a)/(6*twist)
    R = -2*v[3]-sum(f.diff(x) for f, x in zip(v, (C, D, a)))+v[2]*log
    assert sp.cancel(D*R-5+6*A*log/u**2) == 0
    rhs = (400*a**2+1739*a+196)/(a*(4*a+1))
    assert sp.cancel(25*D*R.subs(u, k)+rhs) == 0
    assert sp.expand(octic(A, E, J, N).subs(D, 0)
                     + 27*(L**2+C**6)**2*(L**2+A)**2) == 0
    Q = sp.Poly(octic(A, E, J, N), D)
    assert Q.nth(1) == 0
    q = Q.nth(0)
    assert sp.expand(3*L*q.diff(L)+C*q.diff(C)+6*A*q.diff(a)/u**2-24*q) == 0
    print("19 labels, two weights, nine-term lift and exact split residue")


def rank(Y):
    p = 1009
    def reduce(q):
        return int(q.p)*pow(int(q.q), -1, p) % p

    mat = M.subs(u, k)
    det = sp.factor(mat.det())
    assert sp.degree(det, a) == 1
    deriv = sp.Matrix([[det.diff(x) for x in (C, D, a)]+[0]])
    vel = Y.subs(u, k)
    rows = []
    for i in range(1, 19):
        vals = {C: i, D: (i**3+13*i**2+977) % p}
        linear = sp.Poly(det.subs(vals), a)
        root = -reduce(linear.nth(0))*pow(reduce(linear.nth(1)), -1, p) % p
        assert root*(4*root+1) % p
        vals[a] = root
        def at(m):
            return m.subs(vals).applyfunc(reduce)
        test = at(mat)
        assert test.det() % p == 0
        rows.append(list(at(deriv)*test.adjugate()*at(vel) % p))
    m = sp.Matrix(rows).to_DM().convert_to(sp.GF(p))
    assert m.rank() == 18
    print("Rank 18 at the additional pole modulo", p)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    columns = velocities()
    identities(columns)
    rank(columns)
