"""Secants at infinity in the moving line equations.

Run with Python 3.10+, python-flint, SymPy, NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations

from flint import nmod_mat, nmod_poly

from cyclic_prym_wave_targets import jet, labels


def parameters(p, z, a):
    k = 5*pow(7, -1, p) % p
    w = z*z-4
    d = (w-4*a*k*k) % p
    if not d*w*z*a*(1+4*a)*(w+k*k) % p:
        return None
    u = k*k*pow(d, -1, p)
    return k, a*w*u % p, 2*a*(w+2*k)*u % p, (1+a*(w+4*k))*u % p, d


def cycles(p, z, a):
    k, A, B, C, _ = parameters(p, z, a)
    x = nmod_poly([0, 1], p)
    m = k*x+A
    r = m*pow(3*z, -1, p)
    den = k+B*x
    num = -m*r
    f = (x**6+1-z*r**3)*den**6+num**6+C*x*x*num**2*den**4
    assert f.degree() == 12 and f.gcd(den) == f.gcd(f.derivative()) == 1
    return sorted(g.degree() for g, _ in f.factor()[1])


def pairs(p, z, a):
    param = parameters(p, z, a)
    if param is None:
        return
    k, A, B, C, D = param

    def inv(i):
        return pow(int(i), -1, p)

    def point(x):
        if not (k+B*x) % p:
            return None
        m = (k*x+A) % p
        r = m*inv(3*z) % p
        t = -m*r*inv(k+B*x) % p
        if (x**6+t**6+1+C*x*x*t*t-z*r**3) % p:
            return None
        # Rows given by q, q_R in x,t at the triple root.
        fx = k*r*r+B*t*r+2*C*x*t*t+6*x**5
        ft = (k+B*x)*r+2*C*x*x*t+6*t**5
        gx = 2*k*r+B*t
        gt = k+B*x
        det = (fx*gt-ft*gx) % p
        if not det:
            return None
        motion = []
        for e in labels:
            v = vr = 0
            for (i, j, h, l, n, b), u in jet(e).items():
                assert b == 0
                c = int(u.numerator)*inv(u.denominator)*inv(D)*x**i*z**j*a**h*t**n % p
                v += c*r**l
                if l:
                    vr += l*c*r**(l-1)
            motion.append(((vr*ft-v*gt)*inv(det) % p, (v*gx-vr*fx)*inv(det) % p))
        return x, t, det, motion

    pts = [v for i in range(p) if (v := point(i)) is not None]
    for (x, t, d, m), (y, u, f, n) in combinations(pts, 2):
        if t == u:
            continue
        s = (x-y)*inv(t-u) % p
        if not (1+s**6) % p:
            continue
        row = [(dx-dy-s*(dt-du))*inv(t-u) % p
               for (dx, dt), (dy, du) in zip(m, n)]
        yield (p, z, a, x, t, y, u, s, (x-s*t) % p, d, f), row


def open_conditions(key):
    p, z, a, x, t, y, u, s, c, d, f = key
    assert (s*t+c-x) % p == (s*u+c-y) % p == 0
    k, A, B, C, _ = parameters(p, z, a)
    T = nmod_poly([0, 1], p)
    v = s*T+c
    m = k*v+A
    n = (k+B*v)*T
    o = T**6+v**6+1+C*v*v*T*T
    I = -(m*m+3*z*n)*pow(3*z*z, -1, p)
    J = -(o+m*n*pow(3*z, -1, p)+2*m**3*pow(27*z*z, -1, p))*pow(z, -1, p)
    X = (T-t)*(T-u)
    L = (I//X)*pow(3, -1, p)
    W = J//X
    assert I == 3*X*L and J == X*W and L.degree() == 0
    F = (-4*I**3-27*J**2)//X**2
    assert F.degree() == 8 and F.gcd(X) == F.gcd(F.derivative()) == 1
    i = z*z*int(W(t))**2*pow(d, -1, p) % p
    j = z*z*int(W(u))**2*pow(f, -1, p) % p
    ds, dc = (i+j) % p, (-u*i-t*j) % p
    assert ds*dc % p
    return X, L, W, ds, dc


def rank_check(p, expected):
    rows = []
    for z in (1, 3):
        for a in range(1, 24):
            for key, row in pairs(p, z, a):
                if nmod_mat(rows+[row], p).rank() > len(rows):
                    open_conditions(key)
                    rows.append(row)
    assert len(rows) == len(labels) == 26
    assert int(nmod_mat(rows, p).det()) == expected
    print("Secant motion", p, len(rows), expected)


def formal_check(p, z, a, first, expected):
    # Encode t^i eps^j as T^(i+7*j). All products below have t-degree <= 6.
    key, row = next((v, r) for v, r in pairs(p, z, a) if v[3:7] == first)
    X, L, W, ds, dc = open_conditions(key)
    s, c = key[7:9]
    k, A, B, C, _ = parameters(p, z, a)
    T = nmod_poly([0, 1], p)
    E = T**7

    def pack(f, n):
        return [int(f[i]) for i in range(n)]

    init = [s, c]+pack(X, 2)+pack(L, 3)+pack(W, 5)
    init = [nmod_poly([v], p) for v in init]

    def coeff(polys):
        return sum(g*T**i for i, g in enumerate(polys))

    def equations(v, e, delta=0, original=False):
        x = v[0]*T+v[1]
        X = T*T+coeff(v[2:4])
        L, W = coeff(v[4:7]), coeff(v[7:])
        m = k*x+A
        n = (k+B*x)*T
        o = T**6+x**6+1+C*x*x*T*T+delta*x*T**4
        if original:
            # e^3 (q(r)-b^3) with -z the cube of the correcting constant.
            r = X+e*m*pow(3*z, -1, p)
            return -z*r**3+e*m*r**2+e**2*n*r+e**3*o+z*(X+e**2*L)**3
        g = m*pow(3*z, -1, p)
        I = -(n+m*g)*pow(z, -1, p)
        J = -(o+n*g+2*z*g**3)*pow(z, -1, p)
        return 3*X*L+3*e**2*L**2-e*W-I, X*W+e**3*L**3-J

    def part(eq, j):
        return [int(g[7*j+i]) for g, d in zip(eq, (5, 7)) for i in range(d)]

    assert equations(init, 0) == (0, 0)
    jac = []
    for i in range(12):
        v = init.copy()
        v[i] = v[i]+E
        jac.append(part(equations(v, 0), 1))
    jac = nmod_mat(jac, p)
    inv = jac.inv()

    def solve(eq, j):
        return [int(v) for v in (-nmod_mat([part(eq, j)], p)*inv).tolist()[0]]

    dn = solve(equations(init, 0, E), 1)[0]
    assert dn == row[labels.index((0, 4, 1, 1, 0, 0))]
    v = init.copy()
    for j in range(1, 8):
        step = solve(equations(v, E), j)
        if j == 1:
            assert step[:2] == [ds, dc]
        v = [u+h*E**j for u, h in zip(v, step)]
        assert not any(part(equations(v, E), j))
        assert equations(v, E, original=True) % E**(j+3) == 0
    result = (int(jac.det()), ds, dc, dn)
    print("Lift", p, result, "original equation through order 9")
    assert result == expected


if __name__ == "__main__":
    assert labels == sorted(labels)
    for p, cases in [(13, [(3, 1, [12]), (3, 9, [2, 5, 5]), (3, 12, [1, 11])]),
                     (19, [(1, 8, [12]), (1, 11, [2, 3, 7]), (3, 18, [1, 11])])]:
        for z, a, pattern in cases:
            assert cycles(p, z, a) == pattern
        print("Three cycle types OK", p)
    formal_check(13, 1, 9, (5, 6, 6, 9), (11, 7, 5, 4))
    formal_check(19, 1, 15, (7, 10, 9, 8), (5, 13, 6, 3))
    rank_check(1009, 113)
    rank_check(1013, 701)
