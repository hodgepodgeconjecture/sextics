"""Two exceptional families on the fixed weighted line scheme. Prepared with OpenAI Codex assistance."""
from math import gcd

import sympy as sp
from flint import nmod_mat as Matrix, nmod_poly as Poly
from cyclic_prym_root_lines import check_input, equation

P = 2017
K = 5*pow(7, -1, P) % P
Q = 2
X = Poly([0, 1], P)


def weights():
    t, w, r, k, q, z, n, p = sp.symbols("t w r k q z n p")
    x, a, b, y, s, eps = sp.symbols("x a b y s eps")
    rho = w
    Z = q*t**3+n*t**2+p*t+z
    known = rho+x+r*t
    other = a*t+b
    common = 6*rho**5*(x+r*t)+t**6+other**6+Z**2+k*t**3*Z
    scale = {u: u*eps**j for j, us in ((1, [t, n, b]), (2, [p, s]),
                                        (3, [z, y]), (5, [r]), (6, [x])) for u in us}
    for i, (xx, ww) in enumerate([(known, other), (other, known)]):
        f = equation([t, 1, xx, y+s*t, ww], Z, k)
        parts = sp.Poly(f.xreplace(scale), eps)
        g = t**3+Z if i == 0 else t**2*other
        leading = common + k*rho**(i+1)*(y+s*t)*g
        assert parts.nth(0) == 1+rho**6
        assert all(parts.nth(j) == 0 for j in range(1, 6))
        assert sp.expand(parts.nth(6)-leading) == 0
        assert sp.expand(leading).coeff(t, 6) == 1+a**6+k*q+q**2
        m = sp.symbols("m")
        h = 2*q+k
        A = 1+q if i == 0 else a
        G, J = ((1/A, 1/A) if i == 0 else (m, 0))
        S, T = sp.symbols("S T")
        coeff = sp.Poly(leading.subs({n: 1, b: a*m, s: S/(A*k*rho**(i+1)),
                                      y: T/(A*k*rho**(i+1))}), t)
        for j, term in enumerate([15*a**6*m**4+2*z+p*p+G*T+J*p*S,
                                  20*a**6*m**3+2*p+h*z+T+G*S,
                                  15*a**6*m*m+1+h*p+S, 6*a**6*m+h]):
            assert sp.cancel(coeff.nth(2+j)-term) == 0


def inv(x):
    return pow(int(x), -1, P)


def quadratic(family):
    h = (2*Q+K) % P
    d = -(1+Q*Q+K*Q) % P
    m = -h*inv(6*d) % P
    gamma, kappa = (inv(1+Q), inv(1+Q)) if family == 0 else (m, 0)
    S = -(15*d*m*m+1+h*X)
    T0 = -(20*d*m**3+2*X+gamma*S)
    z = -(15*d*m**4+X**2+gamma*T0+kappa*X*S)*inv(2-gamma*h)
    assert z.degree() == 2
    return z


def multiply(u, v, f):
    a, b = u
    c, d = v
    return a*c+b*d*f, a*d+b*c


def power(u, n, f):
    if n == 1:
        return u
    v = power(multiply(u, u, f), n//2, f)
    return multiply(v, u, f) if n % 2 else v


def extract(a):
    return Poly([int(a[i]) for i in range(P-1, a.degree()+1, P)], P)


def elliptic(a):
    return int((a**((P-1)//2))[P-1])


def data(z):
    c, b, a = [int(z[i]) for i in range(3)]
    t = X
    f = (b+t)**2-4*a*(c+t**2+Q*t**3)
    px = (-(b+t)*inv(2*a), Poly([inv(2*a)], P))
    J = (px[0]+3*Q*t*t+2*t, px[1])
    R = ((1+Q*t)**2-4*Q*(px[0]+t+Q*t*t), -4*Q*px[1])
    # Use X also as the parameter p in the quartic.
    d = X**2-4*Q*X**3-4*z-27*Q**2*z**2+18*Q*X*z
    assert f.degree() == 3 and d.degree() == 4
    assert d.gcd(d.derivative()) == 1 and f.gcd(f.derivative()) == 1
    u = multiply(multiply(J, J, f), R, f)
    v = multiply(multiply(R, R, f), J, f)
    D, E = 0*t, 0*t
    for i in reversed(range(5)):
        D, E = multiply((D, E), px, f)
        D += int(d[i])
    assert u == (D, E)
    return f, d, u, v


def cartier(f, pol):
    h = power(pol, (P-1)//3, f)
    rows = []
    for g in [(1, 0), (X, 0), (X*X, 0), (0, 1)]:
        a, b = multiply(h, g, f)
        c, d = extract(a*f**((P-1)//2)), extract(b)
        assert c.degree() <= 2 and d.degree() <= 0
        rows.append([int(c[i]) for i in range(3)]+[int(d[0])])
    return Matrix(rows, P)


def cutoff(a):
    return a.truncate(P)


def local_root(f, constant, n):
    # Power series through degree P-1. Only used at nonzero values.
    z = Poly([constant], P)
    m = 1
    assert z[0] and (z**n)[0] == f[0]
    while m < P:
        m = min(2*m, P)
        d = (n*z**(n-1)).inverse_series_trunc(m)
        z = (z-(z**n-f).mul_low(d, m)).truncate(m)
    assert not cutoff(z**n-f)
    return z


def direct(z, f, d, M, N):
    # Local Cartier extraction directly on the cover. Also count all points.
    squares = [[] for _ in range(P)]
    cubes = [[] for _ in range(P)]
    for x in range(P):
        squares[x*x % P].append(x)
        cubes[x**3 % P].append(x)
    a, b = map(int, (z[2], z[1]))
    ell = len(squares[int(d[4])])
    base = 1
    total = len(cubes[int(d[4])*inv(2*a*int(f[3]))**4 % P])
    vectors = []
    target = 1
    for x in range(P):
        ell += len(squares[int(d(x))])
        target += len(squares[(x**3+1) % P])
        for y in squares[int(f(x))]:
            base += 1
            p = (y-b-x)*inv(2*a) % P
            roots = cubes[int(d(p))]
            total += len(roots)
            if not y or not roots or not roots[0] or len(vectors) == 4:
                continue
            column = [1, x, x*x % P, y]
            if Matrix(vectors+[column], P).rank() == len(vectors):
                continue
            vectors.append(column)
            t = X+x
            V = local_root(f(t), y, 2)
            U = (V-b-t)*inv(2*a)
            assert not cutoff(U*t+Q*t**3+t*t+z(U))
            r = local_root(d(U), roots[0], 3)
            J = 3*Q*t*t+2*t+U
            h = cutoff(r*r*J.inverse_series_trunc(P))
            eta = V.inverse_series_trunc(P)
            assert int(eta[P-1]) == elliptic(f)*inv(y) % P
            for g, mat in [(r, M), (h, N)]:
                line = eta.mul_low(g.inverse_series_trunc(P), P)
                values = [int((line*i)[P-1]) for i in (1, t, t*t, V)]
                check = [int(row[0])*int(line[0]) % P
                         for row in (mat*Matrix([column], P).transpose()).tolist()]
                assert values == check
    assert len(vectors) == 4
    traces = [elliptic(d), elliptic(f), elliptic(f)+sum(int(m[i, i]) for m in [M, N]
              for i in range(4)), elliptic(1+X**3)]
    counts = [ell, base, total, target]
    assert all((n+s-1) % P == 0 for n, s in zip(counts, traces))
    return counts


def verify(family):
    z = quadratic(family)
    f, d, u, v = data(z)
    M, N = cartier(f, u), cartier(f, v)
    num = direct(z, f, d, M, N)
    assert elliptic(1+X**3) == 1983
    assert num == ([2012, 1955, 1960, 2052], [1998, 1956, 1911, 2052])[family]
    block = M.charpoly()*N.charpoly()
    test = (X-elliptic(d))*(X-elliptic(f))*block
    orders = [m for m in range(1, 2*36**2+1)
              if sum(gcd(m, i) == 1 for i in range(1, m+1)) <= 36]
    assert len(orders) == 72 and max(orders) == 126
    assert all(test.gcd(X**m-pow(1983, m, P)) == 1 for m in orders)
    print(("vx", "vw")[family], "quadratic", z, "quartic", d, "cubic", f)
    print("Cartier", elliptic(d), elliptic(f), block, "point counts", num)


if __name__ == "__main__":
    assert sp.isprime(P) and P % 3 == 1
    check_input()
    weights()
    verify(0)
    verify(1)
