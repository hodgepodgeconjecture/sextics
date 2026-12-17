"""Moving tritangent contacts on the genus-four quotient.

Run with Python 3.10+ and python-flint. Prepared with OpenAI Codex assistance.
"""

from flint import nmod_mat, nmod_poly

PRIME = 29
TRIPLES = [
    ([3, 6, 9], [9, 18, 9, 22], [16, 5, 1]),
    ([5, 7, 10], [13, 2, 2, 13], [28, 27, 14]),
    ([25, 20, 25], [13, 2, 17, 25], [24, 22, 9]),
    ([27, 17, 11], [14, 22, 18, 20], [24, 5, 2]),
]


def matrix(rows):
    return nmod_mat(rows, PRIME)


def poly(row):
    return nmod_poly(row, PRIME)


def inv(x):
    return pow(int(x), -1, PRIME)


def quotient(f, g):
    q, r = divmod(f, g)
    assert not r
    return q


def mons(d):
    return [(i, j) for j in range(d//2+1) for i in range(d-2*j+1)]


def vec(f):
    # Kronecker substitution s = T^16. The calculations before division
    # have T degree below 16 and every exact division has monic s term.
    assert all(i % 16+2*(i//16) <= 8 for i, a in enumerate(f) if a)
    return [int(f[i+16*j]) for i, j in mons(8)]


def inputs():
    k = 5*inv(7) % PRIME
    r, c, d = 3, 2, 2
    ell = k*(r**3+r*d+c*d) % PRIME
    m = (r**6+k*((r**3+r*r)*c*d+r*d**3)) % PRIME
    n = (c**6+d**6) % PRIME
    assert (ell, m, n) == (14, 8, 12)
    assert matrix([
        [k*(3*r*r+d), k*d, k*(r+c)],
        [6*r**5+k*((3*r*r+2*r)*c*d+d**3), k*(r**3+r*r)*d,
         k*((r**3+r*r)*c+3*r*d*d)],
        [0, 6*c**5, 6*d**5],
    ]).det()
    x = poly([0, 1])
    for b in (m, m-ell*ell*inv(4)):
        branch = 1+x+b*x*x+n*x**3
        assert branch.gcd(branch.derivative()) == 1

    s = x**16
    F = 1+x**6+s+ell*x**3*s+m*s*s+n*s**3
    ft = 6*x**5+3*ell*x*x*s
    fs = 1+ell*x**3+2*m*s+3*n*s*s
    fv = 6+4*s+ell*x**3*s+2*m*s*s
    assert x*ft+2*s*fs+fv == 6*F
    exact = []
    for a, derivative, degree in [(0, ft, 3), (1, fs, 4), (2, fv, 3)]:
        for i, j in mons(degree):
            y = x**i*s**j
            dy = [i*x**max(i-1, 0)*s**j, j*x**i*s**max(j-1, 0),
                  (degree-i-2*j)*y][a]
            exact.append(vec(y*derivative-dy*F))

    packets = []
    for coefficients, square, roots in TRIPLES:
        P, b = poly(coefficients), poly(square)
        assert b*b == 1+x**6+P+ell*x**3*P+m*P**2+n*P**3
        assert b.degree() == 3 and len(set(roots)) == 3
        assert all(b(t) == 0 and P(t) != 0 for t in roots)
        S = 1+ell*x**3+2*m*P+3*n*P**2
        assert b.gcd(S) == 1
        jac = [S*x**i for i in range(3)]+[-2*b*x**i for i in range(4)]
        assert matrix([[g[i] for i in range(7)] for g in jac]).det()
        rows = []
        for G, g in zip((x**3*s, s*s, s**3), (x**3*P, P**2, P**3)):
            dp = -S.xgcd(b)[1]*g % b
            db = quotient(g+dp*S, 2*b)
            v = -db*b.derivative().xgcd(b)[1] % b
            K = quotient(db+v*b.derivative(), b)
            pi = dp+v*P.derivative()+2*int(v[2])*x*(s-P)
            H = quotient(G+v*ft+pi*fs-2*K*F, s-P)
            # Verify the identity again in bivariate degree bounds.
            assert all(i % 16+2*(i//16) <= 4 for i, h in enumerate(H) if h)
            assert (s-P)*H == G+v*ft+pi*fs-2*K*F
            rows.append(b*H)

        for omitted, first in [(0, 1), (1, 0)]:
            t, q = roots[omitted], roots[first]
            ell0 = int(b.derivative()(q))*inv(q-t)*(x-t)
            values = [int(ell0(j)*inv(b.derivative()(j))) for j in roots]
            assert values[omitted] == 0 and values[first] == 1
            assert values[-1] == PRIME-1
            packets.append([vec(ell0*h) for h in rows])
    tests = [vec(g) for g in (x**4*s, x*s**2, x*s**3, x*s)]
    return exact, packets, tests


def projected(sector):
    exact, packets, tests = inputs()
    columns = [i for i, (t, _) in enumerate(mons(8))
               if sector is None or t % 3 == sector]

    def cut(rows):
        return matrix([[row[i] for i in columns] for row in rows])

    kernel, size = cut(exact).nullspace()
    assert size == (8 if sector is None else 3)

    def reduce(rows):
        a = cut(rows)*kernel
        return matrix([[a[i, j] for j in range(size)] for i in range(a.nrows())])

    return [reduce(rows) for rows in packets], reduce(tests)


def check():
    for sector in (1, 0, None):
        packets, tests = projected(sector)
        size = tests.ncols()
        if sector == 1:
            assert tests.rank() == 3
        if sector is not None:
            assert packets[0].det()
        rows = []
        ranks = []
        for a in packets[:size]:
            for i in range(3):
                row = []
                for t in range(3):
                    j, k = (t+1) % 3, (t+2) % 3
                    row.extend(a[j, h]*int(k == i)-a[k, h]*int(j == i)
                               for h in range(size))
                rows.append(row)
            ranks.append(matrix(rows).rank())
        assert ranks == list(range(3, 3*size+1, 3))
        print("sector", sector, "ranks", ranks)


if __name__ == "__main__":
    check()
