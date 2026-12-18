"""Two moving marks in cyclic-prym-conic-marks.md.

Exact minor and residue tests on the specified reduction.
Prepared with OpenAI Codex assistance.
"""

from itertools import permutations

from flint import nmod_mat, nmod_poly


P = 11


def poly(values):
    return nmod_poly(values, P)


def matrix(rows):
    return nmod_mat(rows, P)


s = poly([0, 1])


def equations(h, z):
    u, v, x, y, w = h
    ell = u**3 + u*y*w + v*x*y
    m = u**3*v*x*y + (u*w)**2*x*y + u*v*y**3*w
    f = 7*(sum(t**6 for t in h) + z*z) + 5*(ell*z + m)
    c = 14*z + 5*ell
    grad = [
        (3*u*u+y*w)*z + 3*u*u*v*x*y + 2*u*w*w*x*y + v*y**3*w,
        x*y*z + u**3*x*y + u*y**3*w,
        v*y*z + u**3*v*y + (u*w)**2*y,
        (u*w+v*x)*z + u**3*v*x + (u*w)**2*x + 3*u*v*y*y*w,
        u*y*z + 2*u*u*w*x*y + u*v*y**3,
    ]
    return f, c, [42*t**5 + 5*b for t, b in zip(h, grad)]


def det(columns):
    total = 0
    for perm in permutations(range(5)):
        term = 1
        for i, j in enumerate(perm):
            if sum(l < j for l in perm[i+1:]) % 2:
                term = -term
            term *= columns[i][j]
        total += term
    return total


def solve():
    p = [2, 4, 2, 3, 5]
    b = [7, 3, 7, 7, 3]
    r = [4, 10, 10, 9, 8]
    assert matrix([p, b, r]).rank() == 3
    h = [poly([i, j, k]) for i, j, k in zip(p, b, r)]
    a = poly([6, 9, 10, 8])
    z = a(s**2)
    f, c, grad = equations(h, z)
    assert f.is_zero() and z.degree() == c.degree() == 6
    assert z.gcd(c).degree() == 0
    for g in (z, c):
        assert g[0] and g.gcd(g.derivative()).degree() == 0

    jets = [w*s**j for j in range(3) for w in grad]
    jets += [c*s**(2*j) for j in range(4)]

    def block(cols):
        return matrix([[jets[j][i] for j in cols] for i in range(13)])

    def endpoint(first):
        return block([i for i in range(19)
                      if i != 5 and i not in range(first, first+5)])

    left = endpoint(0)
    d0, d1 = int(left.det()), int(endpoint(10).det())
    assert (d0, d1) == (5, 10)
    print("Endpoint minors", d0, d1)
    velocities = -left.inv()*block(range(1, 5))
    wings, changes = [], []
    for k in range(4):
        row = [int(i == k+1) for i in range(6)]
        row += [int(velocities[t, k]) for t in range(13)]
        assert sum(j*w for j, w in zip(row, jets)).is_zero()
        wings.append([poly(row[l:15:5]) for l in range(5)])
        changes.append(poly(row[15:]))
    return h, a, z, c, wings, changes


def marks(a, changes):
    _, inv, _ = a.derivative().xgcd(a)
    v = [(-inv*da) % a for da in changes]
    for da, w in zip(changes, v):
        assert ((da+w*a.derivative()) % a).is_zero()
    k = matrix([[w[i] for w in v] for i in (0, 2)])
    assert k == matrix([[0, 0, 2, 1], [9, 8, 7, 9]])
    assert k.rank() == 2
    return k


def residues():
    h, a, z, c, wings, changes = solve()
    k = marks(a, changes)
    coeffs = []
    for j in range(4):
        columns = [h, [t.derivative() for t in h]] + wings[:j] + wings[j+1:]
        b, rem = divmod((-1)**j * det(columns), c)
        assert rem.is_zero() and b.degree() <= 2
        coeffs.append(b)
    assert matrix([[b[i] for b in coeffs] for i in range(3)]).rank() == 3
    _, inv, _ = z.derivative().xgcd(z)
    assert (inv*z.derivative()) % z == poly([1])
    rows = []
    for q in (h[0]*h[4], h[1]*h[2], h[1]*h[3]):
        # Lagrange interpolation and, independently, the ordinary algebra trace
        row = []
        for b in coeffs:
            v = (q*s*b*inv) % z
            tr = sum((v*inv*s**i % z)[i] for i in range(6))
            assert tr == v[5]/z[6]
            row.append(tr)
        rows.append(row)
    l = matrix(rows)
    assert l == matrix([[4, 7, 10, 6], [3, 5, 7, 5], [4, 9, 1, 0]])
    assert l.rank() == 3
    assert l*k.transpose() == matrix([[4, 7], [8, 7], [2, 5]])
    print("Two independent marks and three independent residue rows")
    print("Endpoint contractions")
    print(l*k.transpose())


if __name__ == "__main__":
    residues()
