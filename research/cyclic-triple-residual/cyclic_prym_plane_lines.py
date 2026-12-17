"""All moving lines in the Prym plane. Exact checks in characteristic 1009.

Use Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""

from functools import cache
from itertools import combinations

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly
import sympy as sp

from cyclic_prym_plane_covers import (
    Z, a, data, k, mons, plane, point, prime, reduce_mod, v, x, y,
)


@cache
def equations():
    return [[reduce_mod(h.subs(point), x, v, y)
             for h in [g, *(g.diff(t) for t in (x, v, y, Z, a))]]
            for g in plane()]


def scalar(t):
    return int(t.p)*pow(int(t.q), -1, prime) % prime


def tensor(A, B):
    return nmod_mat([[int(v0)*int(w0) % prime for v0 in r for w0 in s]
                     for r in A.tolist() for s in B.tolist()], prime)


def common_points():
    b, c, d, _, ell = data(point[Z], point[a])
    assert scalar(ell) and scalar(d)
    t = nmod_poly([0, 1], prime)
    A = (t+scalar(b/k))*scalar(k/point[Z]**2)
    B = t*scalar(6*c/point[Z])+scalar(3*k/point[Z])
    V = -A**2
    # On the conic, v=V/B. Its only point at y=0 is not on W=0.
    P = (-A**3+27*(t**6+1))*B**6+27*V**6+27*scalar(d)*t**2*V**2*B**4
    assert P.degree() == 12 and P.gcd(P.derivative()*B).degree() == 0
    P = P*pow(int(P[12]), -1, prime)
    X = nmod_mat([[int(i == j+1) if j < 11 else -int(P[i])
                   for j in range(12)] for i in range(12)], prime)
    I = X**0
    Am = (X+I*scalar(b/k))*scalar(k/point[Z]**2)
    Bm = X*scalar(6*c/point[Z])+I*scalar(3*k/point[Z])
    Vm = -(Am**2)*Bm.inv()

    def at_q(g):
        return sum((int(co)*X**i*Vm**j for (i, j, h), co in g.terms()), 0*I)

    U, W = equations()
    assert at_q(U[0]) == at_q(W[0]) == I*0
    w0, w1, w2 = map(at_q, W[1:4])
    assert (tensor(w0, X)+tensor(w1, Vm)+tensor(w2, I)).rank() == 132
    roots = [i for i in range(prime) if pow(i, 6, prime) == prime-1]
    assert len(roots) == 6
    for t0 in roots:
        M = X-t0*Vm
        g = M.charpoly()
        assert M.rank() == (t0*w0+w1).rank() == 12
        assert g.gcd(g.derivative()).degree() == 0
    print("Six points on y=0, twelve on the conic, rank 132 on ordered pairs")


def line_matrix(chart):
    ctx = nmod_mpoly_ctx.get(("b", "c", "t"), prime)
    b, c, t = ctx.gens()
    ctx2 = nmod_mpoly_ctx.get(("b", "c"), prime)
    coords = {"v": (t, b*t+c, 1), "x": (b*t+c, t, 1), "y": (t, 1, b*t+c)}
    x0, v0, y0 = coords[chart]

    def restrict(g):
        return sum(int(co)*x0**i*v0**j*y0**h for (i, j, h), co in g.terms())

    M = []
    for row, degree in zip(equations(), (4, 6), strict=True):
        dx, dv, dy, dz, da = map(restrict, row[1:])
        mat = [[ctx2.constant(0)]*8 for _ in range(degree+1)]
        for col, f in enumerate((dx, t*dx, dv, t*dv, dy, t*dy, dz, da)):
            for (i, j, l), co in f.terms():
                mat[l][col] += ctx2.from_dict({(i, j): int(co)})
        M.extend(mat)
    return M


def maximal_minors(M):
    minors = {(): M[0][0].context().constant(1)}
    for size in range(1, 9):
        new = {}
        for ix in combinations(range(len(M)), size):
            new[ix] = sum((-1)**(j+size-1)*M[i][size-1]*minors[ix[:j]+ix[j+1:]]
                          for j, i in enumerate(ix))
        minors = new
    return [d for d in minors.values() if d]


def chart_bound(chart, degree, required):
    # Only the leading monomials are needed for an upper bound on length.
    polynomials = maximal_minors(line_matrix(chart))
    indices = {m: i for i, m in enumerate(mons(degree)[::-1])}
    rows = []
    for f in polynomials:
        for i, j in mons(degree-f.total_degree()):
            row = [0]*len(indices)
            for (u, v0), co in f.terms():
                row[indices[u+i, v0+j]] = int(co)
            rows.append(row)
    M, rank = nmod_mat(rows, prime).rref()
    pivots = {next(j for j, a0 in enumerate(row) if a0) for row in M.tolist()[:rank]}
    assert all(indices[m] in pivots for m in required)
    print("Leading terms checked in chart", chart, "matrix",
          M.nrows(), M.ncols(), "rank", rank)


def chart_lengths():
    chart_bound("v", 19, [(1, 0), (0, 1)])
    chart_bound("y", 27, [(i, 6-i) for i in range(6)]+[(14, 0)])
    # The only point omitted by the first two charts is x=0.
    rows = []
    for f in maximal_minors(line_matrix("x")):
        coeffs = f.to_dict()
        assert (0, 0) not in coeffs
        rows.append([int(coeffs.get(m, 0)) for m in ((0, 1), (1, 0))])
    assert nmod_mat(rows, prime).rank() == 2
    print("Rank two on the linear terms at x=0")


def folds():
    r = sp.Symbol("r")
    b, c, d, _, _ = data(Z, a)
    col = sp.Matrix([(k*r+b)/Z**2, (k+2*c*r)/Z, 1+r**6, d*r*r])
    M = col.jacobian([r, Z, a]).row_join(sp.diag(2, 3, 6, 4)*col)
    M0 = M.subs(point)
    det = reduce_mod(M0.det(method="berkowitz"), r).monic()
    assert det.degree() == 9 and det.gcd(det.diff()).degree() == 0
    assert det == reduce_mod(r**9-74*r**8+333*r**7+413*r**3+307*r**2-217*r, r)
    # Differentiate the determinant by columns before specializing.
    changes = []
    for t in (r, Z, a):
        Md = M.diff(t).subs(point)
        total = 0
        for i in range(4):
            N = M0.copy()
            N[:, i] = Md[:, i]
            total += N.det(method="berkowitz")
        changes.append(sp.expand(total))
    M0[3, :] = sp.Matrix([changes+[0]])
    test = reduce_mod(M0.det(method="berkowitz"), r)
    assert test.degree() == 16 and test.gcd(det).degree() == 0
    print("Nine distinct lines, augmented determinant of degree 16 coprime")


if __name__ == "__main__":
    common_points()
    chart_lengths()
    folds()
