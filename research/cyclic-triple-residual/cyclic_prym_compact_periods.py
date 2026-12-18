"""Checks for cyclic-prym-compact-periods.md. Prepared with OpenAI Codex assistance."""
from collections import Counter
from itertools import combinations

from sympy import Matrix, Poly, Rational, Symbol, cancel, discriminant, expand, eye, symbols, zeros

from cyclic_prym_triangle import elimination, k, mod, mons, p, values
from cyclic_prym_triangle import F, a, e, w


def residue(group):
    """Coalescence of one group of the five finite branch points."""
    b = [1, 2, 1, 1, 1]
    mat = zeros(5)
    for i, j in combinations(group, 2):
        mat[i, i] -= b[j]
        mat[i, j] += b[i]
        mat[j, j] -= b[i]
        mat[j, i] += b[j]
    return mat/6


def boundary():
    # Restrict to the kernel of the sum of the five entries.
    basis = eye(5)[:, :4]
    basis[4, :] = Matrix([[-1]*4])
    op = 2*eye(5)+residue([0, 2, 3, 4])+residue([2, 3, 4])
    restricted = (op*basis)[:4, :]
    assert basis*restricted == op*basis
    small, middle = Rational(5, 6), Rational(4, 3)
    assert restricted.eigenvals() == {small: 2, middle: 1, 2: 1}
    low = Matrix.hstack(*((restricted-small*eye(4)).nullspace()))
    mid = Matrix.hstack(*((restricted-middle*eye(4)).nullspace()))
    assert low[:2, :] == zeros(2) and low[2:4, :].det()
    assert mid[0] and mid[1] == 0
    assert (residue([0, 1])*2).eigenvals() == {0: 4, -1: 1}
    print("Infinity exponents", sorted(restricted.eigenvals()), "and leading coordinates")

    # Integrability after passing from p,q to L,M.
    l, z, b, ap, aq, apq = symbols("l z b ap aq apq")
    u = -2*l*aq
    v = 4*(ap+aq)
    ul = -2*aq+4*l**2*Symbol("aqq")
    vl = -8*l*(apq+Symbol("aqq"))
    assert cancel((ul+l*vl/2+v/3).subs(apq, (ap/3-aq/6)/l**2)) == 0
    # 6 z^(2/3) times the differential on the first sheet.
    dz, db = symbols("dz db")
    dm = b*dz+z*db
    assert expand((-2*u*dz+v*dm).subs(l, -z-b)
                  -4*ap*dm-4*z*aq*(db-dz)) == 0


def line_search():
    """Test every possible scalar monodromy on Z=1, at one specialization."""
    b, fixed = [1, 2, 1, 1, 1], [3, 1, 2]

    def inv(x):
        return pow(x, -1, p)

    roots = [c*inv(4) % p for c in fixed]
    for c, y in zip(fixed, [260, 469, 55]):
        assert (y*y+c) % p == 0
        roots.extend([(1+y) % p, (1-y) % p])
    assert len(set(roots+[-1 % p])) == 10

    def rows(x, mask):
        points = [4*x, -(1-x)**2]+fixed
        speeds = [4, 2-2*x, 0, 0, 0]
        assert len(set(t % p for t in points)) == 5
        log = -inv(1+x)
        for j, y in enumerate(roots):
            if mask >> j & 1:
                log -= (2 if j < 3 else 3)*inv(6)*inv(x-y)
        powers = [x**i % p for i in range(5)]
        for vector in [[1]*5, points]:
            yield [v*t % p for v in vector for t in powers]
        for i in range(5):
            coeff = [0]*5
            for j in range(5):
                if j == i:
                    continue
                c = (speeds[i]-speeds[j])*inv(points[i]-points[j])*inv(6) % p
                coeff[i] += b[j]*c
                coeff[j] -= b[i]*c
            coeff[i] += log
            yield [((coeff[j]+(n*inv(x) if i == j else 0))*t) % p
                   for j in range(5) for n, t in enumerate(powers)]

    ranks = Counter()
    for mask in range(512):
        matrix = [row for x in range(2, 7) for row in rows(x, mask)]
        ranks[elimination(matrix)[0]] += 1
    print("Possible lines by test rank", dict(ranks))
    assert ranks == {25: 512}


def variation():
    # f,g,h on the slice have degree bounds 1,2,0.
    x = Symbol("x")
    f0, f1, g0, g1, g2, h = unknowns = symbols("f0 f1 g0 g1 g2 h")
    f, g = f0+f1*x, g0+g1*x+g2*x**2
    u, v = 4*x, -(1-x)**2
    conditions = []
    for b in (3, 1, 2):
        for q, poly in [(u, f), (v, g)]:
            test = poly if b != 2 else (poly-h)*q.diff(x)+1
            conditions.extend(Poly(test, x).rem(Poly(q-b, x)).all_coeffs())
    eq = Matrix(conditions)
    mat = eq.jacobian(unknowns)
    aug = mat.row_join(eq.subs(dict.fromkeys(unknowns, 0)))
    print("Variation interpolation", mat.rank(), aug.rank())
    assert (mat.rank(), aug.rank()) == (6, 7)


def slice_check():
    # Tangent R+S-D at (r,s,e)=(2,3,-5).
    sample = {**values, e: -5}
    cols = mons(2)
    at = F.subs(sample)
    rows = []
    for i, j in mons(1):
        for numerator in (at, w+a-1):
            row = [0]*len(cols)
            for (m, n), v in Poly(a**2*numerator, a, w).terms():
                row[cols.index((i+m-2, j+n))] += mod(v)
            rows.append(row)
    # Independent gradients for this sample.
    for i, j in mons(1):
        for theta in (0, 1):
            row = [0]*len(cols)
            for (m, n), v in Poly(a**2*at, a, w).terms():
                row[cols.index((i+m-2, j+n))] += mod(v)*(i-m+2, 3*j+1-3*n)[theta]
            rows.append(row)
    rank, det = elimination(rows)
    assert rank == 16
    print("Slice rank and determinant", rank, det)
    for x in [2, -k]:
        ct = a**4+(x+1)*a**3-(x+3)*a**2+1
        dq = expand((k*a+x)**2*a**2-4*ct)
        assert discriminant(ct, a) and discriminant(dq, a)
        assert ct.subs(a, 1) == 0
    assert ct.diff(a).subs(a, 1) == 1-k
    print("Two smooth fibers and the moving collision")


if __name__ == "__main__":
    boundary()
    line_search()
    variation()
    slice_check()
