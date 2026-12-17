"""A section isolating one line at five, and normalizations in the quartic test.

Requires SymPy and PyYAML. Prepared with OpenAI Codex assistance.
"""
import sympy as sp

from cyclic_prym_frame_surface import system


def adjunction():
    x, y, h1, h2, h3 = sp.symbols("x y h1 h2 h3")
    S = 1+h1*x+h2*y+h3*x**2
    derivative = lambda f: y*f.diff(x)+sp.Rational(3, 2)*x**2*f.diff(y)
    assert derivative(y**2-x**3-1) == 0
    assert sp.expand(derivative(S)-h1*y-sp.Rational(3, 2)*h2*x**2-2*h3*x*y) == 0
    # Sign with the normal differential last in the adjunction formula.
    h1_on_D = -(1+h2*y+h3*x**2)/x
    assert sp.cancel(x*derivative(h1_on_D)+derivative(S).subs(h1, h1_on_D)) == 0
    # Compute the trace identities of the four coordinates in the standard chart.
    # If the roots are simple, the trace of B(x)/P'(x) is [x^3]B/lc(P)
    # for B of degree at most three. Here P=(1+h1*x+h3*x^2)^2-h2^2*(1+x^3).
    P = (1+h1*x+h3*x**2)**2-h2**2*(1+x**3)
    Y = -(1+h1*x+h3*x**2)/h2
    assert sp.expand(P.diff(x)+2*h2*derivative(S).subs(y, Y)) == 0
    for entry in [1, x, Y, x**2]:
        assert sp.degree(entry, x) < 3
    print("quartic derivative, adjunction and four zero total traces checked")


def surface():
    variables, eq, _, M, _ = system()
    z = variables[:8]
    point = (0, 2, 1, 2, 3, 3, 4, 0)
    at = dict(zip(z, point))

    def residue(f):
        f = f.subs(variables[9], 0)
        coefs = {}
        for term, c in sp.Poly(f, *variables[:9], domain=sp.QQ).terms():
            coefs[term] = int(c.p)*pow(int(c.q), -1, 5) % 5
        return sp.Poly.from_dict(coefs, variables[:9], modulus=5).as_expr()

    rows = [residue(f) for f in eq]
    p = variables[8]
    assert all(r.subs({**at, p: 2}) % 5 == 0 for r in rows)
    assert sp.diff(rows[2], p) == 2
    assert all(not rows[i].has(p) for i in (0, 1, 3, 4, 5, 6))
    P = -3*rows[2].subs(p, 0)

    # Basis of Pluecker hyperplanes vanishing at the seed, on [T,y]=1.
    a = [z[0], z[1], 1, z[2], 0, z[3]]
    b = [z[4], z[5], 0, z[6], 1, z[7]]
    minors = [sp.sympify(a[i]*b[j]-a[j]*b[i])
              for i in range(6) for j in range(i+1, 6) if (i, j) != (2, 4)]
    through = [g-g.subs(at) for g in minors]
    assert len(through) == 14
    assert all(sp.Poly(g, *z).total_degree() <= 2 for g in through)
    # Concrete rows with the required jets. The base-locus argument in the
    # note chooses the final two rows from the open set of admissible pairs.
    ell, m = z[7], 2*(z[5]-3-z[7])
    f = [rows[i] for i in (0, 1, 3, 4, 5, 6)]+[ell, m]
    J = sp.Matrix(f).jacobian(z).subs(at)
    assert J.det() % 5 == 1
    tangent = J.inv_mod(5)[:, 6:]
    d = sp.Matrix([z[7], P]).jacobian(z).subs(at)*tangent
    assert d.applyfunc(lambda e: e % 5) == sp.eye(2)
    jets = (sp.Matrix(through).jacobian(z).subs(at)*tangent).applyfunc(lambda e: e % 5)
    assert {tuple(r) for r in jets.tolist()} >= {(1, 0), (4, 2)}

    def divide(g):
        # Replace coordinates by their seed entries one by one.
        current = g
        row = []
        for v in z:
            next_g = current.subs(v, at[v])
            entry, remainder = sp.div(current-next_g, v-at[v], *z)
            assert remainder == 0
            row.append(entry)
            current = next_g
        assert current % 5 == 0
        assert sp.expand(g-current-sum((v-at[v])*e for v, e in zip(z, row))) == 0
        assert [e.subs(at) for e in row] == [g.diff(v).subs(at) for v in z]
        return row

    differences = sp.Matrix([divide(g) for g in f[:6]+through])
    assert differences.subs(at) == sp.Matrix(f[:6]+through).jacobian(z).subs(at)
    sizes = [max(sp.Poly(g, *z).total_degree() for g in row)
             for row in differences.tolist()]
    bound = sum(sizes[:6])+2*max(sizes[6:])
    assert bound == 32
    print("six rows and 14 Pluecker forms, seed Jacobian 1, separator degree", bound)

    # The trace coefficient uses the actual determinant normalization.
    full = sp.Matrix(rows).jacobian(variables[:7]).subs({**at, p: 2})
    N = M.applyfunc(residue).subs({**at, p: 2}).det() % 5
    coeff = 81*int(N)*point[5]*point[6]*pow(int(full.det()), -1, 5) % 5
    Db = -sp.Matrix.hstack(sp.Matrix(point[:4]), sp.Matrix(point[4:]),
                           tangent[4:, :]).det()
    assert coeff == 162*point[5]*point[6]*Db % 5 == 4
    return coeff


def bound_and_trace(coeff):
    s, t = sp.symbols("s t")
    deg = ((s-t)*(s+t)**4*36*s*t*(5*s+t)*(s+5*t)).expand().coeff(s, 5).coeff(t, 4)
    assert deg == 2052 and 13*(12*deg+1) == 320125 < 5**8
    k = 31
    assert k % 5 and 32+1+2*(k-1) == 3*k
    # Multiplication matrices for adjoining one kth root of a generic value.
    u = sp.Symbol("u")
    M = sp.zeros(k)
    for i in range(k-1):
        M[i+1, i] = 1
    M[0, k-1] = u
    power = sp.eye(k)
    for i in range(k):
        assert power.trace() == (k if i == 0 else 0)
        power *= M
    assert power == u*sp.eye(k)
    assert 2*9*coeff % 5 == 2
    print("degree bound 24624, field size 390625, plane power 31, trace 4 then 2")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    adjunction()
    bound_and_trace(surface())
