"""Point and line transform, and the two critical schemes of the surface.

Prepared with OpenAI Codex assistance. See cyclic-prym-flag.md for the
geometric arguments and the restricted scope of the obstruction.
"""
from itertools import product

from flint import nmod_mat
import sympy as sp


def identities():
    r, s, e, k, t, U, V = sp.symbols("r s e k t U V")
    x = r-2*s/k
    y = 2*s/k
    z = 2*e-2*s**2/k**2
    d = U-s/k
    ell = r+k*t
    m = e+s*t+t**2+t**(-2)
    q = 4*m-ell**2
    energy = e+r*d+d**2
    delta = energy+k*t*U+t**2+t**(-2)
    assert sp.expand(2*(energy-U**2)-z-x*(2*U-y)) == 0
    assert sp.expand(delta-m-ell*d-d**2) == 0
    assert sp.expand(4*m-4*delta+4*d*(ell+d)) == 0
    assert sp.expand(q-4*delta+(ell+2*d)**2) == 0

    # Surface derivatives at fixed U,V in the X,Y coordinates
    X, Y = sp.symbols("X Y")
    sub = {r: X+Y, s: k*Y/2, e: V-(X+Y)*(U-Y/2)-(U-Y/2)**2}
    a0, a1 = sp.symbols("a0 a1")
    pull = lambda h: h.subs(sub, simultaneous=True)
    C = lambda h: h.diff(r)+k*h.diff(s)/2+r*h.diff(e)/2
    # A polynomial with independent first and second jets at general points
    f = sum(sp.Symbol("c%d%d%d" % (i, j, l))*r**i*s**j*e**l
            for i, j, l in product(range(3), repeat=3) if i+j+l <= 2)
    assert sp.expand(pull(C(f))-pull(f).diff(Y)) == 0
    assert sp.expand(pull(f.diff(r)-d*f.diff(e))-pull(f).diff(X)) == 0
    # Divide the two-form identity by its common fractional power.
    lhs = pull(C(f.diff(r))+f.diff(e)/3)
    rhs = pull(C(f)).diff(X)+pull(d)*pull(f.diff(e)).diff(Y)-pull(f.diff(e))/6
    assert sp.expand(lhs-rhs) == 0
    # Test a general first derivative for the moving endpoint.
    dt = sp.Matrix([pull(f).diff(X), pull(f).diff(Y)])
    jac = a0+ell*a1/2
    A = -jac*f.diff(r)
    B = jac*f.diff(e)-a1*C(f)
    alpha = sp.Matrix([-pull(d)*a1, pull(jac)])
    assert sp.expand(pull(A+d*B)-sp.Matrix.hstack(alpha, dt).det()) == 0
    # At a stationary flag the spatial functions agree, including gradients.
    fixed = energy+k*t*U+t**2+t**(-2)
    assert sp.expand(fixed-m-d*(ell+d)) == 0
    assert sp.expand(fixed-q/4-(d+ell/2)**2) == 0
    print("Incidence, divergence, translated weights and critical values")


def finite_algebra(equations, variables, p):
    # The three leading forms are a regular sequence of top quotient
    # degree 12. One extra degree suffices for multiplication.
    def exponents(n):
        return [(i, j, l) for i in range(n+1)
                for j in range(n-i+1) for l in range(n-i-j+1)]

    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    mons = sorted(exponents(13), key=lambda a: (sum(a), a), reverse=True)
    index = {u: i for i, u in enumerate(mons)}
    rows = []
    for equation in equations:
        poly = sp.Poly(equation, *variables)
        for u in exponents(13-poly.total_degree()):
            row = [0]*len(mons)
            for v, c in poly.terms():
                row[index[add(u, v)]] = int(c) % p
            rows.append(row)
    m, rk = nmod_mat(rows, p).rref()
    pivots = {}
    for row in m.tolist()[:rk]:
        j = next(i for i, c in enumerate(row) if c)
        pivots[j] = row
    basis = [i for i in range(len(mons)) if i not in pivots]
    assert max(sum(mons[i]) for i in basis) == 12
    n = len(basis)
    normal = {}
    for i, row in pivots.items():
        normal[i] = [(-int(row[j])) % p for j in basis]
    for i in basis:
        normal[i] = [int(i == j) for j in basis]
    matrices = []
    for j in range(3):
        shift = tuple(int(i == j) for i in range(3))
        indices = [index[add(mons[i], shift)] for i in basis]
        matrices.append(nmod_mat([normal[i] for i in indices], p))
    for a in matrices:
        for b in matrices:
            assert a*b == b*a
    identity = matrices[0]**0
    powers = [[a**i for i in range(7)] for a in matrices]

    def evaluate(poly):
        val = nmod_mat(n, n, p)
        for mon, c in sp.Poly(poly, *variables).terms():
            term = identity
            for j, degree in enumerate(mon):
                if degree:
                    term = term * powers[j][degree]
            val += term*(int(c) % p)
        return val

    for h in equations:
        assert evaluate(h) == nmod_mat(n, n, p)
    # Invertibility of the Jacobian as a matrix of multiplication maps
    block = nmod_mat(3*n, 3*n, p)
    for i, h in enumerate(equations):
        for j, x in enumerate(variables):
            mat = evaluate(h.diff(x))
            for a, row in enumerate(mat.tolist()):
                for b, c in enumerate(row):
                    block[n*i+a, n*j+b] = c
    assert block.rank() == 3*n
    return n, evaluate


def critical(p):
    v, x, b = sp.symbols("v x b")
    c = v*x*b
    e = 7*(v**6+x**6+b**6)+5*(x*b+v*b**3)
    energy = e+5*(b+c)*(1-c)+7*(1-c)**2
    variables = (v, x, b)
    n, evaluate = finite_algebra([energy.diff(i) for i in variables], variables, p)
    assert n == 125 and evaluate(c-1).rank() == n
    torus = [c-1, v*e.diff(v)-b*e.diff(b), x*e.diff(x)-b*e.diff(b)]
    m, _ = finite_algebra(torus, variables, p)
    assert m == 108
    print(p, "Etale critical schemes", n, m, "disjoint")


if __name__ == "__main__":
    identities()
    for prime in (1009, 1013):
        critical(prime)
