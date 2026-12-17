"""Polynomial coefficient basis and moving sections of the rank-seven system.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
import sympy as s
from flint import nmod_mat, nmod_poly
from sympy.polys.rings import ring

prime = 1009
R, v, a, b, c = s.symbols("R v a b c")
l, m, d, o = -a, 1+2*b*v+c*v**2, 2*(1+b*v), 1-v**6
Q = l*R**3+m*R**2+d*R+o
I, J = m*m-3*l*d, 2*m**3-9*l*m*d+27*l*l*o
p = s.discriminant(Q, R)
E = lambda H: R*H.diff(R)+v*H.diff(v)/2
trivial = [v**i*Q.diff(R) for i in range(3)]
trivial += [2*R*Q.diff(R)-3*Q, Q.diff(v), 2*v*Q.diff(v)-3*Q, 2*v*(E(Q)-3*Q)]
extra = [(R+3)*R**2, (R+3)*v**4]
basis = [Q, -R**3, 2*v*R*(1+R), R**2*v**2, v*R**2, R*v**3, R*v**4]
u = nmod_poly([0, 1], prime)


def mons(n):
    return [(i, j) for i in range(n//2+1) for j in range(n-2*i+1)]


def matrix(polys, n):
    slots = mons(n)
    rows = []
    for h in polys:
        f = s.Poly(h, R, v)
        assert set(f.monoms()) <= set(slots)
        rows.append([f.coeff_monomial(slot) for slot in slots])
    return s.Matrix(rows)


def mod(M):
    return nmod_mat([[int(x) % prime for x in row] for row in M.tolist()], prime)


def variable(h):
    return nmod_poly([int(z) % prime for z in reversed(s.Poly(h, v).all_coeffs())],
                     prime)


def cyclic():
    # Differentiate along b with a and c-b^2 fixed.
    S, B, V = ring("B,V", s.GF(prime))
    P = S.from_expr(p.subs({a: 8, c: b**2-22}).subs({b: s.Symbol("B"),
                                                    v: s.Symbol("V")}))

    def at(h):
        f = h.evaluate(0, 5)
        return nmod_poly([int(f.get((i,), 0)) for i in range(f.degree()+1)], prime)

    h, f = S.one, at(P)
    assert f.degree() == 12 and f.gcd(f.derivative()) == 1
    cols = [6*(u**i).derivative()*f-31*u**i*f.derivative() for i in range(63)]
    cols.append(f**6)
    for i in range(1, 7):
        h = 6*h.diff(B)*P-(6*i-5)*h*P.diff(B)
        cols.append(at(h)*f**(6-i))
    assert nmod_mat([[int(g[i]) for i in range(73)] for g in cols], prime).rank() == 70
    print("Seven independent classes on the b line OK")


def slots():
    # The binary cubic identities behind the order-two reduction.
    z = s.symbols("z0:4")
    D = s.discriminant(sum(x*R**i for i, x in enumerate(z)), R)
    first = [-D.diff(x) for x in z]
    second = [[7*D.diff(x)*D.diff(y)-6*D*D.diff(x, y) for y in z] for x in z]
    entry = [second[min(i, 3)][max(0, i-3)] for i in range(7)]
    assert all((second[i][j]-entry[i+j]).expand() == 0
               for i in range(4) for j in range(4))
    for i in range(5):
        target = -6*D*i*first[i-1] if i else 0
        assert (sum(j*z[j]*entry[i+j-1] for j in range(1, 4))-target).expand() == 0
    for j, Pj in zip((0, 2), extra):
        S = R**(3-j)*v**(2*j+1)
        assert (Pj*(Q.diff(b)+2*b*Q.diff(c))+2*S*(E(Q)-3*Q)).expand() == 0
    M = matrix(trivial+extra+basis, 6)
    assert s.factor(M.det(method="domain-ge")) == 248832*b**2*(b**2-c)
    at = {a: 8, b: 5, c: 3}
    f = variable(p.subs(at))
    qr = Q.subs(at)
    h = s.Symbol("h")
    cols = [6*(u**i).derivative()*f-u**i*f.derivative() for i in range(3)]
    for g in extra+basis:
        dd = s.discriminant(qr+h*g.subs(at), R).diff(h).subs(h, 0)
        cols.append(variable(dd))
    cols.append(variable((I*(2*I*J.diff(v)-3*I.diff(v)*J)).subs(at)))
    det = nmod_mat([[int(g[i]) for i in range(13)] for g in cols], prime).det()
    assert det
    generators = [R**i*v**j*h for h, w in [(qr, 6), (qr.diff(R), 8), (qr.diff(v), 7)]
                  for i, j in mons(w)]
    assert mod(matrix(generators, 12)).rank() == 49
    print("Binary cubic, coefficient determinant, proper minor", det, "and rank 49 OK")
    return M


def points(M):
    at = {a: 651, b: 5, c: 3}
    inv = mod(M.subs(at)).inv()
    shape = a, b, c

    def val(g):
        return variable(g.subs(at))

    F, U, V = map(val, (p, I, J))
    H = 4*U**3-V**2
    assert F.degree() == 12 and F.gcd(F.derivative()) == 1
    assert H == 27*651**2*F
    marks = [(-3, t) for t in (941, 894, 760, 719, 512, 210)]+[(-1, 981)]
    groups = []
    for r, t in marks:
        G = Q.subs(R, r)
        assert val(G)(t) == 0 and val(G).derivative()(t) and F(t)
        cols = []
        for j in shape:
            dt = -val(G.diff(j))(t)/val(G).derivative()(t)
            dU = val(I.diff(j))+U.derivative()*dt
            dV = val(J.diff(j))+V.derivative()*dt
            dF = val(p.diff(j))+F.derivative()*dt
            lam = (12*U(t)**2*dU(t)-2*V(t)*dV(t))/H(t)
            rho = (3*V(t)*dU(t)-2*U(t)*dV(t))/H(t)
            A, r1 = divmod(dU-lam*U/3+rho*V/3, u-t)
            B, r2 = divmod(dV-lam*V/2+2*rho*U**2, u-t)
            assert not r1 and not r2
            A -= rho*V.derivative()/18
            B -= rho*U*U.derivative()/2
            assert A.degree() <= 4 and B.degree() <= 6
            direct, rem = divmod(dF-dF(t)*F/F(t), u-t)
            assert not rem
            assert (12*U**2*A-2*V*B
                    == 27*651**2*direct-rho*U*(2*U*V.derivative()-3*U.derivative()*V)/3)
            terms = [(B-3*val(m)*A)/(27*651**2), A/(3*651), 0*u, 0*u]
            row = nmod_mat([[int(terms[i][j]) for i, j in mons(6)]], prime)*inv
            cols.append([int(row[0, i]) for i in range(9, 16)])
        groups.append(cols)
    assert [nmod_mat(sum(groups[:i], []), prime).rank() for i in (1, 2, 3)] == [3, 6, 7]
    rows = []
    for M0 in groups:
        for j in range(3):
            rows.append([0 if k == j else (1 if (k-j) % 3 == 1 else -1)*M0[3-j-k][i]
                         for k in range(3) for i in range(7)])
    assert int(nmod_mat(rows, prime).det()) == 542
    print("Moving terms at seven sections, first three ranks 3, 6, 7 and determinant 542 OK")


if __name__ == "__main__":
    cyclic()
    points(slots())
