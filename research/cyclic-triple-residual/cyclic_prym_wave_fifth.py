"""Fifth-power graph in the tangent coordinates, over the prime field.

Run with Python 3.10+ and python-flint 0.9. The checks are at z=8, a=1,
tau=1. They do not establish algebraicity of a closed weight or compact
extension. Prepared with OpenAI Codex assistance.
"""

from flint import nmod, nmod_mat, nmod_mpoly_ctx, nmod_poly

P = 1009
U = nmod_mpoly_ctx.get(("l", "r", "e"), P)
L, RHO, EPS = U.gens()
T0 = nmod_poly([0, 1], P)
Z, A0, K = nmod(8, P), nmod(1, P), nmod(5, P)/7
W = Z**2-4
D = W-4*A0*K**2
A = A0*K**2*W/D
B = 2*A0*K**2*(W+2*K)/D
C = K**2*(1+A0*(W+4*K))/D
DET = K*K-A*B
Q = 1+L**5
T = (L-RHO)*(2*int(K)+int(B)*(L+RHO))
assert B and DET and D and Z and A0 and 1+4*A0


def grid(i, j):
    return [(r, s) for r in range(i+1) for s in range(j+1)]


def graph(dz, da):
    """F, its directional derivative, derivative of T and of log Q_spatial."""
    dw = 2*Z*dz
    dd = dw-4*da*K*K
    dA = (da*K*K*W+A0*K*K*dw-A*dd)/D
    dB = (2*da*K*K*(W+2*K)+2*A0*K*K*dw-B*dd)/D
    dC = (K*K*(da*(W+4*K)+A0*dw)-C*dd)/D
    dlog = (4*da/A0+20*da/(1+4*A0)+3*dd/D-2*dz/Z)

    def jet(x, dx):
        return int(x)+int(dx)*EPS

    aa, bb, cc = jet(A, dA), jet(B, dB), jet(C, dC)
    d = int(K)**2-aa*bb
    x = -2*aa-int(K)*(L+RHO)
    y = -2*d*L*RHO*jet(1/(3*Z), -dz/(3*Z**2))
    r = 2*int(K)+bb*(L+RHO)
    m, t = -d*(L+RHO), d*(L-RHO)
    J = ((3*m*t*t-m**3)*r**3
         + 27*jet(Z, dz)**2*(x**6+y**6+r**6+cc*x*x*y*y*r*r))
    F = Q*J-2*(1-L**5)*t**3*r**3

    def part(f, order):
        return U.from_dict({(i, j, 0): v for (i, j, k), v in f.to_dict().items()
                            if k == order})

    assert part(int(K)*x+aa*r-m, 0) == 0
    assert part(m+L*(int(K)*r+bb*x)-t, 0) == 0
    assert part(t*t-m*m-3*jet(Z, dz)*(int(K)*r+bb*x)*y, 0) == 0
    return part(F, 0), part(F, 1), part((L-RHO)*r, 1), int(dlog)


def restrict(f, argument):
    return sum(int(c)*T0**i*argument**j for (i, j, _), c in f.to_dict().items())


def discriminant(F):
    """Interpolate the binary sextic discriminant of degree at most 110."""
    assert F.degrees() == (11, 6, 0)
    coeff = F.to_dict()
    rows = [nmod_poly([int(coeff.get((i, j, 0), 0)) for i in range(12)], P)
            for j in range(7)]
    product, disc = T0**0, 0*T0
    for x in range(P):
        f = nmod_poly([int(g(x)) for g in rows], P)
        if f.degree() < 6:
            continue
        value = -f.resultant(f.derivative())/f[6]
        disc += product*((value-disc(x))/product(x))
        product *= T0-x
        if product.degree() == 111:
            break
    q = 1+T0**5
    h, rem = divmod(disc, q**4)
    assert product.degree() == 111 and disc.degree() == 110
    assert not rem and h.gcd(h.derivative()) == T0**0 and h.gcd(q) == T0**0
    assert disc[110] == 130 and disc[0] == 648
    r = -T0-2*K/B
    assert q.gcd(T0-r) == T0**0
    for arg in (T0, r):
        assert restrict(F, arg) % q == 0*T0
        assert q.gcd(restrict(F.derivative(0), arg)) == T0**0
    s = (2*K*T0+B*T0**2)/(3*Z)
    assert restrict(F, r) == 27*Z**2*(2*DET/B)**6*q*(1+s**6)
    assert q.gcd(s**6+1) == T0**0
    print("Discriminant degree, leading, constant, residual degree",
          disc.degree(), disc[110], disc[0], h.degree())


def columns(box, terms):
    """Each term gives the products of one polynomial by one grid."""
    M = nmod_mat(len(box), sum(len(g) for g, _ in terms), P)
    index = {mon: i for i, mon in enumerate(box)}
    col = 0
    for g, f in terms:
        coeff = f.to_dict()
        for i, j in g:
            for (a, b, k), v in coeff.items():
                assert not k
                M[index[i+a, j+b], col] = int(v)
            col += 1
    return M


def stack(*mats):
    return nmod_mat([row for m in mats for row in m.tolist()], P)


def rows(m, i, j):
    return nmod_mat(m.tolist()[i:j], P)


def basis(mat):
    ker, d = mat.nullspace()
    return nmod_mat([row[:d] for row in ker.tolist()], P)


KB = [(grid(14, 5), 1+0*L)]
VB = [(grid(9, 4), Q), (grid(4, 0), T**2)]
RB = [(grid(9, 6), Q), (grid(4, 2), T**2)]
WB = [(grid(4, 4), Q), (grid(4, 2), T)]
GROUPS = [KB, VB, VB, RB, WB]


def tangent(F, Fz, Fa):
    multipliers = [-F, Fz, Fa, F.derivative(1), L*Q*F.derivative(0)]
    terms = [(g, f*h) for group, h in zip(GROUPS, multipliers) for g, f in group]
    assert [sum(len(g) for g, f in group) for group in GROUPS] == [90, 55, 55, 85, 40]
    M = columns(grid(25, 11), terms)
    assert M.ncols() == 325 and M.rank() == 261
    return M


def evaluation():
    E = nmod_mat(9, 325, P)
    for j, (i, v) in enumerate(grid(4, 4)):
        f = (T0-K/B)**i*(-T0-K/B)**v
        for r, c in enumerate(f):
            E[r, 285+j] = c
    odd = nmod_mat(E.tolist()[1::2], P)
    s = (B*T0**2-K*K/B)/(3*Z)
    target = -nmod(1152, P)/5*DET**5/B**4*(B*T0)*s**3
    assert [int(target[j]) for j in (1, 3, 5, 7)] == [425, 11, 816, 823]
    assert -5*B**4*2*target == (20736*DET**5*B/9)*T0*s**3
    print("Odd slope entries", *(target[j] for j in (1, 3, 5, 7)))
    return E, odd


def defects(ker, Tz, Ta, log_z, log_a):
    """Compute all zero-order terms with the input coordinates fixed."""
    polynomials = []
    for index, group in enumerate(GROUPS):
        for g, f in group:
            for i, j in g:
                mon = L**i*RHO**j
                h = mon*f
                if index == 0:
                    out = -6*h
                elif index in (1, 2):
                    df = 0 if f == Q else 2*T*(Tz if index == 1 else Ta)
                    out = 6*mon*df-(log_z if index == 1 else log_a)*h
                elif index == 3:
                    out = 6*h.derivative(1)
                else:
                    out = 6*(L*Q*h).derivative(0)-(5*Q+4*L*Q.derivative(0))*h
                polynomials.append(([(0, 0)], out))
    box = grid(14, 5)
    defect = columns(box, polynomials)*ker
    space = columns(box, VB)
    assert space.rank() == 55
    assert stack(space.transpose(), defect.transpose()).rank() == 55
    print("All", ker.ncols(), "defects in dimension", space.rank())


def pencil(kernel):
    """V_z=u, V_a=A u+b c. Select 56 columns spanning the pairs."""
    v, w = rows(kernel, 90, 145), rows(kernel, 145, 200)
    assert v.rank() == w.rank() == 55
    joint = stack(v, w)
    reduced, d = joint.rref()
    assert d == 56

    def first(row):
        return next(j for j, x in enumerate(row) if x)

    pivots = [first(row) for row in reduced.tolist()[:d]]
    chosen = nmod_mat([[r[j] for j in pivots] for r in joint.tolist()], P)
    x, y = rows(chosen, 0, 55), rows(chosen, 55, 110)
    missing, = set(range(d))-{first(r) for r in x.rref()[0].tolist()}
    pick = nmod_mat([[int(i == missing) for i in range(d)]], P)
    image = (y*stack(x, pick).inv()).tolist()
    a = nmod_mat([r[:55] for r in image], P)
    b = nmod_mat([[r[55]] for r in image], P)
    seq = []
    for _ in range(55):
        seq.append(b.transpose())
        b = a*b
    m = stack(*seq)
    assert m.rank() == 55
    print("Both leading projections and cyclic span", v.rank(), w.rank(), m.rank())


def main():
    F, Fz, Tz, log_z = graph(1, 0)
    check, Fa, Ta, log_a = graph(0, 1)
    assert F == check
    discriminant(F)
    M = tangent(F, Fz, Fa)
    all_terms, odd = evaluation()
    ker = basis(M)
    assert (all_terms*ker).rank() == 9 and (odd*ker).rank() == 4
    fixed = stack(M, odd)
    assert fixed.rank() == 265
    print("Tangency ranks before and after slope constraints", M.rank(), fixed.rank())
    defects(ker, Tz, Ta, log_z, log_a)
    pencil(basis(fixed))


if __name__ == "__main__":
    main()
