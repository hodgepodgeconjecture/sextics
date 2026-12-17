"""One moving plane curve and a second-order evolution for its coefficients.

Python 3.10+ and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""
from functools import lru_cache

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly


n = 17


def pivots(M):
    U, rank = M.rref()
    return [next(j for j, v in enumerate(row) if v) for row in U.tolist()[:rank]]


def sub(M, rows, cols):
    return nmod_mat([[M[i, j] for j in cols] for i in rows], M.modulus())


def test(p, seed):
    ctx = nmod_mpoly_ctx.get(("u", "x", "e", "f"), p, "deglex")
    u, x, e, f = ctx.gens()
    zero = ctx.constant(0)

    def inv(i):
        return pow(int(i), -1, p)

    def trunc(g):
        return ctx.from_dict({t: int(c) for t, c in g.terms() if t[2]+t[3] <= 2})

    def val(g):
        return g.subs({"e": 0, "f": 0})

    def grad(g):
        return [val(g.derivative(i)) for i in range(4)]

    def recip(g):
        b = inv(g[0, 0, 0, 0])
        v = 1-b*g
        r = b*trunc(1+v+v*v)
        assert trunc(g*r) == 1
        return r

    # Second jets at z=8, a=1. The initial H coefficients are affine in e,f.
    z, a = 8+e, 1+f
    k = 5*inv(7) % p
    w = z*z-4
    D = w-4*k*k*a
    d = recip(D)
    m = trunc(k*x+a*k*k*w*d)
    b = trunc(k+2*a*k*k*(w+2*k)*x*d)
    c = trunc(k*k*(1+a*(w+4*k))*x*x*d)
    I = trunc(m*m+3*z*b*u)
    J = trunc(2*m**3+9*z*m*b*u+27*z*z*(u**6+x**6+1+c*u*u))
    Q = trunc(a**4*(1+4*a)**5*D**3*recip(27*z*z))
    P = trunc(4*I**3-J**2)
    S = trunc((12*I**2-6*m*J)*(3*z*u**3))

    @lru_cache(None)
    def mons(t, low=0):
        return [u**i*x**(j-i) for j in range(low, t+1) for i in range(j+1)]

    def combine(coeff, basis):
        return sum((int(i)*g for i, g in zip(coeff, basis)), zero)

    state = seed

    def choose():
        nonlocal state
        state = state*48271 % 2147483647
        return state % p

    chart = mons(n-3)+[J*g for g in mons(n-6, n-8)]
    H = trunc(sum(((choose()+choose()*e+choose()*f)*g for g in chart), zero))
    assert len(chart) == 153
    P0, H0 = val(P), val(H)
    gP, gH = grad(P), grad(H)

    def univariate(g):
        assert all(t[0] == t[2] == t[3] == 0 for t in g.to_dict())
        return nmod_poly([int(g[0, i, 0, 0]) for i in range(g.degrees()[1]+1)], p)

    def top(g, m):
        return nmod_poly([int(g[i, m-i, 0, 0]) for i in range(m+1)], p)

    def simple(g, degree):
        assert g.degree() == degree and g.gcd(g.derivative()) == 1

    slope = nmod_poly([1, 0, 0, 0, 0, 0, 1], p)
    leading = top(H0, n)
    simple(leading, n)
    assert leading % slope == 0 and top(val(I), 2).gcd(slope) == 1
    # A simple discriminant for projection to x and 168 finite crossings.
    simple(univariate(H0.resultant(gH[0], 0)), n*(n-1))
    simple(univariate(H0.resultant(P0, 0)), 12*n-36)

    vol = mons(n-2)+[(x**6+u**6)*g for g in mons(n-7, n-7)]
    assert len(vol) == 147

    def fields():
        for i in range(4):
            for g in mons(n) if i < 2 else vol:
                v = [zero]*4
                v[i] = g
                yield v
        for g in mons(n, n):
            yield [u*g, x*g, zero, zero]

    basis = list(fields())

    def dot(v, g):
        return sum((t*h for t, h in zip(v, g)), zero)

    def remainders(v, w):
        return {(j, t): int(c) for j, h in enumerate([v % P0, w % H0])
                for t, c in h.terms()}

    def system(v):
        return remainders(dot(v, gP), dot(v, gH))

    data = [system(v) for v in basis]
    keys = sorted(set().union(*(r.keys() for r in data)))
    M = nmod_mat([[row.get(j, 0) for j in keys] for row in data], p)
    eq = pivots(M)
    ix = pivots(sub(M, range(len(basis)), eq).transpose())
    free = [i for i in range(len(basis)) if i not in ix]
    assert len(ix) == len(eq) == 646 and len(free) == 8
    minor = sub(M, ix, eq)
    solve = minor.inv()

    def project(rows):
        return nmod_mat([[r.get(keys[j], 0) for j in eq] for r in rows], p)*solve

    def vec(row):
        return [combine(row, [basis[j][i] for j in ix]) for i in range(4)]

    def field(F, G, shift=0):
        v = [shift*t for t in basis[free[0]]]
        c = remainders(F-dot(v, gP), G-dot(v, gH))
        out = [g+h for g, h in zip(v, vec(project([c]).entries()))]
        assert not remainders(F-dot(out, gP), G-dot(out, gH))
        return out

    # Check all 31 right sides by substitution into the two congruences.
    target = [12*val(I)**2*g for g in mons(3)]+[-2*val(J)*g for g in mons(5)]
    answers = project([remainders(t*H0, zero) for t in target])
    lifts = []
    for row, t in zip(answers.tolist(), target):
        v = vec(row)
        assert not remainders(dot(v, gP)-t*H0, dot(v, gH))
        lifts.append(v)

    def zcoords(g):
        # Degree < n-1 and the first n-6 coefficients of degree n-1.
        return [int(g[i, j-i, 0, 0]) for j in range(n-1) for i in range(j+1)]+[
            int(g[i, n-1-i, 0, 0]) for i in range(n-6)]

    collect = nmod_mat([zcoords(basis[i][2]) for i in ix], p)

    def motion(V):
        rows = [remainders(zero, -V[2]*val(t)) for t in chart]
        mat = project(rows)*collect
        use = pivots(mat.transpose())
        assert len(use) == len(vol)
        return use, sub(mat, use, range(len(vol)))

    # First free direction alone, then the label Ru^3 with no free input.
    _, M0 = motion(field(zero, zero, 1))
    V = field(val(S)*H0, zero)
    use, M1 = motion(V)
    dets = tuple(int(g.det()) for g in (minor, M0, M1))
    assert dets == {1009: (726, 620, 671), 1013: (950, 88, 65)}[p]
    print(p, "minors of sizes 646, 147, 147", dets, flush=True)
    K = (dot(V, gP)-val(S)*H0)//P0
    L = dot(V, gH)//H0
    assert gP[0] and V[2] and H0.gcd(P0) == 1
    assert dot(V, gP) == val(S)*H0+P0*K and dot(V, gH) == H0*L

    # Compute the two differentiated fields using both full gradients.
    def velocity(i, level):
        F = grad(S*level)[i]+K*gP[i]-dot(V, grad(P.derivative(i)))
        G = L*gH[i]-dot(V, grad(level.derivative(i)))
        return field(F, G)

    def defect(level):
        vz = velocity(2, level)
        va = velocity(3, level)
        div = V[0].derivative(0)+V[1].derivative(1)+vz[2]+va[3]
        logQ = dot(V, grad(Q))*inv(Q[0, 0, 0, 0])
        err = div-L-inv(6)*(K+logQ)
        assert err.total_degree() <= n-1 and top(err, n-1) % slope == 0
        return err, div, logQ

    E, _, _ = defect(H)
    sol = -nmod_mat([zcoords(E)], p)*M1.inv()
    second = combine(sol.entries(), [val(chart[i]) for i in use])
    level = H+inv(2)*e**2*second
    E, div, logQ = defect(level)
    assert E == zero
    # Check the original quotient rule after clearing the moving H^2.
    raw = (dot(V, gP)+P0*logQ-6*P0*div)*H0+6*P0*dot(V, gH)
    assert raw == val(S)*H0**2
    # Direct sum of the actual moving residues. Multiply by Z^2 theta.
    def fiber(h):
        a0 = h.subs({"x": 1})
        return nmod_poly([int(a0[i, 0, 0, 0]) for i in range(a0.degrees()[0]+1)], p)

    h = fiber(H0)
    simple(h, n)
    assert fiber(gH[2]).gcd(h) == 1
    v = fiber(2*val(I)*dot(V, grad(J))-3*val(J)*dot(V, grad(I)))
    unit, ip, _ = fiber(P0).xgcd(h)
    assert unit == 1
    # Sum over H(t)=0 with denominator H'(t) by interpolation.
    w0 = nmod_poly([0, 1], p)
    factor = -8*inv(3)*inv(h[n])
    moments = [int((w0**j*v*ip % h)[n-1])*factor % p for j in range(3)]
    assert moments == [0, 0, inv(9)]
    print(p, "normalized sums", moments)
    print(p, "all pairs, second derivatives and cleared divergence OK", flush=True)
    # Supply the checked fields for the independent expansion at infinity.
    return H0, P0, val(I), val(J), grad(I), grad(J), lifts, V


if __name__ == "__main__":
    for prime in (1009, 1013):
        test(prime, 1234)
