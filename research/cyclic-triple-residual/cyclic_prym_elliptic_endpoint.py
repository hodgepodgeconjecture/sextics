"""Couple two moving positions by the leading elliptic point.

Check the sample over Q, then construct the full three-variable Taylor
match through order four at two primes. The cutoff is essential.
Prepared with OpenAI Codex assistance.
"""
from flint import nmod_mat, nmod_mpoly_ctx
import sympy as sp

from cyclic_prym_potential import sheets


def example():
    q = sp.Rational
    k, r, s, e = q(5, 7), -q(5, 14), q(1), -q(83, 32)
    u, z, v = sp.symbols("u z v")
    b, c = (r-s)/k, s/k
    x = c/(v*b)
    spatial = sp.cancel(v**6*(v**6 + x**6 + b**6 + k*(x*b + v*b**3) - e))
    assert sp.discriminant(spatial, v) != 0
    product = e+s*u+u**2+u**(-2)
    discriminant = product-(r+k*u)**2/4
    assert sp.discriminant(sp.cancel(u**4*product*discriminant), u) != 0
    assert (product*discriminant).subs(u, 3) != 0

    omega = []
    for idx, (y, eta, l) in enumerate(((3, 1, 2), (-3, -3, -18))):
        t = q(idx+1)
        ell = r+k*t
        m = product.subs(u, t)
        p = 4*m
        w = p-ell**2
        a = 2*(u-p)+eta**2
        h = y*(u-p)**2+l*(u-p)+ell*eta**3
        g = sp.cancel((h**2-(u-w)*a**3)/(u-p))
        base = u**3-q(2311, 392)*u**2+q(4413, 448)*u-q(127125, 25088)
        assert sp.expand(g-9**(3*idx)*base.subs(u, u/9**idx)) == 0
        assert sp.discriminant(g, u) and all(g.subs(u, i) for i in (0, p, w))
        assert sp.discriminant(h, u) and sp.gcd(a, h) == sp.gcd(a, g) == 1
        assert h.subs(u, p) and h.subs(u, w)
        # Both choices of marking in the four-lift calculation
        center = -2*z*(2*z+ell)
        quartic = sp.expand((p-2*center)*g-u*a**3)
        for test in (sp.discriminant(quartic, u),
                     sp.resultant(quartic, a*h*(u-center), u), quartic.subs(u, p)):
            assert sp.gcd(test, z*z+ell*z+m) == 1

        ratio = a/h
        ap = ratio.subs(u, p)
        aq = -ratio.subs(u, w)
        first, second = -2*ell*aq, 4*(ap+aq)
        assert first+ell*second/2 == 2/q(eta)
        speed = s+2*t-2/t**3
        omega.append(sp.Matrix([[first, t*second, second, k*first+speed*second]]))
    total = omega[0]+omega[1]
    dt = -total[:, :3]/total[0, 3]
    assert dt == sp.Matrix([[4088, -11564, -13216]])/4101
    assert total[0, 2] == -q(26432, 3477)
    for i, row in enumerate(omega):
        coef = -sp.Matrix.vstack(sp.Matrix([[-k/2, 1, 0]]), row[:, :3], dt).det()
        assert coef == (-1)**i*q(-6608, 4101)
        # dL, dM modulo dt
        assert sp.Matrix.vstack(sp.Matrix([[1, 0, 0], [0, i+1, 1]]), dt).det()
    assert -q(4, 3)*dt[0] == -q(16352, 12303)
    print("Elliptic inverse pair, surviving coefficient", -q(4, 3)*dt[0])


def replay(p, v0):
    n = 4
    ctx = nmod_mpoly_ctx.get(("R", "S", "Z"), p)
    R, S, X = ctx.gens()
    ix = (0, 0, 0)
    zero = R*0
    one = zero+1

    def f(a, b=1):
        return a*pow(b, -1, p) % p

    def low(poly, d):
        return ctx.from_dict({m: a for m, a in poly.to_dict().items() if sum(m) <= d})

    def part(poly, d):
        return ctx.from_dict({m: a for m, a in poly.to_dict().items() if sum(m) == d})

    def inv(poly):
        a = f(1, int(poly[ix]))
        term = one-poly*a
        x = one
        for _ in range(n+1):
            x = low(one+x*term, n+1)
        return x*a

    k = f(5, 7)
    r0 = f(-5, 14)
    r, s, e = R+r0, S+1, X+f(-83, 32)
    # X acts as e-e0 in base expansions.
    b = (r-s)*f(1, k)
    c = s*f(1, k)

    def residual(v):
        return b**6*(v**12+(b**6-e)*v**6+k*b**3*v**7+k*c*v**5)+c**6

    def grad(v):
        return b**6*(12*v**11+6*(b**6-e)*v**5+7*k*b**3*v**6+5*k*c*v**4)

    v = zero+v0
    assert not residual(v)[ix]
    u = f(1, int(grad(v)[ix]))
    for d in range(1, n+1):
        v -= u*part(residual(v), d)
    assert not low(residual(v), n)
    x = c*inv(v*b)
    rho = low(x**3*inv(grad(v))*v**5*b**5*f(1, k*k), n)

    def eq(data, t, index):
        # Four coefficients in powers of u-p in the polynomial identity.
        a, y, l, h = data
        t = t+index
        ell = r+k*t
        m = 4*(e+s*t+t*t+inv(t)**2)
        g2 = f(-2311, 392)*9**index
        g1 = f(4413, 448)*9**(2*index)
        g0 = f(-127125, 25088)*9**(3*index)
        return [y*y-a**3-1,
                2*y*l-3*m-g2-3*h*h*a*a-ell*ell*a**3,
                l*l+2*y*ell*h**3-3*m*m-2*g2*m-g1-3*a*h**4-3*ell*ell*a*a*h*h,
                2*l*ell*h**3-m**3-g2*m*m-g1*m-g0-h**6-3*ell*ell*a*h**4]

    origin = [[2, 3, 2, 1], [2, -3, -18, -3]]
    jac = []
    for i, data in enumerate(origin):
        vec = [zero+a for a in data]
        base = eq(vec, one, i)
        assert all(not a[ix] for a in base)
        cols = []
        for j in range(4):
            vec[j] += R
            a = eq(vec, one, i)
            vec[j] -= R
            cols.append([int((u-v)[(1, 0, 0)]) for u, v in zip(a, base)])
        jac.append(nmod_mat(cols, p).transpose().inv().tolist())

    def height(points):
        (a, y, _, _), (b, v, _, _) = points
        d = (b-a)*inv(v-y)
        u0 = low(1-(a+b)*d*d, n+1)
        return low(6*u0*d*inv(u0+y*d**3-a*d*d), n+1)

    def outputs(W, dmax):
        points = [[zero+a for a in data] for data in origin]
        t, z = one, zero
        for d in range(1, dmax+1):
            # z = -6 x/y at the sum, dz/dH = 1 + O(z^6).
            t += part(W.derivative(2).compose(R, S, z), d)
            for i in range(2):
                raw = [part(a, d) for a in eq(points[i], t, i)]
                step = [sum(int(y)*v for y, v in zip(row, raw)) for row in jac[i]]
                points[i] = [a-b for a, b in zip(points[i], step)]
            z = height(points)
        w = low((W.derivative(0)+f(k, 2)*W.derivative(1)).compose(R, S, z), dmax)
        tr, ts, td = [t.derivative(i) for i in range(3)]
        A = -w.derivative(0)
        B = w.derivative(2)
        for i, (a, y, l, h) in enumerate(points):
            pos = t+i
            ell = r+k*pos
            aq = h**2-a*ell**2
            bq = y*ell**4-l*ell**2+ell*h**3
            Y = 2*inv(h)
            V = low(4*(inv(ell*h)-aq*inv(bq)), dmax)
            A -= Y*tr
            B += Y*td-V*(tr+f(k, 2)*ts+f(1, 2)*r*td)
            if dmax == n+1:
                assert all(not low(a, dmax) for a in eq(points[i], t, i))
        assert not low(B, dmax-1)
        return low(A, dmax-1), z, t, w

    # W is in R,S,z with X denoting the elliptic coordinate.
    W = X+(R+S)*X+3*R

    def integrate(a):
        return ctx.from_dict({(i+1, j, l): int(v)*f(1, i+1) % p
                              for (i, j, l), v in a.to_dict().items()})

    for d in range(n+1):
        A, z, t, w = outputs(W, d+1)
        defect = part(A-rho, d)
        assert low(A-rho, d) == defect
        z1 = part(z, 1)
        dz = int(z1[(0, 0, 1)])
        left = X-(z1-dz*X)
        # Integrate along the two constant directions, then invert z1.
        dS = f(k, 2)*R
        dX = f(r0, 2)*R
        corr = integrate(integrate(defect).compose(R, S+dS, X+dX))
        corr = corr.compose(R, S-dS, X-dX)
        assert (corr.derivative(0)+f(k, 2)*corr.derivative(1)
                + f(r0, 2)*corr.derivative(2)).derivative(0) == defect
        W += corr.compose(R, S, left*f(1, dz))

    A, z, t, w = outputs(W, n+1)
    assert not low(A-rho, n) and len(rho.to_dict()) == 35
    assert t[(1, 0, 0)] == t[(0, 1, 0)] == 1 and w[ix] == 3
    print(p, "Matched coefficients", len(rho.to_dict()), "constant", A[ix])


if __name__ == "__main__":
    sheets()
    example()
    replay(1009, 235)
    replay(1013, 847)
