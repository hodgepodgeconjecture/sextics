"""A simultaneous tangency, trace and closedness calculation on a plane cubic.

Use Python 3.10+ with python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from flint import nmod, nmod_mat, nmod_poly

from cyclic_prym_wave_reciprocal import inverse


def indices(d):
    return [(i, j) for j in range(3) for i in range(d-j+1)]


def check(prime, x0, Z0, N0):
    def f(x):
        return nmod(x, prime)

    def poly(x):
        return x if isinstance(x, nmod_poly) else nmod_poly([x], prime)

    u = nmod_poly([0, 1], prime)
    F = 1-u**3

    class Cubic:
        """a(P)+b(P)y+c(P)y^2, where y^3 = 1-P^3."""

        def __init__(self, a=0, b=0, c=0):
            self.v = poly(a), poly(b), poly(c)

        def __getitem__(self, key):
            i, j = key
            return self.v[j][i]

        def __add__(self, t):
            if isinstance(t, Jet):
                return NotImplemented
            if not isinstance(t, Cubic):
                t = Cubic(t)
            return Cubic(*(a+b for a, b in zip(self.v, t.v)))

        __radd__ = __add__

        def __neg__(self):
            return Cubic(*[-a for a in self.v])

        def __sub__(self, t):
            return self+(-t)

        def __rsub__(self, t):
            return (-self)+t

        def __mul__(self, t):
            if isinstance(t, Jet):
                return NotImplemented
            if not isinstance(t, Cubic):
                return Cubic(*(a*t for a in self.v))
            a, b, c = self.v
            d, e, g = t.v
            return Cubic(a*d+(b*g+c*e)*F, a*e+b*d+c*g*F, a*g+b*e+c*d)

        __rmul__ = __mul__

        def __pow__(self, n):
            if n == 0:
                return Cubic(1)
            if n % 2:
                return self*(self**(n-1))
            r = self**(n//2)
            return r*r

        def __truediv__(self, t):
            return self*(f(1)/t)

        def der(self):
            a, b, c = self.v
            return Cubic(F*b.derivative()-b*u**2, F*c.derivative()-2*c*u**2,
                         a.derivative())

        def evaluate(self, y):
            a, b, c = self.v
            return a+b*y+c*y**2

    class Jet:
        """Two-variable jets. Store actual derivatives through order two."""

        def __init__(self, v, x=0, z=0, xx=0, xz=0, zz=0):
            self.terms = v, x, z, xx, xz, zz
            self.v = v

        def __add__(self, t):
            if not isinstance(t, Jet):
                t = Jet(t)
            return Jet(*(a+b for a, b in zip(self.terms, t.terms)))

        __radd__ = __add__

        def __neg__(self):
            return Jet(*[-a for a in self.terms])

        def __sub__(self, t):
            return self+(-t)

        def __rsub__(self, t):
            return (-self)+t

        def __mul__(self, t):
            if not isinstance(t, Jet):
                return Jet(*(a*t for a in self.terms))
            a, x, z, xx, xz, zz = self.terms
            b, X, Z, XX, XZ, ZZ = t.terms
            return Jet(a*b, x*b+a*X, z*b+a*Z, xx*b+2*x*X+a*XX,
                       xz*b+x*Z+z*X+a*XZ, zz*b+2*z*Z+a*ZZ)

        __rmul__ = __mul__

        def __pow__(self, n):
            if n == 0:
                return Jet(f(1))
            if n == 1:
                return self
            a, x, z, xx, xz, zz = self.terms
            b, c = n*a**(n-1), n*(n-1)*a**(n-2)
            return Jet(a**n, b*x, b*z, b*xx+c*x*x, b*xz+c*x*z, b*zz+c*z*z)

        def __truediv__(self, t):
            return self*(t**(-1) if isinstance(t, Jet) else f(1)/t)

        def __rtruediv__(self, t):
            return (self**(-1))*t

        def grad(self):
            return [self.terms[1], self.terms[2], self.v.der()]

    x = Jet(f(x0), f(1))
    Z = Jet(f(Z0), f(0), f(1))
    nx = 2*x.v**5/f(N0)**2
    N = Jet(f(N0), nx, f(0), 10*x.v**4/f(N0)**2-2*nx**2/f(N0))
    assert (N**3-1-x**6).terms == (0,)*6
    P, y = Cubic(u), Cubic(0, 1)
    k = f(5)/7
    w = Z**6-4
    H = 1+2*k/w
    e0, e1 = H**2*x**2, -k**2*x**2/w
    M = k*x*e0+e1
    R = N*P**2/Z**2
    E = e0*y-R
    T = e1*y+k*x*R
    L = E+4*(1+k*k/w)*T/(k*k)
    B = k*E+2*H*x*T
    U = B*P/Z
    K = M*P**2/Z**2-3*N*y*E
    D = 4*K**3+27*U**2*E
    g = T*L*D
    def norm(h):
        a, b, c = h.v
        return a**3+F*b**3+F**2*c**3-3*F*a*b*c

    poly_g, poly_d, poly_e = norm(g.v), norm(D.v), norm(E.v)
    assert poly_g.degree() == 39 and poly_g.gcd(poly_g.derivative()) == 1
    assert poly_d.degree() == 27 and poly_e.degree() == 6
    assert poly_e.gcd(poly_e.derivative()*u*(2-u**3)) == 1
    assert poly_d.gcd(norm(K.v)*norm(U.v)*poly_e*u*(2-u**3)) == 1

    # The first three rows of operators impose tangency and both derivatives.
    _, gx, gz, gxx, gxz, gzz = g.terms
    tang = g.grad()+[-g.v]
    tx = [gxx, gxz, gx.der(), -gx]
    tz = [gxz, gzz, gz.der(), -gz]
    basis = [(j, Cubic(u**i)*y**l) for j, d in enumerate([5, 5, 4, 5])
             for i, l in indices(d)]
    log = []
    for j in range(3):
        v = 4*T.grad()[j]*L.v*D.v+5*L.grad()[j]*T.v*D.v+D.grad()[j]*T.v*L.v
        if j == 1:
            v += g.v*3*(w.terms[2]/w.v)
        log.append(v)
    log.append(Cubic())
    cols = []
    for j, v in basis:
        fourth = -v*log[j]
        if j == 2:
            fourth += 6*v.der()*g.v
        cols.append([v*tang[j], v*tx[j], v*tz[j], fourth])
    for k1 in [0, 1]:
        for j, v in basis:
            col = [Cubic() for _ in range(4)]
            col[1+k1] = v*tang[j]
            if j == k1:
                col[3] = 6*v*g.v
            cols.append(col)

    def matrix(n):
        return nmod_mat([[int(col[l][ij]) for col in cols[:len(basis)*min(n, 3)]]
                         for l in range(n) for ij in indices(18)], prime)

    small, large = matrix(1), matrix(4)
    assert small.rank() == 54 and large.rank() == 171
    ker, dim = small.nullspace()
    assert dim == 3

    def trace(num, den, t):
        ratio = (t*e0.v-e1.v)/(k*x.v+t)
        y0 = u**2*N.v/(Z.v**2*ratio)
        eq = y0**3+u**3-1
        assert eq.degree() == 6 and eq.gcd(eq.derivative()) == 1
        val = num.evaluate(y0)*inverse(den.evaluate(y0), eq) % eq
        return (val*eq.derivative() % eq)[5]/eq[6]

    data = []
    for i in range(dim):
        vector = [sum((v*ker[j, i] for j, (l, v) in enumerate(basis) if l == t), Cubic())
                  for t in range(4)]

        def V(a):
            return sum(a0*b0 for a0, b0 in zip(a.grad(), vector))

        assert V(g).v == (g.v*vector[3]).v
        num = (3*U.v*V(K)-2*K.v*V(U))*E.v-K.v*U.v*V(E)
        den = D.v*E.v*(N.v/Z.v**2)*P*(2-P**3)
        vals = [int(trace(num, den, f(t))) for t in range(1, 9)]
        assert all((a-2*b+c) % prime == 0 for a, b, c in zip(vals, vals[1:], vals[2:]))
        data.append(vals)
    assert nmod_mat(data, prime).rank() == 2
    print(prime, "branch degree 39 on affine chart, ranks 54, 2, 171")


if __name__ == "__main__":
    check(1009, 4, 3, 76)
    check(1021, 1, 3, 159)
