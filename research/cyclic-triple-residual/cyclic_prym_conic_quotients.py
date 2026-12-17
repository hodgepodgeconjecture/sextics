"""Exclude the quadratic and cubic factorizations on the conic.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
All resultants are computed modulo 1009.
"""

from flint import nmod_mpoly_ctx, nmod_poly
import sympy as sp

from cyclic_prym_plane_covers import data, k, prime as p
from cyclic_prym_plane_lines import scalar


def univariate(f):
    assert all(not i for i in f.degrees()[1:]) or not f
    return nmod_poly([int(f.to_dict().get((i,)+(0,)*(len(f.degrees())-1), 0))
                      for i in range(int(f.degrees()[0])+1)], p)


def coefficient(f, var, degree):
    return f.context().from_dict({e[:var]+(0,)+e[var+1:]: int(c)
                                  for e, c in f.terms() if e[var] == degree})


def monic(f):
    return f*pow(int(f.leading_coefficient()), -1, p)


class Plane:
    def __init__(self, z, a):
        self.z = z
        self.b, self.c, self.d, _, _ = data(z, a)
        self.q, self.s, self.o, self.j = [
            scalar(u) for u in (k**2/(6*self.c*z**3), k*self.b/(6*self.c*z**3),
                                k/(2*self.c), self.b**2/(6*self.c*z**3))]

    def forms(self, x, v, y):
        # U=(6c/Z)y^2 u. The second output is W/27.
        u = self.q*x**2+x*v+(2*self.s*x+self.o*v)*y+self.j*y**2
        A = (scalar(k)*x+scalar(self.b)*y)*y*scalar(1/self.z**2)
        W = (x**6+v**6+y**6+scalar(self.d)*x**2*v**2*y**2+
             scalar(2*self.c/(3*self.z))*A*u*y**2-scalar(sp.Rational(1, 27))*A**3)
        return u, W

    def quadratic(self):
        ctx = nmod_mpoly_ctx.get(("T", "A", "P", "Q"), p)
        T, A, P, Q = ctx.gens()
        x = P-self.o
        v = T*Q-self.q*P-2*(self.s-self.q*self.o)
        u, W = self.forms(x, v, ctx.constant(1))
        assert u == P*T*Q+self.q*self.o**2-2*self.s*self.o+self.j
        # Set P+Q=1, PQ=A after taking each homogeneous difference quotient.
        R = [ctx.constant(1), ctx.constant(1)]
        for i in range(2, 6):
            R.append(R[-1]-A*R[-2])
        H = [ctx.constant(0)]*6
        for (i, j, m, n), co in W.terms():
            if m != n:
                H[m+n-1] += (int(co)*(1 if m > n else -1)*T**i*A**min(m, n)
                             * R[abs(m-n)-1])
        f = H[5]
        d, g, m, z = (H[i].derivative(1) for i in (5, 4, 3, 2))
        c, w = (h.derivative(1)*pow(2, -1, p) for h in (d, g))
        C = univariate(c)
        assert C.degree() == 6 and C.gcd(C.derivative()) == 1
        assert C.gcd(univariate(coefficient(f, 1, 1))) == 1
        r0, r1 = (univariate(f.resultant(h, 1)) for h in (d, H[4]))
        assert (r0.degree(), r1.degree()) == (18, 22) and r0.gcd(r1) == 1

        B = -H[4]
        L = -(c*B**2+g*B*d+H[3]*d**2)
        E = d**6*H[1]+d**5*z*B+d**3*m*L+2*d**2*w*B*L+c*L**2
        F = d**6*H[0]+d**3*z*L+w*L**2
        assert E.degrees()[:2] == (38, 8) and F.degrees()[:2] == (37, 8)
        re, rf = (univariate(f.resultant(h, 1)) for h in (E, F))
        assert (re.degree(), rf.degree()) == (124, 122)
        assert re.gcd(rf) == monic(C)**2
        print("Quadratic resultants of degrees 124 and 122, gcd the expected square")

    def residuals(self, r, H, t, x, v, m, n, scale):
        # Denominator scale in the three binary quadratics.
        u, W = self.forms(scale*t**2+x*t+m, scale*r*t**2+v*t+n, scale*H*t)
        index = len(W.degrees())-1
        cs = [coefficient(W, index, i) for i in range(7, 13)]
        w7, w8, w9, w10, w11, w12 = cs
        if scale != 1:
            assert coefficient(u, index, 3) == 2*coefficient(u, index, 4)
            assert coefficient(u, index, 2) == coefficient(u, index, 4)
            assert w10 == 6*w12 and w11 == 4*w12
        return (coefficient(u, index, 1)-coefficient(u, index, 0),
                w8-3*w9+11*w12, w7-3*w9+12*w12)

    def cubic(self):
        ctx = nmod_mpoly_ctx.get(("r", "H", "t"), p)
        r, H, t = ctx.gens()
        q, s, o, j = self.q, self.s, self.o, self.j
        a1, h0 = 2*q+r, 2*s+o*r
        D, G = 1-r**5*a1, 1+r**6
        D0, G0 = univariate(D), univariate(G)
        assert D0.degree() == 6 and D0.gcd(D0.derivative()) == 1
        assert D0.gcd(univariate(r*h0*(q+r)*G)) == 1
        lead = -scalar(sp.Rational(5, 2))*(1+r**4*a1**2)-r**5*(q+r)
        assert D0.gcd(univariate(lead)) == 1
        A, B = 2*(q+r)-h0*H, scalar(sp.Rational(2, 3))*G
        X, V = B-r**5*A, A-a1*B
        f = (q+r)*D**2-q*X**2-X*V-(2*s*X+o*V)*H*D-j*H**2*D**2
        g = (G*D**2-scalar(sp.Rational(5, 2))*(X**2+r**4*V**2)
             -scalar(self.d/6)*r**2*H**2*D**2)
        M, N = g-r**5*f, f-a1*g
        u, e, l = self.residuals(r, H, t, X*D**2, V*D**2, M, N, D**3)
        assert not e % D**12 and not l % D**11
        e, l = e//D**12, l//D**11
        for h, i, j0 in ((u, 4, 38), (e, 4, 42), (l, 5, 48)):
            assert h.degrees()[1] == i
            assert max(a+b for a, b, _ in h.to_dict()) == j0
            for j1 in (0, 1):
                assert not coefficient(h, 1, j1) % G
        assert D0.gcd(univariate(coefficient(u, 1, 4))) == 1
        re, rl = (univariate(u.resultant(h, 1)) for h in (e, l))
        assert (re.degree(), rl.degree()) == (304, 362)
        assert re.gcd(rl) == monic(D0)**24*G0**2
        print("Cubic resultants of degrees 304 and 362, gcd as predicted")
        self.singular_system(D0, univariate(2*(q+r)*r**5-B), univariate(r**5*h0))

    def singular_system(self, D, top, bottom):
        """Solve the leading equations when their common determinant vanishes."""
        ctx = nmod_mpoly_ctx.get(("r", "x", "m", "t"), p)
        r, x, m, t = ctx.gens()
        q, s, o, j = self.q, self.s, self.o, self.j

        def lift(f):
            return sum((int(c)*r**i for i, c in enumerate(f)), ctx.constant(0))

        disc = lift(D)
        gcd, inv, _ = bottom.xgcd(D)
        assert gcd == 1
        H = lift(inv*top % D)
        v = (2*(q+r)-(2*s+o*r)*H-(2*q+r)*x) % disc
        f = (q+r-q*x**2-x*v-(2*s*x+o*v)*H-j*H**2) % disc
        g = (1+r**6-scalar(sp.Rational(5, 2))*(x**2+r**4*v**2)
             -scalar(self.d/6)*r**2*H**2) % disc
        J = (g-r**5*f) % disc
        n = (f-(2*q+r)*m) % disc
        u, e, _ = self.residuals(r, H, t, x, v, m, n, 1)
        u, e = u % disc, e % disc
        assert J.degrees()[1] == u.degrees()[2] == e.degrees()[2] == 2
        h = u.resultant(e, 2) % disc
        assert h.degrees()[1] == 8
        assert univariate(h.resultant(J, 1) % disc).gcd(D) == 1
        print("Exceptional determinant checked by two further resultants")


if __name__ == "__main__":
    for z0, a0 in [(2, 1), (3, 2)]:
        print("Checking Z, a =", z0, a0)
        plane = Plane(sp.Integer(z0), sp.Integer(a0))
        plane.quadratic()
        plane.cubic()
