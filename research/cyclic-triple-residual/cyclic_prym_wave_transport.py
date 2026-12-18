"""Moving poles on complete intersections of type (2,6).

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
from functools import lru_cache

import sympy as s
from flint import nmod_mat, nmod_mpoly_ctx

p = 1009
C = nmod_mpoly_ctx.get(("r", "u", "x"), p, "deglex")
r, u, x = C.gens()
zero = C.constant(0)


def inv(a):
    return pow(int(a), -1, p)


@lru_cache(None)
def basis(n, two=False):
    return [(i, j, t-i-j) for t in range(n+1)
            for i in range(1 if two else min(t+1, 2))
            for j in range(min(t-i+1, 6))]


@lru_cache(None)
def mon(t):
    return r**t[0]*u**t[1]*x**t[2]


def unpack(col, n):
    return sum((int(c)*mon(t) for c, t in zip(col, basis(n))), zero)


def fixed(z_value=8, a_value=1):
    # Take derivatives before specialization, using the original coefficients.
    z, a, X, U = s.symbols("z a X U")
    k = s.Rational(5, 7)
    w = z*z-4
    D = w-4*a*k*k
    m = k*X+a*k*k*w/D
    b = k+2*a*k*k*(w+2*k)*X/D
    c = k*k*(1+a*(w+4*k))*X**2/D
    I = m*m+3*z*b*U
    J = 2*m**3+9*z*m*b*U+27*z*z*(U**6+X**6+1+c*U**2)
    Q = a**4*(1+4*a)**5*D**3/(27*z*z)

    def val(f):
        return sum((int(h.p)*inv(h.q)*u**i*x**j
                    for (i, j), h in s.Poly(f.subs({z: z_value, a: a_value}), U, X).terms()), zero)

    return [[val(f), val(f.diff(z)), val(f.diff(a))] for f in (I, J, Q)]


(I, Iz, Ia), (J, Jz, Ja), (Q, Qz, Qa) = fixed()
P = 4*I**3-J**2
Pz, Pa = [12*I**2*f-2*J*g for f, g in ((Iz, Jz), (Ia, Ja))]
qz, qa = Qz*inv(Q[0, 0, 0]), Qa*inv(Q[0, 0, 0])
E = r*r-I
assert P.gcd(J) == 1
common = I.resultant(J, 1)
assert common[0, 0, 12] == 803 and common.gcd(common.derivative(2)) == 1
assert len(basis(4)) == 25 and len(basis(6)) == 48
assert basis(6)[-1] == (1, 5, 0)


def parts(f):
    assert f.degrees()[0] <= 1
    return f.subs({"r": 0}), f.derivative(0)


def pair(A, B):
    assert A.total_degree() <= 3 and B.total_degree() <= 5
    assert A.degrees()[0] <= 0 and B.degrees()[0] <= 0
    return [int(h[t]) for h, n in ((A, 3), (B, 5)) for t in basis(n, True)]


class Level:
    def __init__(self, d):
        self.d = d
        self.G = J-d*r**3
        self.F = J**2-d*d*I**3
        self.leading = inv(J[0, 6, 0])
        # At x=0 all twelve positions are distinct.
        f = self.F.subs({"x": 0})
        assert f.gcd(f.derivative(1)) == 1
        self.gradE = [E.derivative(i) for i in range(3)]+[-Iz, -Ia]
        self.gradG = [self.G.derivative(i) for i in range(3)]+[Jz, Ja]

        def vec(f, g, m):
            return [int(h[t]) for h, n in ((self.reduce(f*m), 7),
                                            (self.reduce(g*m), 11)) for t in basis(n)]

        matrix = [vec(self.gradE[i], self.gradG[i], mon(t)) for i in (0, 1, 2, 4)
                  for t in basis(4 if i == 4 else 6) if (i, t) != (2, (1, 5, 0))]
        M = nmod_mat(matrix, p).transpose()
        assert M.nrows() == M.ncols() == 168
        self.det = int(M.det())
        self.inverse = M.inv()
        self.vec = vec

    def division(self, f):
        b = zero
        g = f % E
        while g.degrees()[1] >= 6:
            t = sum((int(c)*mon((i, j-6, k))
                     for (i, j, k), c in g.terms() if j >= 6), zero)*self.leading
            b = b+t
            g = (g-t*self.G) % E
        return g, b

    def reduce(self, f):
        return self.division(f)[0]

    def cofactors(self, h):
        g, b = self.division(h)
        assert not g
        a, rem = divmod(h-b*self.G, E)
        assert not rem
        return a, b

    def solve(self, vz, dz):
        # d_a = 0 at the initial line.
        gradG = self.gradG.copy()
        gradG[3] -= dz*r**3
        rhs = self.vec(self.gradE[3], gradG[3], vz)
        col = (-self.inverse*nmod_mat([rhs], p).transpose()).entries()
        vr, vu = unpack(col[:48], 6), unpack(col[48:96], 6)
        vx = unpack(col[96:143], 6)
        va = unpack(col[143:], 4)
        v = [vr, vu, vx, vz, va]
        a, b = self.cofactors(sum(t*g for t, g in zip(v, self.gradE)))
        _, e = self.cofactors(sum(t*g for t, g in zip(v, gradG)))
        d = self.d
        dd = vz*dz
        k = inv(4-d*d)
        A = -parts(b)[0]-2*inv(3)*k*parts(dd)[1]
        B = parts(e)[0]-3*parts(vr)[1]+d*k*parts(dd)[0]
        # Use partial_a va = 0 for the independent pointwise check.
        flux = (sum(v[i].derivative(i) for i in range(3))-a-e
                -(vz*qz+va*qa-2*d*k*dd)*inv(6))
        dvz = -self.reduce(flux)
        assert dvz.total_degree() <= 4
        self.direct(v, dz, dvz, A, B)
        return pair(A, B)

    def direct(self, v, dz, dvz, A, B):
        # Recompute the four-variable twisted divergence with the
        # quotient rule, without using any cofactors of the tangent lift.
        d, F = self.d, self.F

        def lift(f):
            h, j = parts(f)
            return J*h+d*I**2*j

        def deriv(f, di, dj, ds):
            h, j = parts(f)
            return dj*h+(ds*I**2+2*d*I*di)*j

        _, vu, vx, vz, va = v
        U, X, Z, L = [lift(f) for f in (vu, vx, vz, va)]
        div = (U.derivative(1)+X.derivative(2)+deriv(vz, Iz, Jz, dz)
               +lift(dvz)+deriv(va, Ia, Ja, 0))
        Fz = 2*J*Jz-2*d*dz*I**3-3*d*d*I**2*Iz
        Fa = 2*J*Ja-3*d*d*I**2*Ia
        vp = U*P.derivative(1)+X*P.derivative(2)+Z*Pz+L*Pa
        vf = U*F.derivative(1)+X*F.derivative(2)+Z*Fz+L*Fa
        value = (vp+P*(Z*qz+L*qa-6*div))*F+6*P*vf
        assert value == F**2*(12*I**2*A-2*J*B)


def main():
    rows, base = [], []
    for d, count, determinant in ((3, 25, 22), (4, 6, 310)):
        level = Level(d)
        assert level.det == determinant
        for t in basis(4)[:count]:
            a0 = level.solve(mon(t), 0)
            a1 = level.solve(mon(t), 1)
            rows.append([i-j for i, j in zip(a1, a0)])
            base.append(a0)
        print(f"d={d} tangent determinant {level.det}, {2*count} divergences OK")
    M = nmod_mat(rows, p)
    assert M.det() == 967
    # q varies by R u^3. The other target reduces to the scalar M.
    m = 5*inv(7)*x+25*60*inv(49*60-100)
    first = pair(24*u**3, 72*m*u**3)
    h = 1+49*inv(25)
    second = pair(-24*Iz-6*h*Ia+4*I, -24*Jz-6*h*Ja+6*J)
    qlog = -24*qz-6*h*qa
    b = (400+1739+196)*inv(5)
    assert not (qlog+54-12+6*b*inv(25))
    offset = nmod_mat([[sum(t) for t in zip(*base)]], p)
    for target, lead in ((first, 159), (second, 147)):
        c = nmod_mat([target], p)
        velocities = (c-offset)*M.inv()
        assert velocities*M+offset == c and velocities[0, 0] == lead
    print("transport determinant", M.det(), "both targets OK")


if __name__ == "__main__":
    main()
