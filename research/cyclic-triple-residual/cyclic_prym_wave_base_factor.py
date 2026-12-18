"""Factor the physical base form and test the moving surfaces.

Python 3.10+, SymPy, python-flint 0.9 and Singular 4.4 on PATH.
The earlier reconstruction module also uses NumPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""

from math import gcd
from subprocess import run
from flint import fmpz_mat, nmod_mat
from sympy import Poly, Rational, cancel, symbols

import cyclic_prym_wave_reconstruct as wave
from cyclic_prym_wave_tripling import a, cones, dot, k, m, p, r, u, x

n, h = symbols("n h")
c, d = Rational(8, 5), Rational(6, 5)


def identities():
    t, y, b, L, Z, theta, I, J, tau, s, v = symbols("t y b L Z theta I J tau s v")
    U = 3 / t**2
    # Write i*sqrt(3) as tau, with tau**2=-3.
    V = 3 * tau * y / t**3
    z = b**3 * t**3
    Y = y * y
    assert cancel((4 * U**3 - 27 - V**2).subs(tau**2, -3).subs(Y, t**6 - 4)) == 0
    Z = b * t
    theta = L * b * y
    assert cancel(z.diff(t) / (Z**2 * theta) - (U.diff(t) / V) * (-3 * tau / (2 * L))) == 0
    W = L * J / (tau * I)
    R = Z * W / theta
    sq = -(y**2) * I**3
    assert cancel((I / R**2).subs(tau**2, -3).subs(J**2, sq) - U) == 0
    assert cancel((J / R**3 - V).subs(tau**3, -3 * tau).subs(J**2, sq)) == 0
    assert cancel((W**6).subs(tau**6, -27).subs(J**6, sq**3) - L**6 * y**6 * I**3 / 27) == 0

    # The degree-six J in the curve calculation and the leading slope limits.
    G, M, B, C, N = symbols("G M B C N")
    J = G * (u**6 + C * u**2 + N) + M + B * u
    assert [Poly(J * u ** (3 + j), u).nth(11) for j in (0, 1, 2)] == [0, 0, G]
    # s*r and s*I_u have finite nonzero limits. N and M have zero u derivative.
    lam = 2 * (r / s) * J.diff(u) - 3 * d * (r / s) ** 2 * symbols("I1") / s
    leading = cancel(
        G * r / s * (v / s) ** 3 / (9 * s**2 * lam.subs({u: v / s, C: C / s**2, B: B / s**2}))
    ).subs(s, 0)
    assert leading == 1 / (108 * v**2)
    print("Elliptic factor, physical sheet, trace and individual slopes verified")


def equations():
    # n=1+a*k^2, u here stands for sqrt(n) times the original u.
    w = c**2 * n - 4
    D = -(d**2) * n
    B = k + 2 * a * k**2 * (w + 2 * k) * x / D
    C = k * k * x * x * (1 + a * (w + 4 * k)) / D
    F = [
        a * k * k - (n - 1),
        h - 1 - 4 * a,
        n * (m - k * x - a * k * k * w / D),
        n * (m * m + 3 * c * B * u - r * r),
        n
        * n
        * (
            3 * m * r * r
            - m**3
            + 27 * c**2 * (u**6 / n**2 + n * (x**6 + 1) + C * u * u)
            - d * r**3
        ),
    ]
    var = (a, n, h, m, x, u, r)
    eq = [Poly(cancel(f), *var, domain="QQ") for f in F]
    assert all(int(v.p) % p and int(v.q) % p for P in eq for v in P.coeffs())
    return var, eq


def monomials(supports, facets):
    normals = []
    for row in facets:
        A = fmpz_mat(
            [
                [a - b for a, b in zip(S[j], S[min(ii)])]
                for S, ii in zip(supports, row)
                for j in ii
                if j != min(ii)
            ]
        )
        N, dim = A.nullspace()
        assert dim == 1
        v = [int(N[i, 0]) for i in range(7)]
        v = [a // gcd(*v) for a in v]
        if not all(
            dot(v, S[min(ii)]) == min(dot(v, r) for r in S) for S, ii in zip(supports, row)
        ):
            v = [-a for a in v]
        assert all(
            dot(v, S[min(ii)]) == min(dot(v, r) for r in S) for S, ii in zip(supports, row)
        )
        normals.append((v, 6 * sum(min(dot(v, r) for r in S) for S in supports)))

    cols = []
    for b in (0, 1):
        for i in range(5 - b):
            for j in range(5 - b - i):
                for e in range(-12, 13):
                    weights = (
                        2,
                        31 - 3 * j + 3 * e,
                        1,
                        6,
                        6 * (i + 1),
                        6 * (j + 1),
                        6 * (b + 1),
                    )
                    if all(dot(v, weights) > low for v, low in normals):
                        cols.append((i, j, b, e))
    assert len(cols) == 218 and (0, 3, 1, 0) in cols and (2, 1, 1, 0) in cols
    return cols


def singular(script, expected):
    out = run(
        ["Singular", "-q", "--no-rc", "--random=1"],
        input=script + "\nquit;\n",
        text=True,
        capture_output=True,
        check=True,
    )
    assert [s for s in out.stdout.splitlines() if s and not s.startswith("//")] == expected


def check_faces():
    var, eq = equations()
    supports = [P.monoms() for P in eq]
    facets, faces = cones(supports, [(2, 22, 1, 6, 6, 24, 12)])
    assert len(facets) == 16 and len(faces) == 79
    cols = monomials(supports, facets)

    def term(c, e):
        return "*".join(
            [str(int(c.p) * pow(int(c.q), -1, p) % p)]
            + [str(v) + "^" + str(t) for v, t in zip(var, e) if t]
        )

    polys = [[term(c, e) for e, c in v.terms()] for v in eq]
    lines = ["ring S=1009,(a,n,h,m,x,u,r,v),dp; ideal f,b,t; matrix J;"]
    for row in faces:
        if all(len(t) == len(H) for t, H in zip(row, polys)):
            continue
        pol = ["+".join(r[v] for v in s) for r, s in zip(polys, row)]
        lines.append(
            "f=" + ",".join(pol) + ";J=jacob(f);b=minor(J,5);"
            "t=std(f+b+ideal(a*n*h*m*x*u*r*v-1));reduce(1,t);"
        )
    singular("\n".join(lines), ["0"] * 78)
    # For the torus eliminate a,h,m, and now use r for n*r.
    singular(
        """
ring S=1009,(n,x,u,r,v),dp;
number k=5/7;number c=8/5;number d=6/5;
poly w=c^2*n-4;
poly M=n*k*x-(n-1)*w/d^2;
poly B=n*k-2*(n-1)*(w+2*k)*x/d^2;
poly C=-(k^2+(n-1)*(w+4*k))*x^2/d^2;
poly I=M^2+3*c*n*B*u-r^2;
poly J=3*M*r^2-M^3+27*c^2*(n*u6+n4*(x6+1)+n2*C*u2)-d*r3;
ideal H=I,J;
ideal T=minor(jacob(H),2);
ideal U=slimgb(H+T+ideal(n*v-1));
reduce(1,U);
""",
        ["0"],
    )
    print("16 relevant facets, 79 smooth systems, 218 surface forms")
    return cols


def first_derivative(cols):
    K = 5 * wave.inv(7) % p
    C = 8 * wave.inv(5) % p
    ids = [(i, j, l) for l in (0, 1) for j, i in wave.indices(4 - l)]
    indices = [(ids.index((i, j, b)), e + 2) for i, j, b, e in cols]

    def columns(q, derivative=False):
        return nmod_mat(
            [
                [
                    int(j == r) * (h * pow(q, h - 1, p) if derivative else pow(q, h, p)) % p
                    for r, h in indices
                ]
                for j in range(25)
            ],
            p,
        )

    def atq(q):
        N = q * q
        a0 = (N - 1) * wave.inv(K * K) % p
        z0 = C * q % p
        wave.z = wave.s + z0
        wave.a = wave.t + a0
        L = wave.at(wave.z * wave.z * wave.reciprocal(1 + K * K * wave.a, 2), 2)
        _, M, D, _, _ = wave.op(1, wave.data(1), L)
        I = nmod_mat([[int(i == j) for i in range(25)] for j in range(25)], p)
        alpha = K * K * wave.inv(2) % p
        v = z0 * alpha * wave.inv(N) % p
        vq = -v * wave.inv(q) % p
        R = (I - v * M[0, 0]).inv()
        T = M[0, 0] * R
        Mp = C * M[1, 0] + q * wave.inv(alpha) * M[0, 1]
        Tp = R * Mp * R + vq * T * T
        assert (I - v * M[0, 0]) * Tp == Mp + (vq * M[0, 0] + v * Mp) * T
        U = columns(q)
        J = (alpha * Tp + (v * wave.inv(C) % p) * T + q * D[0, 0] * R) * U + alpha * T * columns(
            q, True
        )
        return [g + h for g, h in zip(J.tolist(), U.tolist())]

    saved = wave.z, wave.a
    try:
        A = nmod_mat([row for q in range(2, 20) for row in atq(q)], p)
        assert A.rank() == 436
    finally:
        wave.z, wave.a = saved
    print("First derivative rank 436")


if __name__ == "__main__":
    identities()
    first_derivative(check_faces())
