"""Trace and surface checks for addition in three directions.

Python 3.10+, SymPy, python-flint 0.9 and Singular 4.4 on PATH.
Prepared with OpenAI Codex assistance.
"""

from subprocess import run

from sympy import Rational, cancel, diff, symbols

from cyclic_prym_wave_tripling import a, check, k, m, r, t, u, x, z


def fixed_x():
    # t=w, l=a/D, n=1+4*(w+k^2)*l.
    l, n = symbols("l n")
    X, d = 3, 3
    B = k + 2 * k**2 * l * (t + 2 * k) * X
    C = k**2 * X**2 * (n / t + l * (t + 4 * k - 4))
    eq = [
        t - z * z + 4,
        n - 1 - 4 * l * (t + k * k),
        m - k * X - k * k * l * t,
        m * m + 3 * z * B * u - r * r,
        3 * m * r * r - m**3 + 27 * z * z * (u**6 + X**6 + 1 + C * u * u) - d * r**3,
    ]
    weights = [(14, 5, 2, 1, 6, 6 + 6 * i, 6 + 6 * h) for h in (0, 1) for i in (0, 4 - h)]
    check("fixed x", (z, t, l, n, m, u, r), eq, weights)


def fixed_z():
    # First b=s^2 in I,J. Take the equations as functions of s for the
    # whole affine test and as functions of b before specializing. Then
    # check the chart at s=infinity. All tests here are at r=0.
    program = r"""
ring S=1009,(x,u,b),dp;
number k=5/7; number z=8; number w=z^2-4;
number L=1+2*k/w; number G=27*z^2;
poly M=k*x+b; poly B=k+2*b*L*x; poly C=(k^2/w+L^2*b)*x2;
poly I=M^2+3*z*B*u;
poly J=-M^3+G*(u6+x6+1+C*u2);
ideal f=subst(I,b,b2),subst(J,b,b2);
matrix N=jacob(f);
ideal h=std(f+minor(N,2)); print(h[1]);
number A;
int i;
for(i=0;i<3;i++){
    if(i==0){ A=0; }
    if(i==1){ A=-k^2*w/(4*(w+k^2)); }
    if(i==2){ A=-w/4; }
    f=subst(I,b,A),subst(J,b,A);
    N=jacob(f); h=std(f+minor(N,2)); print(h[1]);
    print(int(k^12+(6*z*A*L)^6!=0));
}
I=1+6*z*L*x*u;
J=-1+G*(u6+x6+L^2*x2*u2);
f=I,J; N=jacob(f); h=std(f+minor(N,2)); print(h[1]);
quit;
"""
    log = run(
        ["Singular", "-q", "--no-rc", "--random=1"],
        input=program + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    rows = [s for s in log.stdout.splitlines() if s and not s.startswith("//")]
    assert rows == ["1"] * 8, rows
    print("fixed z: affine total space, three finite fibers and infinity passed")


def identities():
    w = z**2 - 4
    D = w - 4 * a * k * k
    A = a * k * k * w / D
    h = 1 + 2 * k / w
    B = k + 2 * a * k * k * x * (w + 2 * k) / D
    C = k**2 * x**2 * (1 + a * (w + 4 * k)) / D
    assert cancel(B - k - 2 * A * h * x) == 0
    assert cancel(C - x * x * (k * k / w + A * h * h)) == 0
    # Change coordinates at fixed x, keeping z.
    l = symbols("l")
    al = l * w / (1 + 4 * k * k * l)
    n = 1 + 4 * (w + k * k) * l
    assert cancel((a / D).subs(a, al) - l) == 0
    assert cancel(C.subs(a, al) - k * k * x * x * (n / w + l * (w + 4 * k - 4))) == 0
    theta6 = a**4 * (1 + 4 * a) ** 5 * D**3
    assert cancel(diff(al, l) ** 6 * l**4 * n**5 * w - theta6.subs(a, al)) == 0

    # b^6=a^2(1+4a), y=b^3/a, c=a(1+4a)/b.
    # Multiply 3*dU(P_b)/V(P_b) by sqrt(-27)*c.
    db_b = (2 / a + 4 / (1 + 4 * a)) / 6
    dy_y = 3 * db_b - 1 / a
    assert cancel(9 * a * (1 + 4 * a) * (db_b - dy_y) - 3) == 0

    # The u derivative of F is J Lambda/r when r^2=I and J=d r^3.
    # Keep coefficients formal to test interpolation in the 12 slots.
    d, L, H, N, G = symbols("d L H N G")
    I = m * m + L * u
    J = 2 * m**3 + 3 * m * L * u + G * (u**6 + H * u * u + N)
    F = J**2 - d * d * I**3
    Lam = 2 * r * diff(J, u) - 3 * d * r * r * diff(I, u)
    assert cancel((diff(F, u) - J * Lam / r).subs(r, J / (d * I)) - 3 * L * F / I) == 0
    assert F.expand().coeff(u, 12) == G**2
    for j in range(3):
        assert (J * u ** (j + 3)).expand().coeff(u, 11) == (G if j == 2 else 0)

    Z, theta, Zw, T = symbols("Z theta Zw T")
    for e in (1, -1):
        # z'=e*z, u'=e*u, Lambda'=e*Lambda. T denotes theta_0.
        s = theta * Zw / (T * Z)
        value = (e * z) * e * Zw * e**3 / e * 3 / (27 * z * z * T * s)
        assert cancel((value - 1 / (9 * Z**2 * theta)).subs(z, Z**3)) == 0
    print("two charts, elliptic differential and moment 1/9 in both parities")


if __name__ == "__main__":
    identities()
    fixed_z()
    fixed_x()
