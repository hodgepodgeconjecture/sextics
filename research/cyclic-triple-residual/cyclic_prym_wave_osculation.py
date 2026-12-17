"""Osculation, an elliptic primitive and its moving terms in the wave system.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
import sympy as s
from flint import nmod_mat, nmod_poly

A, B, C, t, R = s.symbols("A B C t R")
base = A, B, C
at = {A: 1, B: 2, C: 3}
prime = 1009
Q = -R**3+A*R**2+B*t*R+t**6+C*t**2+1
P = s.discriminant(Q, R)


def elliptic():
    x, y, u, v = s.symbols("x y u v")
    den = 2*(x**3-u**3)
    a, b = x*u*v/(y*den), -x**2*y/(v*den)
    lhs = y*v*(b.diff(x)+6*x**2*b.diff(y)/y-a.diff(u)-6*u**2*a.diff(v)/v)
    assert s.cancel(s.factor(lhs).subs({y**2: 4*x**3-27, v**2: 4*u**3-27})+x) == 0

    q, l, m, n = s.symbols("q l m n")
    I, J = l*l-3*q*m, 2*l**3-9*q*l*m+27*q*q*n
    D = s.discriminant(q+l*R+m*R**2+n*R**3, R)
    assert (4*I**3-J**2-27*q*q*D).expand() == 0
    for f, g in zip([l, m, n], [q, l, m]):
        term = I*(I.diff(f)*D-I*D.diff(f)/3)/J-l.diff(f)*D+l*D.diff(f)/6
        assert s.cancel(term/q+D.diff(g)/2) == 0

    # Infinitesimal change of coordinates on the second cubic.
    r0, r1, r2, e0 = s.symbols("r0 r1 r2 e0")
    r, e = r0+r1*t+r2*t**2, e0+r2*t
    F = q+l*t+m*t**2+n*t**3
    velocity = (3*e*F-r*F.diff(t)).expand()
    co = [q, l, m, n]
    matrix = s.Matrix([[velocity.coeff(t, i).diff(j) for j in (r0, r1, r2, e0)]
                       for i in range(4)])
    assert s.cancel(matrix.det()/D) in [-3, 3]
    delta = lambda H: sum(H.diff(z)*velocity.coeff(t, i)
                          for i, z in enumerate(co))+r*H.diff(t)
    assert (delta(D)-6*(2*e-r.diff(t))*D).expand() == 0
    h = F.diff(t)**2-3*F*F.diff(t, 2)/2
    assert (delta(h)-(6*e-2*r.diff(t))*h).expand() == 0
    print("Elliptic differential, three shifts and cubic velocity OK")


def value(f):
    co = reversed(s.Poly(f.subs(at), t).all_coeffs())
    return nmod_poly([int(v.p)*pow(int(v.q), -1, prime) % prime for v in co], prime)


def rows(cols):
    assert all(f.degree() <= 12 for f in cols)
    return nmod_mat([[int(f[j]) for j in range(13)] for f in cols], prime)


def variation(cubic, h):
    eps = s.Symbol("eps")
    delta = s.discriminant((cubic+eps*h).subs(at), R).diff(eps).subs(eps, 0)
    return value(delta)


def inverse(x, mod):
    gcd, a, _ = x.xgcd(mod)
    assert gcd == 1
    return a


def moving(p, dp, f, df, numerator):
    """Sum the 24 contributions by trace, omitting Y_S, with denominator p."""
    g = f/f[24]
    inv = inverse(f.derivative(), g)
    rho = numerator*inv % g
    velocity = -df*inv % g
    lam = (dp+velocity*p.derivative())*inverse(p, g) % g
    # Synthetic division in the fiber variable by t minus the marked root.
    # The coefficients in the mark are polynomials modulo g.
    a = p*0
    top = []
    for j in range(12, -1, -1):
        a = (a.left_shift(1)+lam*p[j]-dp[j]-velocity*p.derivative()[j]) % g
        if j:
            top.append(int((g.derivative()*rho*a % g)[23]))
    assert not a
    return nmod_poly(top[::-1], prime)


def check(root, exact, first):
    # Lift a cube root of 1 at the test point, preserving the exact osculation.
    q = Q+(root**3-1)*t**6
    g = root*t**2+A/3
    translated = q.subs(R, R+g).expand()
    S, L, M, N = [translated.coeff(R, i) for i in range(4)]
    assert S == (B*root*t**3+(A**2*root/3+C)*t**2+A*B*t/3+1+2*A**3/27).expand()
    assert L == A**2/3+B*t-3*root**2*t**4 and M == -3*root*t**2 and N == -1
    I = L**2-3*M*S
    H = S.diff(t)**2-3*S*S.diff(t, 2)/2
    delta = s.discriminant(S, t)
    p, d, o, l, m, n, i, h = map(value, (P, delta, S, L, M, N, I, H))
    j = 2*l**3-9*l*m*o+27*o**2*n
    k = 2*o.derivative()*h-3*o*h.derivative()
    f = d*i**3-h**3*p
    assert d and o.degree() == 3 and f.degree() == 24
    assert f.gcd(f.derivative()*p*o*i*j*h*k) == 1
    a = i*h*k*(2*i*j.derivative()-3*i.derivative()*j)+27*o*i*i*j*d-54*o*l*f
    num, rem = divmod(a, 162*o**2)
    assert not rem and num.degree() <= 22
    assert not ((d*(6*num)**6-p*f.derivative()**6) % f)

    cols = [S.diff(t), t*S.diff(t), t*t*S.diff(t)-3*t*S, -3*S]
    mat = s.Matrix([[y.expand().coeff(t, j) for y in cols] for j in range(4)])
    mat = mat.subs(at)
    assert value(mat.det())
    new = []
    for x in base:
        r0, r1, r2, e0 = -mat.inv()*s.Matrix([S.diff(x).subs(at).coeff(t, j)
                                              for j in range(4)])
        r, e = r0+r1*t+r2*t**2, e0+r2*t
        step = lambda y: (y.diff(x)+r*y.diff(t)-3*e*y).subs(at).expand()
        assert step(S) == 0
        G = step(L)+R*step(M)+R**2*step(N)
        assert all(2*a+b <= 5 for a, b in s.Poly(G, R, t).monoms())
        dh = variation(translated, G)
        dp = value(P.diff(x))
        df = (value(delta.diff(x))*i**3+3*d*i*i*value(I.diff(x))
              -3*h*h*value(H.diff(x))*p-h**3*dp)
        assert df.gcd(f) == 1
        raw = moving(p, dp, f, df, num)
        assert rows(exact+[raw+dh]).rank() == 3
        new.append(dh)
    rank = rows(first+new).rank()
    assert rank == 10
    print("Root", root, "24 simple moving positions, three sums and rank", rank)
    return new


def ranks():
    p, v = map(value, (P, t))
    assert p.degree() == 12 and p.gcd(p.derivative()) == 1
    exact = [6*(v**i).derivative()*p-v**i*p.derivative() for i in range(3)]
    first = exact+[p]+[value(P.diff(x)) for x in base]
    spaces = [variation(Q, R**i*t**j) for i in range(3) for j in range(6-2*i)]
    assert rows(first).rank() == 7 and rows(first+spaces).rank() == 11
    root = 374
    assert pow(root, 3, prime) == 1 and root != 1
    all_cols = []
    for j in range(3):
        all_cols.extend(check(pow(root, j, prime), exact, first))
    assert rows(first+all_cols).rank() == 11
    print("Weight through five and osculation modulo first derivatives, rank 4")


if __name__ == "__main__":
    elliptic()
    ranks()
