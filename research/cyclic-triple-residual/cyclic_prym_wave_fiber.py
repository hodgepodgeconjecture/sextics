"""Check the special slopes in the elliptic fiber of the line family.

Use Python 3.10+, SymPy, python-flint and Singular 4.4 on PATH.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations, permutations
from subprocess import run

from flint import nmod_mat, nmod_poly
import sympy as sp


def parameters(p, z, a):
    k = 5*pow(7, -1, p) % p
    w = z*z-4
    assert z*w*(w-4*a*k*k)*(w+k*k) % p
    u = k*k*pow(w-4*a*k*k, -1, p)
    return k, a*w*u % p, 2*a*(w+2*k)*u % p, (1+a*(w+4*k))*u % p


def cusp_check(p, z, a, slopes):
    k, A, B, C = parameters(p, z, a)
    assert C
    x = nmod_poly([0, 1], p)
    m, d = k*x+A, k+B*x
    g = m*pow(3*z, -1, p)
    N = -m*g
    F = (x**6+1-z*g**3)*d**6+N**6+C*x*x*N**2*d**4
    assert F.degree() == 12 and F.gcd(F.derivative()) == F.gcd(d) == 1
    t = (N*d.xgcd(F)[1]) % F
    assert not (t*d-N) % F
    det = []
    for c in [t]+[x-h*t for h in slopes]:
        # Separation over the algebraic closure in the reduced cusp algebra.
        powers = nmod_mat([[int((c**i % F)[j]) for j in range(12)]
                           for i in range(12)], p)
        assert c.gcd(F) == 1 and powers.det()
        det.append(int(powers.det()))
    R = 3*z*B*pow(k*k, -1, p) % p
    assert all((h+R) % p for h in slopes)
    for l, h in combinations(slopes, 2):
        f = l*l*(l+R)*(l-x)**2+h*h*(h+R)*(h-x)**2
        assert f.degree() in (1, 2) and f.gcd(f.derivative()) == f.gcd(x**6+1) == 1
    print("Cusp determinants", p, z, a, det)


def decompositions(p, z, slopes):
    """Write P^3+z U^3 = b (x^6+1), up to common scale."""
    roots = [v for v in range(p) if (v**3+z) % p == 0]
    assert len(roots) == 3
    i, j, l = roots
    x = nmod_poly([0, 1], p)
    # Match slopes in pairs. For each pairing order the three quadratics.
    for h in slopes[1:]:
        rest = [v for v in slopes if v not in (slopes[0], h)]
        for g in rest[1:]:
            v, w = [b for b in rest if b not in (rest[0], g)]
            quad = [(x-slopes[0])*(x-h), (x-rest[0])*(x-g), (x-v)*(x-w)]
            for f0, f1, f2 in permutations(quad):
                if nmod_mat([[f[t] for t in range(3)]
                             for f in (f0, f1, f2)], p).det():
                    continue
                # P-iU=f0, P-jU=m*f1 and P-lU a multiple of f2.
                t = 1 if f1[1] != f2[1] else 0
                m = -(j-l)*(f0[t]-f2[t])/((l-i)*(f1[t]-f2[t]))
                U = (f0-int(m)*f1)*pow(j-i, -1, p)
                P = f0+i*U
                assert not (P-l*U) % f2
                F = P**3+z*U**3
                assert F[6] != 0 and F == F[6]*(x**6+1)
                yield P, U, int(F[6])


def obstruction(p, z, a, slopes, s):
    k, _, B, C = parameters(p, z, a)
    x = nmod_poly([0, 1], p)
    H = (x-s)**2
    count = zeros = 0
    for P, U, b in decompositions(p, z, slopes):
        count += 1
        rows = [f**2*x**i for f in (P, U) for i in range(3)]

        def minor(q):
            return int(nmod_mat([[f[t] for t in range(7)] for f in rows+[q]], p).det())

        d0 = minor(C*x*x*H)
        d1 = minor((k*k*pow(3*z, -1, p)*x+B)*x*H*U)
        # Test d0+h*d1 at every h with b*h^3=1, including nonrational h.
        if (d1**3+b*d0**3) % p == 0:
            zeros += 1
    assert count == 24
    return zeros


def finite_lines(p, z, a, s):
    k, A, B, C = parameters(p, z, a)
    R, S, T, D, E, c, t = sp.symbols("R S T D E c t")
    x = s*t+c
    m = k*x+A
    n = (k+B*x)*t
    o = x**6+t**6+1+C*x*x*t*t
    r = R*t*t+S*t+T
    eq = o+m*r*r+n*r+z*((r+D*t+E)**3-r**3)
    polys = [sp.Poly(f, R, S, T, D, E, c, modulus=p).as_expr()
             for f in sp.Poly(eq, t).all_coeffs()]
    assert len(polys) == 7 and polys[0] == 0
    data = ", ".join(str(f).replace("**", "^") for f in polys[1:])
    commands = f"""
ring r={p},(R,S,T,D,E,c),dp;
option(redSB);
ideal I={data};
ideal J=std(I);
ideal L=J,reduce(det(jacob(I)),J);
print("length "+string(vdim(J)));
print("singular "+string(vdim(std(L))));
quit;
"""
    log = run(["Singular", "-q", "--no-rc", "--random=1"],
              input=commands, text=True, capture_output=True, check=True)
    rows = [s for s in log.stdout.splitlines() if s and not s.startswith("//")]
    assert rows == ["length 284", "singular 0"], rows
    print(p, z, a, s, *rows, flush=True)


if __name__ == "__main__":
    for prime in (1009, 1021):
        roots = [i for i in range(prime) if (i**6+1) % prime == 0]
        assert len(roots) == 6
        reps = [next(i for i in roots if bool((i*i+1) % prime) == flag)
                for flag in (True, False)]
        for value in (0, -pow(4, -1, prime) % prime):
            cusp_check(prime, 8, value, roots)
            for slope in reps:
                assert obstruction(prime, 8, value, roots, slope) == 0
                finite_lines(prime, 8, value, slope)
    # A sample where the infinity obstruction is insufficient.
    roots = [i for i in range(1009) if (i**6+1) % 1009 == 0]
    assert obstruction(1009, 1, 0, roots, 160) == 3
    pairs = 12*11//2
    mixed, double, bounded = 12, 1, 284
    remote = 2*(6*5//2)
    print("Slope degree", 3*(bounded+mixed+double))
    print("Elliptic degree", 3*pairs+3*2*remote+6*(bounded+4*mixed+double))
