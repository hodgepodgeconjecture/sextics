"""One twelve-root moment and compact two-forms on its surface fibers.

Python 3.10+, SymPy, python-flint 0.9 and Singular 4.4 on PATH.
Prepared with OpenAI Codex assistance.
"""

from itertools import combinations, product
from subprocess import run

from flint import fmpz_mat
from sympy import Poly, Rational, cancel, diff, symbols

p = 1009
k = Rational(5, 7)
z, t, x, u, r, m, a = symbols("z t x u r m a")
H = 81 * a**3 - 9 * a - 1
G = (9 * a + 2) * (243 * a**3 + 81 * a * a + 9 * a + 1)
lam = 729 * a * a * (1 + 3 * a) ** 6 * (1 + 4 * a) / H**3


def identities():
    # Standard tripling function on V^2=4U^3-27.
    l = 4 + 1 / a
    multiplier = 1 - 8 * (1 - l / 4) * (1 - 5 * l - l * l / 2) / (9 * (1 - l) ** 2)
    assert cancel(l / multiplier**3 - lam) == 0
    assert cancel(4 - lam + G**2 / H**3) == 0
    assert cancel(diff(lam, a) / lam + G / (a * (1 + 3 * a) * (1 + 4 * a) * H)) == 0
    assert (
        cancel(
            27 * (a * (3 * a + 1) * (4 * a + 1)) ** 6 / H**3 - a**4 * (1 + 4 * a) ** 5 * lam / 27
        )
        == 0
    )
    # Evaluate against a common root. Remove sqrt(D), theta and Z
    # as indicated by (3), with sqrt(-27)=3*i*sqrt(3).
    from sympy import I as imag
    from sympy import sqrt

    ld = sqrt(3) * a * (1 + 3 * a) * (1 + 4 * a) * H / (imag * G)
    eta = cancel(-ld * diff(lam, a) / (3 * lam))
    scale = 3 * imag * sqrt(3)
    assert cancel(eta * scale - 3) == 0
    assert cancel(eta * scale * z * z / (27 * z * z) - Rational(1, 9)) == 0
    assert cancel(scale * z * ld * (4 - lam) / lam + 9 * z * (4 - lam) / diff(lam, a)) == 0
    # Shift the critical coordinate to the chosen level at d=2.
    M, B, C, R = symbols("M B C R")
    q = -z * R**3 + M * R**2 + B * u * R + u**6 + x**6 + 1 + C * u**2
    I = M**2 + 3 * z * B * u
    J = 2 * M**3 + 9 * z * M * B * u + 27 * z**2 * (u**6 + x**6 + 1 + C * u**2)
    r0 = M - 3 * z * R
    assert cancel(I - r0**2 - 3 * z * diff(q, R)) == 0
    assert cancel(J - 2 * r0**3 - 27 * z**2 * q - 9 * z * r0 * diff(q, R)) == 0
    assert (
        cancel(2 * r0 * diff(J, u) - 6 * r0**2 * diff(I, u) - 54 * z * z * r0 * diff(q, u)) == 0
    )
    d = symbols("d")
    F = Poly(J * J - d * d * I**3, u)
    assert F.degree() == 12 and F.LC() == (27 * z * z) ** 2
    for j in range(3):
        g = Poly(J * u ** (j + 3), u)
        assert g.degree() <= 11 and g.nth(11) == (27 * z * z if j == 2 else 0)
    # The two versions of the cubic, using t=D.
    M = k * x + a * k * k + 4 * a * a * k**4 / t
    B = k + 2 * a * k * k * x * (1 + (4 * a * k * k + 2 * k) / t)
    C = k * k * x * x * (a + (1 + 2 * a * k) ** 2 / t)
    N = (2 * a * k * R + (1 + 2 * a * k) * x * u) / t
    q = -z * R**3 + M * R**2 + B * u * R + u**6 + x**6 + 1 + C * u**2
    q0 = -z * R**3 + k * x * R**2 + k * u * R + u**6 + x**6 + 1 + a * k * k * (R + x * u) ** 2
    assert cancel(q - q0 - k * k * t * N**2) == 0
    assert cancel(diff(q, R) - diff(q0, R) - 4 * a * k**3 * N) == 0
    assert (
        cancel(
            2 * q
            - R * diff(q, R)
            - z * R**3
            - k * u * R
            - 2 * (1 + x**6 + u**6)
            - 2 * a * k * k * x * u * (R + x * u)
            - 2 * k * k * (1 + 2 * a * k) * N * x * u
        )
        == 0
    )
    print("Tripling, critical locus and interpolation checked")


def cases():
    # Use m also for the auxiliary variable N in the last model.
    variables = [z, t, x, u, r, m]
    d = 157
    val = d * d - 4 + lam.subs(a, 1)
    assert val.p % p == 0 and val.q % p != 0
    v = 1
    eq = [
        t - z * z + 4 * (1 + v * k * k),
        m - k * x - v * k * k - 4 * v * v * k**4 / t,
        m * m + 3 * z * (k + 2 * v * k * k * x * (1 + (4 * v * k * k + 2 * k) / t)) * u - r * r,
        3 * m * r * r
        - m**3
        + 27 * z * z * (u**6 + x**6 + 1 + k * k * (v + (1 + 2 * v * k) ** 2 / t) * x * x * u * u)
        - d * r**3,
    ]
    # Logarithmic exponents multiplied by six. These suffice by convexity.
    weights = [
        (14, 3, 6 * (1 + i), 6 * (1 + j), 6 * (1 + h), 6)
        for i, j, h in [(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 1), (3, 0, 1), (0, 3, 1)]
    ]
    yield "general", variables, eq, weights
    # In the collision models the variable r represents R.
    eq = [
        t - z * z + 4,
        -3 * z * r * r + 2 * k * x * r + k * u,
        1 + x**6 + u**6 + k * x * r * r / 3 + 2 * k * u * r / 3 + k * k * x * x * u * u / t,
    ]
    p4 = [(0, 0), (4, 0), (0, 4)]
    p3 = [(0, 0), (3, 0), (0, 3)]
    weights = [(2, 3, 6 * (1 + i), 6 * (1 + j), 6) for i, j in p4]
    weights += [(8, 3, 6 * (1 + i), 6 * (1 + j), 12) for i, j in p3]
    yield "zero", variables[:-1], eq, weights
    v = Rational(-1, 4)
    eq = [
        t - z * z + 4 * (1 + v * k * k),
        2 * v * k * r + (1 + 2 * v * k) * x * u - t * m,
        -3 * z * r * r + 2 * k * x * r + k * u + 2 * v * k * k * (r + x * u) + 4 * v * k**3 * m,
        z * r**3
        + k * u * r
        + 2 * (u**6 + x**6 + 1)
        + 2 * v * k * k * x * u * (r + x * u)
        + 2 * k * k * (1 + 2 * v * k) * m * x * u,
    ]
    weights = [(2, 9, 6 * (1 + i), 6 * (1 + j), 6, 6) for i, j in p4]
    weights += [(2, 3, 6 * (1 + i), 6 * (1 + j), 6, 6) for i, j in p3]
    weights += [(8, 9, 6 * (1 + i), 6 * (1 + j), 12, 6) for i, j in p3]
    yield "minus quarter", variables, eq, weights


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


def cones(supports, weights):
    # A facet meeting the intersection has at least two minimizing terms
    # per equation. Their differences span dimension n-1.
    n = len(supports) + 2
    assert (
        fmpz_mat([[a - b for a, b in zip(v, S[0])] for S in supports for v in S[1:]]).rank() == n
    )
    full = tuple(frozenset(range(len(S))) for S in supports)
    facets = set()
    # An independent set of differences may omit an entire equation.
    for sizes in product(*(range(len(S)) for S in supports)):
        if sum(sizes) != n - 1:
            continue
        choices = [
            combinations(range(len(S)), c + 1) if c else [()] for c, S in zip(sizes, supports)
        ]
        for ind in product(*choices):
            M = fmpz_mat(
                [
                    [a - b for a, b in zip(S[j], S[ii[0]])]
                    for S, ii in zip(supports, ind)
                    for j in ii[1:]
                ]
            )
            N, dim = M.nullspace()
            if dim != 1:
                continue
            v = [int(N[i, 0]) for i in range(n)]
            for sign in (-1, 1):
                normal = [x * sign for x in v]
                face = []
                low = 0
                for S, ii in zip(supports, ind):
                    vals = [dot(w, normal) for w in S]
                    m = min(vals)
                    if (ii and vals[ii[0]] != m) or vals.count(m) < 2:
                        break
                    low += m
                    face.append(frozenset(j for j, y in enumerate(vals) if y == m))
                else:
                    facets.add(tuple(face))
                    margin = min(dot(w, normal) for w in weights) - 6 * low
                    assert margin > 0
    faces = {full}
    for f in facets:
        for g in faces.copy():
            face = tuple(a & b for a, b in zip(f, g))
            if all(len(s) >= 2 for s in face):
                faces.add(face)
    return facets, sorted(tuple(tuple(sorted(i)) for i in face) for face in faces)


def check(name, variables, eq, weights):
    n = len(variables)
    equations = [Poly(cancel(t * f), *variables, domain="QQ") for f in eq]
    assert all(int(c.p) % p and int(c.q) % p for f in equations for c in f.coeffs())
    supports = [f.monoms() for f in equations]
    # We multiplied each equation by t to clear Laurent denominators.
    weights = [(i, j + 6 * len(eq), *w) for i, j, *w in weights]
    facets, faces = cones(supports, weights)
    names = ",".join(map(str, variables))
    unit = "*".join(map(str, variables))
    lines = [f"ring s={p},({names},v),dp;", "ideal h,j,w; matrix N;"]

    def term(coeff, exps):
        c = int(coeff.p) * pow(int(coeff.q), -1, p) % p
        return "*".join([str(c)] + [str(v) + "^" + str(e) for v, e in zip(variables, exps) if e])

    polys = [[term(c, ex) for ex, c in f.terms()] for f in equations]
    for i, face in enumerate(faces):
        h = ",".join("+".join(f[k] for k in s) for f, s in zip(polys, face))
        lines.append(f"h={h}; N=jacob(h); j=minor(N,{n - 2});")
        lines.append(f'w=std(h+j+ideal({unit}*v-1)); print("{i} "+string(reduce(1,w)));')
    lines.append("quit;")
    log = run(
        ["Singular", "-q", "--no-rc", "--random=1"],
        input="\n".join(lines) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    rows = [s for s in log.stdout.splitlines() if s and not s.startswith("//")]
    assert rows == [f"{i} 0" for i in range(len(faces))], rows[:8]
    print(name, len(facets), "relevant facets,", len(faces), "smooth face systems", flush=True)


def check_curve():
    from cyclic_prym_wave_nodal import critical, quotient
    from cyclic_prym_wave_transport import I, J, P

    F = J**2 - 157**2 * I**3
    assert F.gcd(F.derivative(1)) == F.gcd(I) == F.gcd(P) == 1
    H0, f = critical()
    _, _, _, values, _, _ = quotient(H0, f)
    assert (values - 4 + 157**2).gcd(f) == 1
    print("The level avoids all 37 critical values")


def transport():
    """Check whether the 25-dimensional space gives a horizontal section."""
    import cyclic_prym_wave_reconstruct as wave

    b = wave.a
    den = 81 * b**3 - 9 * b - 1
    level = wave.at(729 * b * b * (1 + 3 * b) ** 6 * (1 + 4 * b) * wave.reciprocal(den**3, 3), 3)
    assert int(level[0, 0, 0, 0]) == (4 - 157**2) % p
    _, M, D, _, _ = wave.op(2, wave.data(2), level)
    T = M[0, 0].inv()
    T1 = -T * M[1, 0] * T
    T2 = -T * (M[2, 0] * T + M[1, 0] * T1)
    assert int(M[0, 0].det()) == 958
    assert M[0, 0] * T2 + M[1, 0] * T1 + M[2, 0] * T == wave.nmod_mat(25, 25, p)
    L = 2 * T2 + wave.inv(8) * T1 - wave.inv(64) * T + D[0, 0] * T1 + D[1, 0] * T
    assert int(L.det()) == 741
    print("Component map determinant", M[0, 0].det(), "first derivative determinant", L.det())


if __name__ == "__main__":
    identities()
    check_curve()
    transport()
    for case in cases():
        check(*case)
