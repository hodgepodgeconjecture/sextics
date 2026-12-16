"""Eliminate the simple-branch charts in cyclic-elliptic-separate.md.

Input systems are generated in characteristic five. Only the two last
variables in each order may be divided out by the C++ calculation.
"""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import sympy as sp

from cyclic_elliptic_drop import check_identity
from cyclic_elliptic_infinity import multiplication


x, z, s, t, K, P, G, c, d, b, a, r, v = sp.symbols("x z s t K P G c d b a r v")


def part(f, g):
    return sp.div(f, g, x)[0].expand()


def coeff(f, i):
    return sp.Poly(f, x).nth(i)


def system(case):
    repeated = case == "repeat"
    if repeated:
        order = (s, K, P, G, z, t, c)
        m, n = x-1, x**2+x
        Q, D, scale = x+s, t, -t**2
    else:
        assert case in ("signs", "zero")
        order = (s, t, K, P, G, d, b, a, c)
        o = int(case == "zero")
        n = x-o
        m = part(x**3-x, n)
        Q, D, scale = x**2+s*x+t, d*x+b, a
    assert (m*n-x**3+x).expand() == 0
    k = P*Q+D
    h = G-2*P
    H, R = c*x+K+(h+P)*P, r*x+v
    S = Q*((c+G)*x+K+G*P)+2*(x+P)*D+part(D**2, Q)
    A = scale*part(x**4, n)-S
    J = n*(A*Q+k**2+2*x*k*Q+(H+h*x)*Q**2)-scale*x**4*Q
    assert sp.degree(J, x) <= sp.degree(m, x)

    # Polynomial part of the w coefficient after removing (k/Q)J and
    # dividing by n, up to -D^3/Q, which cannot affect the tested powers.
    X = (Q**2*(R+(x+P)*(c*x+K))+Q*D*((c-G)*x+K-G*P)
         -(x+G+P)*D**2-c*part(m*x**5, n))
    N = (n*(A**2+4*R*Q*(G*Q+2*D))-2*scale*x**4*A
         +4*scale**2*m*x**3-((c+G)**2-scale**2)*m*x**5)
    # Test the high X calculation before taking coefficients. Xraw and
    # J use the scale a^2. The scalar N uses 4a^2.
    Xraw = (n*(A*k+(x-h)*k**2+2*H*k*Q+(R+x*H)*Q**2)
            - scale*x**4*k-c*m*x**5)
    check = (Q*Xraw-k*J-n*Q*X+n*D**3
             + c*Q*sp.rem(m*x**5, n, x))
    assert check.expand() == 0
    j = int(sp.degree(m, x))
    assert sp.degree(X, x) == 2*j+1 and sp.degree(N, x) == 4+j
    r0 = r-coeff(X, 2*j+1)
    v0 = (v-coeff(X, 2*j)).subs(r, r0)
    assert not (r0.free_symbols | v0.free_symbols) & {r, v}

    def reduced(g):
        return sp.Poly(g.subs(v, v0).subs(r, r0), *order, modulus=5)

    assert reduced(coeff(X, 2*j+1)).is_zero and reduced(coeff(X, 2*j)).is_zero
    if repeated:
        # The omitted third point on the fiber is (1,z).
        F = (z+x)*(z**2+h*z-H)-R
        V = A+2*(x+z)*(k+Q*(z+h))
        eq = [F.subs(x, 1), V.subs(x, 1)]
    else:
        L = A+2*Q*(c*x+K)-2*G*D
        B = 2*Q*R-(x+P)*A
        eq = []
        for g in (Q*L-2*D**2, Q*B-D*A):
            rem = sp.rem(g, m, x)
            eq.extend([coeff(rem, 1), coeff(rem, 0)])
    eq.extend([coeff(X, 2*j-1), coeff(X, 2*j-2)])
    eq.extend(coeff(N, i) for i in range(4+j, 1+j, -1))
    if not repeated:
        # A consequence at the two marks because Q is nonzero there.
        assert (A*(Q*L-2*D**2)-2*D*(Q*B-D*A)-Q*(A*L-2*D*B)).expand() == 0
        eq.extend((A*L-2*D*B).subs(x, i) for i in (1, -1, 0) if i != o)
    out = [reduced(g) for g in eq]
    assert all(not g.is_zero and g.total_degree() <= 6 for g in out)
    if repeated:
        # The positive sign of the eighth-root example.
        assert all(g.eval([-1, 4, 3, 0, 2, 3, -1]) == 0 for g in out)
    return out


def serialize(system):
    lines = [str(len(system))]
    for f in system:
        lines.append(str(len(f.terms())))
        for exps, value in f.terms():
            lines.append(" ".join(map(str, [int(value) % 5, *exps])))
    return "\n".join(lines)+"\n"


def run(case, exe):
    data = serialize(system(case))
    check = subprocess.run([exe], input=data, capture_output=True, text=True, check=True)
    counts = [tuple(map(int, line.split())) for line in check.stdout.splitlines()]
    assert len(counts) == 8
    expected = {"repeat": 68, "signs": 344, "zero": 275}
    assert counts[-1][-1] == expected[case]
    print(case, "degree, pivots, remaining monomials", counts[-1], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=["signs", "zero", "repeat"])
    args = parser.parse_args()
    check_identity()
    multiplication()
    src = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as folder:
        exe = str(Path(folder)/"eliminate")
        for repeated in (True, False):
            cases = ["repeat"] if repeated else ["signs", "zero"]
            if args.case:
                cases = [name for name in cases if name == args.case]
            if not cases:
                continue
            flags = ["-DREPEATED"] if repeated else []
            subprocess.run(["g++", "-O3", "-std=c++17",
                            *flags, str(src), "-o", exe], check=True)
            for name in cases:
                run(name, exe)
