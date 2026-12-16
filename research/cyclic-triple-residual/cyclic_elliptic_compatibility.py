"""Check the seven equations and affine dimension bound in the companion note."""
from itertools import combinations
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from cyclic_elliptic_branch import POINTS, constraints, jets


def equations():
    m, a, b, c, h0, h1, h2, h3 = sp.symbols("m a b c h0 h1 h2 h3")
    x = sp.Symbol("x")
    order = (m, a, b, c, h3, h2, h1, h0)
    H = h0+h1*x+h2*x**2+h3*x**3
    f = sp.Poly(H*(a+b*x+c*x**2+x**3)**2, x)
    d0, d1, beta = (f.nth(8)-1)*2, f.nth(9)*2, 3*m
    alpha, t = sp.symbols("alpha t")
    # Reduce the three finite quadratics with a common correction.
    P = 4*(-3*beta**2*alpha + (d0+t*d1)*beta**3 + beta**4)-t*alpha**2
    alpha0 = 2*beta*(d0+beta)
    extra = m*h3-(d0+beta)**2
    assert not sp.Poly(P.subs(alpha, alpha0)-4*t*beta**2*extra,
                       *order, t, modulus=5).as_expr()
    eqns = [f.eval(i)-(i**4+m)**2 for i in (0, 1, -1)]
    eqns += [f.nth(5), f.nth(6)+f.nth(8)-2, f.nth(7)+f.nth(9), extra]
    return order, [sp.Poly(g, *order, modulus=5) for g in eqns]


def count(order, equations):
    points = np.indices((5,)*8, dtype=np.int64).reshape(8, -1)
    evaluate = sp.lambdify(order, [g.as_expr() for g in equations], "numpy")
    values = np.asarray(evaluate(*points)) % 5
    selected = points[:, ~values.any(axis=0)].T
    assert len(selected) == 7
    for row in selected:
        assert not constraints(np.r_[row[:4], row[4:][::-1]]).any()
    for params, _, _ in POINTS:
        assert any(tuple(row) == params[:4]+params[4:][::-1] for row in selected)
    print("Seven affine points over F_5, before open conditions.")


def boundary():
    """Remaining degenerate cases in cyclic-elliptic-four.md.

    Pad each system to eight variables with independent linear equations.
    """
    x, a, b, c, h1, h2, h3, t, l = sp.symbols("x a b c h1 h2 h3 t l")
    B = x**3+c*x**2+b*x+a
    G = l*(x**3-x)*(x-t)
    H = x*(h3*x**2+h2*x+h1)
    B1 = x**3+t*x**2+t**2*x+t**3
    data = [
        ((a,b,c,h3,h2,h1), H, B, 0, (1,-1)),
        ((a,b,c,h3,h2), (x**2-1)*(h3*x+h2), B, -1, (0,)),
        ((t,l,h3,h2,h1), H, B1, G, (1,-1)),
    ]
    for order, h, b0, g, marked in data:
        f = h*b0**2
        j = sp.Poly(f+g**2, x).nth
        eqns = [f.subs(x,i)-1 for i in marked]+[j(5), j(6)+j(8)-2, j(7)+j(9)]
        pad = sp.symbols("p:"+str(8-len(order)))
        assert 7 <= len(pad)+len(eqns) <= 8
        yield [sp.Poly(p, *(pad+order), modulus=5) for p in [*pad,*eqns]]


def leading(equations, exe, main=False):
    lines = [str(len(equations))]
    for g in equations:
        lines.append(str(len(g.terms())))
        for a, c in g.terms():
            lines.append(" ".join(map(str, [int(c) % 5, *a])))
    result = subprocess.run([exe], check=True, text=True, capture_output=True,
                            input="\n".join(lines)+"\n")
    M = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    assert len(M) == len(set(M))
    assert all(len(a) == 8 and min(a) >= 0 and 0 < sum(a) <= 15 for a in M)
    missing = [(i, j) for i, j in combinations(range(8), 2)
               if not any(a[i]+a[j] == sum(a) for a in M)]
    if not main:
        print("Boundary leading monomials", len(M), "uncovered pairs", missing)
        assert not missing
        return
    assert len(M) == 544 and missing == [(6, 7)]
    exponents = []
    for i in range(6):
        a = next(a for a in M if sum(a[:6]) == a[i] == 1)
        exponents.append(a[-2:])
    assert exponents == [(8, 3), (4, 2), (4, 3), (6, 4), (8, 3), (9, 5)]
    print("544 leading monomials through degree 15, uncovered pair", missing)
    print("Exponents multiplying the first six variables", exponents)


if __name__ == "__main__":
    jets()
    order, eqns = equations()
    count(order, eqns)
    src = Path(__file__).with_name("cyclic_elliptic_dimension.cpp")
    with TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/"dimension")
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", exe], check=True)
        leading(eqns, exe, main=True)
        for system in boundary():
            leading(system, exe)
