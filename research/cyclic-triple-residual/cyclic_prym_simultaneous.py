"""Four simultaneous elliptic coordinates. Python 3.10+, SymPy, python-flint.

Prepared with OpenAI Codex assistance. Run from the repository root.
"""
from fractions import Fraction
from itertools import product

import sympy as sp

from cyclic_prym_root_lines import check_input, equation


POINT = [1, 1, 4, 11, 4]
LINES = [([2, 1, 4, 9, 4], 2), ([5, 4, 1, 6, 1], 1),
         ([1, 12, 2, 10, 1], 12), ([1, 9, 3, 3, 9], 3)]


def degree():
    # Push first along P(1 + Sym^3 U^*), with projective lines convention.
    u, v, h, t = sp.symbols("u v h t")
    sec = sp.Poly(sp.prod(2*h+i*u+(6-i)*v for i in range(7)), h)
    chern = sp.Poly(sp.prod(1+(i*u+(3-i)*v)*t for i in range(4)), t)
    segre = [sp.Integer(1)]
    for i in range(1, 4):
        segre.append(-sum(chern.nth(j)*segre[i-j] for j in range(1, i+1)))
    cycle = sp.expand(sum(sec.nth(i+4)*segre[i] for i in range(4)))
    assert cycle == 240*(u**3+v**3) + 1488*(u**2*v+u*v**2)
    val = sp.expand(6*(u+v)*(u*u+u*v+v*v)*cycle*(u-v)).coeff(u, 4).coeff(v, 3)
    assert val == 8928
    push = int(3*val) // 6
    total = Fraction(3*push+6*3*120, 18)
    assert total == 864 and (total-1)/119 == Fraction(863, 119)
    print("discriminant", val, "total relative degree", total,
          "distinct labels", (total-1)/119)


def patterns():
    # i=0 is fixed. Exchange j,l and permute all the other letters.
    reps = set()
    for k, j, l in product(range(4), repeat=3):
        if 0 in (j, l) or j == l:
            continue
        kind = 0 if k == 0 else 1 if k in (j, l) else 2
        reps.add(kind)
    assert reps == {0, 1, 2}
    print("three index patterns")


def jets():
    # Coefficients, independently of the value-row interpolation at the root.
    p = 13
    b = sp.symbols("b:5")
    d = sp.symbols("d:5")
    c, z = sp.symbols("c z")
    f = equation([b[j]+z*d[j] for j in range(5)], z+c*z**3, 5*pow(7, -1, p) % p)
    logs, grads, values, minors = [], [], [], []
    unit = sp.eye(5)[1, :]
    for direction, val in LINES:
        sub = dict(zip(b+d+(c,), POINT+direction+[val]))
        assert sp.Poly(f.subs(sub), z, modulus=p).is_zero
        cols = [sp.Poly(f.diff(t).subs(sub), z, modulus=p) for t in b+d+(c,)]
        jac = sp.Matrix([[poly.nth(j) for poly in cols] for j in range(7)]) % p
        normal = jac[0, :5]
        assert list(normal) == [6, 9, 6, 6, 3]
        a = jac[1:, 5:]
        minors.append(int(a.det() % p))
        der = -a.inv_mod(p)*jac[1:, :5] % p
        # d log a and dG, G = P(d)/(3C) - P(b)
        logs.append(-pow(6*val, -1, p)*der[5, :] % p)
        r = pow(3*val, -1, p)
        values.append((direction[1]*direction[2]*r-POINT[1]*POINT[2]) % p)
        grads.append((r*(direction[1]*der[2, :] + direction[2]*der[1, :]
                         - direction[1]*direction[2]*pow(val, -1, p)*der[5, :])
                      - POINT[1]*sp.eye(5)[2, :] - POINT[2]*unit) % p)
        assert (logs[-1]*sp.Matrix(POINT))[0] % p == 1
        assert (grads[-1]*sp.Matrix(POINT))[0] % p == 2*values[-1] % p
    # Evaluation rows after subtracting the constant row.
    scale = sp.Matrix([[n**j for j in range(1, 7)] for n in range(1, 7)]).det()
    assert [int(scale*a % p) for a in minors] == [4, 10, 1, 11]
    test = sp.Matrix.vstack(normal, unit, *(a-logs[0] for a in logs[1:]))
    assert test.det() % p == 11
    print("evaluation minors 4 10 1 11, logarithmic ratio determinant 11")

    diff = sp.Matrix(LINES[1][0])-sp.Matrix(LINES[0][0])
    assert (normal*diff)[0] % p == 0
    l1, l2, l3, g = [(r*diff)[0] % p for r in logs[:3]+grads[:1]]
    assert [l1, l2, l3, g, values[0]] == [8, 8, 11, 1, 1]
    motion = 3*(l3-l2) % p
    error = (g+values[0]*(2*l3+l2-l1)) % p
    assert (motion, error) == (9, 10)
    print("normalized motion", motion, "closedness error", error)


if __name__ == "__main__":
    check_input()
    degree()
    patterns()
    jets()
