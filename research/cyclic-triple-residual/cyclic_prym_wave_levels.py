"""Level constructions for the nonic projection. Prepared with OpenAI Codex assistance."""

from itertools import combinations
from math import prod

from flint import nmod_poly
from sympy import QQ, cancel, symbols
from sympy.polys.rings import ring

from cyclic_prym_wave_nonic import PRIME, discriminant, reduce_mod


def model():
    # Keep a primitive ninth root formal, with all nine translates.
    S, z, w, t, C, X = ring("z w t C X", QQ)
    phi = z**6 + z**3 + 1
    for move in (0, 1):
        roots = [z**i for i in range(9)]
        shifts = [move * (i * X + i**2) for i in range(9)]
        factors = [w - r * t - shift for r, shift in zip(roots, shifts)]
        B = C + prod(factors)
        if not move:
            assert (B - C - w**9 + t**9) % phi == 0
        terms = []
        for r, f in zip(roots, factors):
            H = prod(g for g in factors if g != f)
            m = (H.diff(t) + r * H.diff(w)) % phi
            assert (B.diff(t) + r * B.diff(w) - f * m) % phi == 0
            assert m.degree(w) == 7
            terms.append(m)
        for j in range(7):
            m = sum(r**(8-j) * col for r, col in zip(roots, terms)) % phi
            assert m.degree(w) <= (6 if j else 7)
            if not move:
                assert m == 81 * w**(7-j) * t**j
    print("Nine moving factors and seven Fourier combinations OK")


def radial():
    x, w, b, c, d = symbols("x w b c d")
    K = w**6 + b * x**6 * w**3 + c * x**12
    M = x**3 * w**3 * (b * w**3 + 2 * c * x**6)
    P = w**3 * K + d
    h = x**3 * (b * w**3 + 2 * c * x**6) / (18 * K)
    assert cancel((x * h).diff(x) + (2 * w * h).diff(w)) == 0
    assert cancel(x * h * P.diff(x) + 2 * w * h * P.diff(w) - M) == 0


def faces():
    # Use the exact protected polynomial, including k=5/7.
    D, Dn, (x, a, t), w = discriminant()
    L = D.coeff_wrt(w, 9)
    b = D.coeff_wrt(x, 6).coeff_wrt(w, 6)
    c = D.coeff_wrt(x, 12).coeff_wrt(w, 3)
    assert b * t**6 * (a - 1) == -L * (a + 36 * t**6 - 1)
    assert c * t**6 * (a - 1)**3 == 27 * L * (a + 4 * t**6 - 1)**2
    for poly, degree in ((D - L*w**9 - b*x**6*w**6 - c*x**12*w**3, 18),
                         (Dn - b*w**6 - 2*c*x**6*w**3, 12)):
        assert max(m[0] + 2*m[3] for m in poly) < degree
    assert D.degree(x) == 12
    assert D.coeff_wrt(x, 12) == -432*w*((1-a-4*t**6)*w - a**2)**2
    assert D.coeff_wrt(x, 11) == D.coeff_wrt(x, 10) == 0

    value = D.evaluate(6, 0).evaluate(5, 0).evaluate(4, 0).evaluate(2, 3).evaluate(1, 38)
    data = [[0] * 10 for i in range(19)]
    for (i, j), coeff in value.items():
        data[18-i-2*j][j] = reduce_mod(coeff)
    F = [nmod_poly(row, PRIME) for row in data]
    return [g/F[0][9] for g in F]


def branches(F):
    e = nmod_poly([0, 1], PRIME)
    p0 = e**9 + 699*e**6 + 605*e**3
    assert F[0] == p0
    slow = [nmod_poly([int(F[l-2*j][j]) for j in range(l//2+1)], PRIME)
            for l in (6, 9)]
    assert slow[0] == 605*e*(e-674)**2
    assert int(slow[1](0)) == 790 and int(slow[1](674)) == 496
    assert slow[0].gcd(slow[1]).degree() == 0

    rows = []
    for r, mult in F[0].roots():
        if mult > 1:
            assert not r and mult == 3
            continue
        assert r
        v = e*0 + r
        for i in range(1, 5):
            coeff = sum(g(v)[i-j] for j, g in enumerate(F[:i+1]))
            v -= e**i * (coeff / p0.derivative()(r))
        # Independently substitute in the full scaled polynomial.
        assert not sum(e**j * g(v) for j, g in enumerate(F)) % (e**5)
        rows.append(tuple(int(v[j]) for j in range(5)))
    rows.sort()
    assert len(rows) == 6
    for row in rows:
        print(*row)
    assert all(sum(row[j] for row in rows) % PRIME == 0 for j in (3, 4))
    for j in (3, 4):
        hits = [part for i in range(1, 6) for part in combinations(rows, i)
                if all(sum(row[k] for row in part) % PRIME == 0 for k in range(3, j+1))]
        assert len(hits) == (2 if j == 3 else 0)
    print("Slow coefficients 790 and 496, trace survivors 2 then 0")


if __name__ == "__main__":
    model()
    radial()
    branches(faces())
