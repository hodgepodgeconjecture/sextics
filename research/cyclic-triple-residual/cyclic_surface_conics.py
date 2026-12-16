"""Exact label and conic checks for cyclic-surface-conics.md."""
from itertools import combinations, permutations
from collections import Counter
from math import prod

import sympy as sp

from cyclic_surface_periods import PROTECTED, EVEN, V
from small_denominator_bound import weight
from cyclic_veronese import M

KEY = (0, 1, 0, 3, 2, 0)
SLOTS = tuple(range(6))
SPLITS = (list(combinations(SLOTS, 2))
          +[I for I in combinations(SLOTS, 3) if 0 in I])


def complement(I):
    return tuple(i for i in SLOTS if i not in I)


def active(m, I):
    return sum(m[i] for i in I) == 6-len(I)


def word(m):
    return "".join(str(x) for x in m)


def line_pairs():
    masks = {I: tuple(m for m in EVEN if active(m, I)) for I in SPLITS}
    assert len(set(masks.values())) == 25
    assert [I for I in SPLITS if not masks[I]] == [(0, 1, 2)]
    assert KEY in PROTECTED and weight(KEY) == V
    detected = set(m for m in PROTECTED if any(active(m, I) for I in SPLITS))
    assert len(detected) == 67

    def match(m, I, K):
        return [n for n in masks[I] if all(n[i] == m[i] for i in K)]

    blocked = []
    for m in PROTECTED:
        if all(match(m, I, K) for I in SPLITS if active(m, I)
               for K in (I, complement(I))):
            blocked.append(m)
    assert KEY in blocked and len(blocked) == 12
    assert sum(weight(m) == V for m in blocked) == 8
    print("Both endpoint tests force zero for", " ".join(map(word, blocked)))
    for I in SPLITS:
        if active(KEY, I):
            print("".join(map(str, I)), len(masks[I]),
                  word(match(KEY, I, I)[0]), word(match(KEY, I, complement(I))[0]))


def conics():
    # Ambient monomials with one exponent >= 5 are in the Fermat
    # Jacobian ideal. Check every use of the other vanishing labels.
    u, v, T, x, y, w = axes = sp.symbols("u v T x y w")

    def killed(P, d):
        for i in range(d+1):
            m, = sp.Poly(P*x**i*y**(d-i), *axes).monoms()
            assert sum(m) == 6 and (max(m) >= 5 or m in EVEN)

    for P, d in [(1, 6), (v**2, 4), (v*T, 4), (u*v*w, 3), (w**3, 3)]:
        killed(P, d)
    for m in (v*x**5, v*y**5):
        killed(m, 0)

    z, r, U, W, a, b = sp.symbols("z r U W a b")
    def odd(P):
        return sp.rem(P, z**2-r, z).expand().coeff(z, 1)
    assert odd(z*(z+U)*(z+W)) == r+U*W
    assert odd((z+W)**3) == r+3*W**2

    def cub(t):
        return 3*t**5+10*t**3*r+3*t*r**2

    assert odd((z+U)**6) == 2*cub(U)
    phi = sp.Poly(a*cub(3*W)+b*cub(W), W, r)
    assert sp.linear_eq_to_matrix(phi.coeffs(), [a, b])[0].rank() == 2
    # Third partials of a cube of a squarefree binary quadratic give
    # four independent cubics after taking the quadratic to xy.
    polys = [sp.Poly(sp.diff(x**3*y**3, x, i, y, 3-i), x, y) for i in range(4)]
    assert sp.Matrix([[p.coeff_monomial(x**j*y**(3-j)) for j in range(4)]
                      for p in polys]).rank() == 4
    print("Smooth conic vanishing rows, odd terms and both ranks verified.")


def veronese():
    # Original ordered slots of M may be assigned to the six Fermat
    # coordinates arbitrarily. All three surviving trace factors matter.
    a, b, c, p, q = sp.symbols("a b c p q")
    g = a**6+b**6+c**6
    H = a*b*c**3*((1-p)*c**6+(2-p-q)*b**6)
    good = set()
    for i in range(13):
        for j in range(13-i):
            e = (i, j, 12-i-j)
            term = prod(z**r for z, r in zip((a, b, c), e))
            if sp.Poly(sp.rem(H*term, g, c), a, b, c).coeff_monomial(a**9*b**9*c**5):
                good.add(e)
    assert good == set(permutations((8, 2, 2)))

    def hits(indices, m):
        return tuple(sum(n*M[i][k] for n, i in zip(m, indices)) for k in range(3)) in good

    counts = Counter((any(hits(A, m) for m in EVEN),
                      any(hits(A, m) for m in PROTECTED)) for A in permutations(SLOTS))
    assert counts[False, True] == 0 and counts[False, False] == 72
    print("Veronese assignments (even, protected)", counts)


if __name__ == "__main__":
    line_pairs()
    conics()
    veronese()
