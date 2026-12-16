"""Arithmetic and degree checks for cyclic-surface-products.md.

Prepared with OpenAI Codex assistance.
"""
from collections import defaultdict
from itertools import product

import sympy as sp

from cyclic_surface_inertia import generators, names
from cyclic_surface_quadratic import CUTS, first, middle
from cyclic_surface_single import MOVES, label, match, word


def hits():
    assignment = match()
    inputs = first(assignment)
    curves = middle(assignment)
    chosen = {
        "04": {"131001": 1, "210102": 2, "021300": 4},
        "35": {"030300": 1, "100014": 5},
    }
    gen = generators()
    g = gen[names.index("CD")]
    for cut, cols in chosen.items():
        active = {}
        for y, chi in curves[CUTS[cut]].items():
            row = [word(x) for x in inputs if MOVES[0].get(
                tuple(b-a for a, b in zip(x, y)), 0)]
            if row:
                k = int(g @ chi % 6)
                assert k not in active
                active[k] = set(row)
        assert set(active) == set(cols.values())
        for pos, tests in chosen.items():
            for col, exponent in tests.items():
                assert label(col) in inputs
                assert {k for k, row in active.items() if col in row} == (
                    {exponent} if pos == cut else set())
        print(cut, "active modes", sorted(active), "columns", cols)
    x = label("210102")
    for cut, point in CUTS.items():
        rows = [y for y in curves[point] if MOVES[0].get(
            tuple(b-a for a, b in zip(x, y)), 0)]
        assert rows == ([label("313113")] if cut == "04" else [])
    g, c, d, h = [gen[names.index(j)] for j in ("CD", "C", "D", "AB")]
    assert (c+d+h == g+1).all()
    assert g.tolist() == [0, 1, 0, 0, 0, 0]
    assert h.tolist() == [1, 0, 0, 0, 0, 0]
    for p in "ABCD":
        slots = list(gen[names.index(p)].nonzero()[0])
        assert len(slots) == 3
        for scaling in (c, d):
            own = (scaling == gen[names.index(p)]).all()
            assert int(scaling[slots].sum()) == (3 if own else 1)
        assert int(g[slots].sum()) == int(p in "CD")
        assert int(h[slots].sum()) == int(p in "AB")


def fourier():
    assert all({(a+j) % 6 for a in (0, 2, 4)} - set(range(4)) for j in range(6))
    assert {a for a in (0, 1, 3) if (a+1) % 6 in (0, 1, 3)} == {0}
    # For a primitive sixth root, 3 modulo 7, these are the two missing modes.
    assert {pow(3, j, 7) for j in range(6)} == set(range(1, 7))
    assert all(sum(pow(3, j*(a+b), 7) for j in range(6)) % 7 == 0
               for a, b in product(range(4), (1, 2)))
    # Off-diagonal coefficient of A2*A3 - A1*A4 at two different radicals.
    t, v = sp.symbols("t v")
    pair = t**2*v**3+t**3*v**2-t*v**4-t**4*v
    assert sp.expand(pair+t*v*(t+v)*(t-v)**2) == 0
    assert pair.subs({t: 1, v: 3}) % 7
    # Exact polynomial remainders in the degree-two cases.
    def rem(a):
        return sp.rem(a, t**6-1, t).expand()

    x, y, u = sp.symbols("x y u")
    square = rem((x+y*t+u*t**3)**2)
    assert square.coeff(t, 2) == y**2 and square.coeff(t, 3) == 2*x*u
    assert rem(t**2*t**6) == t**2
    f = (x-y*t**2)**2
    e = rem((1+u*t+t**2)*f)
    assert sp.expand(e-e.subs(t, -t)-2*u*t*f) == 0
    for j, delta in ((2, 0), (3, 1)):
        for k in range(6):
            S = [i for i in range(2, 13) if (i-j+1+delta+k) % 6 == 0]
            assert min(S) == 7-k
    print("Coordinate weights, residue supports and radical determinant checked")


def radical_norm():
    """Eliminate the six square roots by successive conjugate products."""
    zeta = sp.exp(sp.pi*sp.I/3)
    ring = sp.QQ.algebraic_field(zeta).poly_ring("u")
    u = ring.gens[0]
    root = ring.from_sympy(zeta)
    assert root**2 == root-1
    ts = [root**j for j in range(6)]
    squares = [1+u*t for t in ts]
    # Bit i means one copy of sqrt(1 + u*t_i).
    coeffs = {(1 << i)+(1 << j): -t*v*(t+v)*(t-v)**2
              for i, t in enumerate(ts) for j, v in enumerate(ts) if i < j}
    for pos in range(6):
        out = defaultdict(lambda: ring.zero)
        for i, a in coeffs.items():
            for j, b in coeffs.items():
                c = -a*b if j & (1 << pos) else a*b
                for k in range(6):
                    if (i & j) & (1 << k):
                        c *= squares[k]
                out[i ^ j] += c
        coeffs = {i: a for i, a in out.items() if a}
        assert not any(i & (1 << pos) for i in coeffs)
    assert coeffs == {0: 2**64*3**56*u**64}
    print("All 64 sign choices have product 2^64 * 3^56 * u^64")


def degrees():
    r, l, z, n, a, alpha, beta = sp.symbols("r l z n a alpha beta")
    # Before adding Gamma the fiber divisor has twelve weights 1 and six beta.
    defect = 3*(42-2*(12+6*beta))-(-30+8*(12+6*beta)-6*(12+6*beta**2))
    assert sp.expand(defect-(60-84*beta+36*beta**2)) == 0
    k = 3*r-l-2
    b = 12+6*beta*l
    euler_change = alpha*(k-z-2*n+b)+alpha**2*n
    square_change = 2*alpha*(k+b)-alpha**2*z
    log = sp.cancel((defect+3*euler_change-square_change)/alpha)
    Q = sp.Rational
    cases = [(Q(3, 4), 1, 4, 12*r+20*l+104-9*z-15*n),
             (Q(2, 3), Q(4, 9), 3, 9*r+5*l+164-7*z-12*n),
             (Q(1, 2), Q(3, 4), 2, 6*r+7*l+89-5*z-9*n)]
    for x, y, scale, target in cases:
        assert sp.expand(scale*log.subs({alpha: x, beta: y})-target) == 0
    L, M, N = [row[-1] for row in cases]
    adj = 3*r-l-2*n-z
    assert sp.expand(M+5*adj) == 24*r+164-12*z-22*n
    assert sp.expand(L+20*adj) == 72*r+104-29*z-55*n
    assert max(-100+14*i for i in range(7)) < 0  # 12 deg B' / 216
    # Nonnegative expressions in the hypothetical cases simplify as follows.
    # C,D: weight three, l>=1 or l<=1.
    assert sp.expand(M+5*adj+12*(z-2*r-14+n)) == -4-10*n
    assert sp.expand(L+6*adj+15*(z-2*r-9+n)) == -31+14*l-12*n
    # A,B: weight three and then the forced weight two.
    assert sp.expand(L+20*adj+29*(z-(8*r+22+a)/3+n)) == (
        -Q(16, 3)*r-Q(326, 3)-Q(29, 3)*a-26*n)
    low = z-(5*r+a+64)/3+3*n
    assert sp.expand(L+9*low) == -3*r+20*l-3*a-88+12*n
    assert 20-3*2-88+12*6 < 0
    high = z-r-2*l-a-23+3*n
    assert sp.expand(N+Q(3, 2)*low+Q(7, 2)*high) == 6*n-4*a-Q(47, 2)
    assert max(6*i-4*(2+max(0, i-4)) for i in range(7)) == 20 < Q(47, 2)
    print("Three weighted logarithmic inequalities and all degree contradictions checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    hits()
    fourier()
    radical_norm()
    degrees()
