"""Replay the local orders, two signs, and the six-component example.

Requires Python 3.10 or later and SymPy. All tests are in characteristic zero.
"""

from collections import Counter
from itertools import product
from math import comb

import sympy as sp


def orders():
    # c = v(delta-P^3), a = v(Lambda_0), p = v(P), d = v(delta).
    # A possible cancellation is allowed only if d = 3p.
    checked = 0
    for d, p in product(range(37), repeat=2):
        for excess in range(19 if d == 3*p else 1):
            c = min(3*p, d) + excess
            for a in (5*d//6, 5*d//6 + 1, 5*d//6 + 11):
                order = 2*p + a - d
                if c > d:
                    assert order >= d//2
                    assert order + c - d >= c//2
                # ord of a top form is measured after the Jacobian.
                for w in range(-2, 41):
                    e = 2 if c % 2 else 1
                    assert (w >= c//2) == (e*(w+1)-1-e*c//2 >= 0)
                # Compare with the three-space formula. Use local frames
                # delta, -P^3 and C. Test a rational top form alpha at
                # orders w in the multiplier h alpha, h=P^2/sqrt(C).
                base = min(d, 3*p)
                lim = max((m*v + (6-m)*base - d)//6
                          for m, v in ((2, 3*p), (3, c), (1, d)))
                assert lim - 3*p == c//2 - 2*p
                checked += 1
    print("Order and rounding cases", checked)


def characters():
    for lam, eps in product(range(6), (0, 3)):
        x = -2*lam
        y = -3*lam+eps
        eta = x-y
        assert (eta-lam-eps) % 6 == 0
        assert (lam-eta) % 6 == eps
        assert (-lam+eta) % 6 == eps
        assert (lam+2*x-y) % 6 == eps
    print("Both products have the double-cover sign for all 12 actions")


z, s = sp.symbols("z s")
phi = z**4 + 2*s*z**2 + 1
psi = z**4 - 2*s*z**2 + 1
q = z*(z**4-1)
two_thirds = sp.Rational(2, 3)


def mod_s(expr):
    return sp.rem(sp.expand(expr), s**2+3, s)


def identities():
    assert mod_s(phi**3-psi**3-12*s*q**2) == 0
    assert mod_s(two_thirds*psi*sp.diff(q, z)-q*sp.diff(psi, z)
                 + two_thirds*phi**2) == 0
    d, r = sp.symbols("d r")
    delta = (d*psi)**3 + q**2*r
    # Strip off rho / (delta sqrt(r)) in the elliptic differential.
    dz = (-sp.diff(d*psi, z)*delta + d*psi*sp.diff(delta, z)/3)/q
    assert mod_s(sp.cancel(dz + two_thirds*d*phi**2*r)) == 0
    assert mod_s(delta - (d*phi)**3 - q**2*(r-12*s*d**3)) == 0
    rho, b, p = sp.symbols("rho b p", nonzero=True)
    x, y = -p/rho**2, b/rho**3
    assert sp.cancel((y**2-1-x**3)*rho**6 - (b**2-rho**6+p**3)) == 0
    assert sp.cancel(rho*x**2/y - p**2/b) == 0
    print("Cubic, differential and principal part identities agree")


def reverse(f, deg):
    return sp.cancel(z**deg*f.subs(z, 1/z))


def local(f, deg, root, order=0, top=False):
    if root is None:
        f = (-1 if top else 1)*reverse(f, deg)
        root = 0
    return sp.expand(sp.diff(f, z, order).subs(z, root))


def coefficients(expr):
    # Split over Q(i) in the basis 1,s.  The roots +/-i in z
    # are independent of the primitive cube roots used for the phases.
    expr = mod_s(expr)
    return expr.subs(s, 0), expr.coeff(s, 1)


def phase_tests():
    roots = [0, None, 1, -1, sp.I, -sp.I]
    omega = (-1+s)/2
    # Function sections have no sign on changing chart. Top forms do.
    values = sp.Matrix([[local(z**i, 4, a) for i in range(5)] for a in roots])
    jets = values.col_join(
        sp.Matrix([[local(z**i, 4, a, 1) for i in range(5)] for a in roots]))
    top = sp.Matrix([[local(z**i, 4, a, top=True) for i in range(5)] for a in roots])
    assert values.rank() == jets.rank() == top.rank() == 5
    # Left kernels test both augmented ranks, using exact arithmetic.
    tests = [sp.Matrix.hstack(*matrix.T.nullspace()).T
             for matrix in (values, jets, top)]
    slopes = [local(q, 6, a, 1) for a in roots]
    assert all(slopes)
    residue = sp.Matrix([[1/a for a in slopes]])
    assert residue*top == sp.zeros(1, 5)
    assert not (residue*sp.Matrix(slopes)).is_zero_matrix

    # Apply the tests to individual summands before the enumeration.
    contributions = {}
    for i, a in enumerate(roots):
        for power in range(3):
            left = sp.zeros(12, 2)
            right = sp.zeros(6, 2)
            for j in range(2):
                left[i+6*j, :] = sp.Matrix([coefficients(
                    omega**power*local(phi, 4, a, j))])
            # Lambda_0/P_+ = -2 phi/3 and the new ratio is omega^(-power).
            right[i, :] = sp.Matrix([coefficients(
                -two_thirds*omega**((3-power) % 3)*local(phi, 4, a, top=True))])
            contributions[i, power] = [k*m for k, m in
                                       zip(tests, (left[:6, :], left, right))]
    count = Counter()
    admissible = []
    for exps in product(range(3), repeat=6):
        ok = tuple(all(sp.expand(sum(contributions[i, h][j][row, col]
                                    for i, h in enumerate(exps))) == 0
                       for row, col in product(range(k.rows), range(2)))
                   for j, k in enumerate(tests))
        count[ok] += 1
        if ok[1]:
            admissible.append((exps, ok[2]))

    minus = (0, 0, 2, 2, 1, 1)
    for a, power in zip(roots, minus):
        for j in (0, 1):
            assert mod_s(local(psi-omega**power*phi, 4, a, j)) == 0
        # In the local chart this is precisely 2/3 of the local slope.
        assert mod_s(-local(phi, 4, a, top=True)*omega**((3-power) % 3)
                     - local(q, 6, a, 1)) == 0
    assert ((0,)*6, True) in admissible and (minus, False) in admissible
    assert sum(count.values()) == 729
    assert sum(n for test, n in count.items() if test[0]) == 90
    assert set(admissible) == {((k,)*6, True) for k in range(3)} | {
        (tuple((h+k) % 3 for h in minus), False) for k in range(3)}
    print("Phase table (quartic values, quartic jets, top form values)",
          sorted(count.items()))
    print("Jet solutions and extension flags", admissible)
    print("Independent obstructions for n=5", comb(3*5-1, 2))


if __name__ == "__main__":
    orders()
    characters()
    identities()
    phase_tests()
