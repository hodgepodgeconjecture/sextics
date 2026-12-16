"""Finite arithmetic for the trigonal classification on Hermitian tangent planes."""
from collections import Counter
from itertools import product

import numpy as np
import sympy as sp

from cyclic_quartic_double import mul, power as binary_power, rank
from cyclic_quartic_odd import candidates, gram, split, value
from cyclic_quartic_radical import flags, inverse, neg, plus, pw, times
from cyclic_quartic_radical_lift import (INV, at_marks, plus as add625,
                                         power as pow625, times as mul625)
from cyclic_quartic_skew import coefficients, polar, proportional, support


def involutions():
    """The six points of P^1(F_5) in affine order with infinity last."""
    group = set()
    for a, b, c, d in product(range(5), repeat=4):
        if (a*d-b*c) % 5:
            def image(x, y):
                u, v = (a*x+b*y) % 5, (c*x+d*y) % 5
                return u*pow(v, -1, 5) % 5 if v else 5
            group.add(tuple(image(i, 1) for i in range(5))+(image(1, 0),))
    assert len(group) == 120
    pts = range(6)
    fixed_free = [g for g in group if all(g[x] != x and g[g[x]] == x for x in pts)]
    assert len(fixed_free) == 10
    tau = fixed_free[0]
    pairs = [frozenset([x, tau[x]]) for x in pts if x < tau[x]]
    orbit = {tuple(frozenset(g[x] for x in pair) for pair in pairs) for g in group}
    assert len(orbit) == 60
    print('All 60 ordered triples of pairs from fixed-point-free involutions are equivalent.')


def representatives(rows, e):
    """Return a skew frame, and check representatives for the special fibers."""
    A = np.array([e, 1, 0, 0])
    C = np.array([0, 0, -e, 1]) % 5
    L = np.array([1, 1 if e == 2 else 4])
    cube = binary_power(L, 3)
    assert proportional(cube, (C+3*A) % 5)
    found = {}
    for row in rows:
        if row[3] < 0:
            continue
        h = gram(row, row[3])
        if rank(h) != 2:
            continue
        data = split(row, h)
        z, l, p, v, g = data
        if np.any(l != L):
            continue
        assert rank(np.stack([A, C, p, v])) == 2
        if g[0, 0] == 0:
            name, = [name for name, w in zip(('A', 'C', 'triple'), (A, C, cube))
                     if proportional(v, w)]
            found[name] = data
        elif value(v, int(L[1])) == 0:
            # The other mark, away from the root of L.
            assert value(v, -int(L[1])) != 0
            assert sum(x == y == 0 for x, y in zip(*at_marks(z, p, v)[:2])) == 1
            found['other mark'] = data
    assert set(found) == {'A', 'C', 'triple', 'other mark'}
    return found['A']


def aligned(data):
    """At h proportional to the second linear form, check all four square roots."""
    z, l, p, v, g = data
    k = next(c for c in range(1, 5)
             if not np.any((mul(p, p)-z-c*mul(v, v)) % 5))
    vm, jm, zm = at_marks(z, p, v)
    assert np.all(zm) and np.all(vm)
    um = times(inverse[k], plus(jm, neg[times(2, zm)]))
    signs = np.array(list(product([1, 4], repeat=4)))
    squares = pow625(np.arange(625), 2)
    count = 0
    for q in range(5, 25):
        # h=W-q U, T_1 proportional to W-q^5 U.
        a = pw(q, 5)
        h2 = plus(jm, neg[times(2, q, vm)], times(q, q, um))
        if np.any(h2 == 0):
            continue
        t2 = plus(jm, neg[times(2, a, vm)], times(a, a, um))
        ht = plus(jm, neg[times(plus(q, a), vm)], times(q, a, um))
        target = times(ht, t2)
        roots = np.argmax(squares[None, :] == target[:, None], axis=1)
        assert np.array_equal(squares[roots], target)
        # The difference quotient between the two sheets is the same
        # constant on both marked fibers for a section of 3K.
        ratios = mul625(roots, INV[zm])
        test = add625(*(mul625(ratios[i], signs[:, i]) for i in range(4)))
        assert np.all(test != 0)
        count += 1
    assert count == 18
    return count


def double_directions():
    n, a, b = flags()
    beta, chi, delta, omega = coefficients(n, a)
    possible = (beta == 0) & (chi == 0) & (polar(n, a, b) == 0) & (delta == 0) & (omega == 0)
    assert support(n[possible]) == Counter(vx=120, xy=6)
    print('The nonisotropic double-root test only leaves the two exceptional supports.')


def pencil(e):
    """Remainders in k(r)[t] for the fixed and moving tests at order 25."""
    t, r = sp.symbols('t r')
    A, C = t+e, t**2*(t-e)
    v = C+r*A
    d = 1-t**2

    def mod5(x):
        return sp.Poly(x, t, r, modulus=5).is_zero

    def col(x):
        rem = sp.rem(x, v, t)
        return sp.Matrix([sp.expand(rem).coeff(t, i) for i in range(3)])

    assert mod5(sp.rem(d**2, v, t)-(r+1-2*e*r*t+(2-r)*t**2))
    u, w = col(d**3), col(t*d**3)
    n = sp.Matrix.hstack(u, w, col(A*t**2)).det()
    m = sp.Matrix.hstack(u, w, col(A*d**2)).det()
    assert mod5(n-2*e*(r+2)**2*(r**2-2*r-1))
    assert mod5(m+2*e*(r-2)**2*(r+2)**2)
    assert not mod5(m.subs(r, 0))


if __name__ == '__main__':
    involutions()
    double_directions()
    rows = candidates()
    total = 0
    for e in (2, 3):
        seed = representatives(rows, e)
        total += aligned(seed)
        pencil(e)
    print('Both cubic pencils and all special representative types verified.')
    print('No marked values pass for any of the 36 aligned choices away from the marks.')
    print('Both remainder tests and both pairs of determinant identities verified over F_5.')
