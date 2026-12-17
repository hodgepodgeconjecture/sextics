"""Signed orders in the two multiplier ideals and the moving coefficient.

Run with SymPy. Prepared with OpenAI Codex assistance.
"""

from itertools import product
from math import lcm

import sympy as sp


def check_orders():
    count = 0
    for left, right in product(range(31), repeat=2):
        base = min(left, right)
        for extra in range(14 if left == right else 1):
            delta = base + extra
            part = 5*delta//6
            low_left = (2*left+3*base)//6
            low_right = (3*right+2*base)//6
            both = (2*left+3*right)//6
            assert max(low_left, low_right) == both
            assert min(low_left, low_right) == 5*base//6 <= part
            if right > delta:
                assert right > left and delta == left
                assert right - delta + part >= both == low_right
            else:
                assert right <= left and both == low_left
            assert low_left >= left//3 and low_right >= right//2
            # Clear rational orders by the simultaneous root indices.
            ram = lcm(3 if left % 3 else 1, 2 if right % 2 else 1)
            for v in (both-1, both, both+1):
                up = ram*(v+1)-1 - ram*left//3 - ram*right//2
                assert (v >= both) == (up >= 0)
            # Independently compare the three-subspace bounds:
            # A_0=-L, A_-=C, A_infty=delta, common order base.
            # The form before taking these bounds is -beta or
            # (-L/delta)Lambda_0 + beta in local trivializations.
            assert base == min(left, right, delta)
            low0 = (2*left+4*base-delta)//6
            low1 = (3*right+3*base-delta)//6
            low2 = (delta+5*base-delta)//6
            assert max(low0, low1, low2) == both
            count += 1
    print("Valuation triples with and without cancellation", count)


def dup_and_motion():
    x, y = sp.symbols("x y")
    tangent = 3*x**2/(2*y)
    double_x = (tangent**2 - 2*x).subs(y**2, 1+x**3)
    a0, b0 = 4*(1+x**3), x*(x**3-8)
    q0 = x**6+20*x**3-8
    assert sp.cancel(double_x-b0/a0) == 0
    assert sp.expand(a0**3+b0**3-q0**2) == 0
    double_y = sp.cancel(tangent*(x-double_x)-y)
    assert sp.cancel((double_y*y).subs(y**2, 1+x**3) - q0/(8*(1+x**3))) == 0
    s, z, p, q, a = sp.symbols("s z p q a")
    plus, minus = z**4+2*s*z**2+1, z**4-2*s*z**2+1
    sextic = z*(z**4-1)
    delta = 12*p**3+81*q**2
    left = 12*p**3*(1-12*s*q**2/a**2)
    right = q**2*(81+144*s*p**3/a**2)
    test = sp.cancel(a**2*(left*plus**3-12*p**3*minus**3)
                     -144*s*p**3*(a**2*sextic**2-q**2*plus**3))
    assert sp.rem(test, s**2+3, s) == 0
    assert sp.cancel(left+right-delta) == 0
    t, t0 = -left/delta, -12*p**3/delta
    assert sp.cancel(t-t0-144*s*p**3*q**2/(delta*a**2)) == 0
    assert sp.cancel((1+t)/(1+t0) - (1+16*s*p**3/(9*a**2))) == 0
    print("Duplication, quartic substitution and two pencil parameters verified")


if __name__ == "__main__":
    check_orders()
    dup_and_motion()
