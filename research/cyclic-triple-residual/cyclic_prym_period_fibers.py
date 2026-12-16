"""Fiber flags and a connected example. Prepared with OpenAI Codex assistance."""
from fractions import Fraction as Q
from itertools import product
from math import gcd


def floor(x):
    return x.numerator // x.denominator


def local_orders():
    for e in range(1, 25):
        for j, k in product(range(e), repeat=2):
            # Trace of x^j * dz/(e*x^k) on z=x^e, as a multiple of dz.
            assert ((j - k) % e == 0) == (j == k)
        for k in range(1, e):
            for m in range(1, 41):
                ram = e // gcd(e, m)
                cost = (1 - Q(k, e)) * m
                assert (ram * cost).denominator == 1
                lower = floor(cost)
                for v in (lower - 1, lower, lower + 1):
                    order = ram * (v + 1 - cost) - 1
                    assert (order >= 0) == (v >= lower)
                # Correct side of the jump in the flag for nonnegative v.
                for v in range(m):
                    assert (v >= lower) == (Q(k, e) > 1 - Q(1 + v, m))


def crossings():
    cases = 0
    for length in (1, 2, 3):
        for mult in product(range(1, 5), repeat=length):
            for hits in product(range(1, 4), repeat=length):
                e = sum(m*h for m, h in zip(mult, hits))
                delta = sum((m-1)*h for m, h in zip(mult, hits))
                loss = e - 1 - delta
                assert loss == sum(hits) - 1 >= 0
                for k in range(1, e):
                    val = sum(h*((e-k)*m//e) for m, h in zip(mult, hits))
                    assert val + loss > e - k - 1
                    cases += 1
    return cases


def base_example():
    # Local characters of dt/w_j for w_j=w^j after removing integral powers.
    exps = (2, 2, 2, 3, 3)
    speed = [6 // gcd(6, n) for n in exps]
    assert 2 + sum(6 - 6 // e for e in speed) - 12 == 2 * 4
    dimensions = []
    for j in range(6):
        c = tuple(Q(n*j % 6, 6) for n in exps)
        d = sum(c)
        assert d.denominator == 1
        dimensions.append(max(int(d) - 1, 0))
        # On the quotient, the j-th summand of F is O(d-2) per
        # matching two-form on S. Test with its local generator.
        order = tuple(e-1-int(e*a) for e, a in zip(speed, c))
        assert all(v >= 0 for v in order)
        b = tuple(1 - Q(v+1, e) for e, v in zip(speed, order))
        assert b == c
        if d < 2:
            continue

        # For each candidate (4), the functional on this summand is a
        # polynomial of degree <= total-d. Each required zero gives
        # evaluation at one of the distinct points 0,1,...,4. These
        # rows have full possible rank by the Vandermonde determinant.
        outputs = []
        choices = [[Q(k, e) for k in range(e)] for e in speed]
        for weights in product(*choices):
            total = sum(weights)
            if total.denominator != 1 or total < d:
                continue
            zeros = [i for i, a in enumerate(weights) if a and
                     order[i] >= floor((1-a)*speed[i])]
            dim = max(0, int(total - d) + 1 - len(zeros))
            if dim:
                outputs.append((weights, dim))
        assert outputs == [(c, 1)]
        if j == 1:
            assert sum(b) == 2
            print("only weights for the given form", *(str(a) for a in b))
    assert dimensions == [0, 1, 1, 0, 0, 2]
    print("curve genus", sum(dimensions), "character dimensions", dimensions)


if __name__ == "__main__":
    local_orders()
    print("trace and orders OK, crossing slots", crossings())
    base_example()
