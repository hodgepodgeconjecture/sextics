"""Degree counts for intermediate maps on conics. Python 3.10+.

Prepared with OpenAI Codex assistance.
"""

from itertools import product


def fibers(n, order):
    """A pole downstairs of given order can split into poles of order 3 or 6."""
    return [(u, v) for u in range(5) for v in range(3)
            if (not u or 3 % order == 0) and 3*u+6*v == n*order]


def attainable(n, counts):
    options = {(0, 0)}
    for order, count in zip((1, 2, 3, 6), counts, strict=True):
        for _ in range(count):
            options = {(u+i, v+j) for u, v in options for i, j in fibers(n, order)
                       if u+i <= 4 and v+j <= 2}
    return (4, 2) in options


def profiles():
    for n in (2, 3, 4, 6, 8, 12, 24):
        N = 24//n
        for b, c, d, e in product(range(7), range(4), range(7), range(3)):
            poles = b, c, d, e
            if b+2*c+3*d+6*e != N or not attainable(n, poles):
                continue
            for a in range(N % 2, N+1, 2):
                if n % 2 and a:
                    continue
                free = 2*n-2-(n*sum(poles)-6)-a*n//2
                bound = N+3*a+2*b+4*c
                assert bound % 6 == 0
                if free >= 1 and bound >= 12:
                    yield n, a, poles, free, bound//6


if __name__ == "__main__":
    result = list(profiles())
    assert result == [(2, 0, (0, 0, 2, 1), 2, 2),
                      (3, 0, (0, 1, 2, 0), 1, 2)]
    print("Inner degree, odd zeros, pole counts, free bound, differential bound")
    for row in result:
        print(*row)
