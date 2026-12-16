"""Box ranks for the adjoint test. Prepared with OpenAI Codex assistance."""

from itertools import product
from math import comb


def monomials(degree):
    if degree == 0:
        return [(0,) * 6]

    def emit(left, count):
        if count == 1:
            yield (left,)
            return
        for first in range(left + 1):
            for tail in emit(left - first, count - 1):
                yield (first,) + tail

    return list(emit(degree, 6))


def weight(a):
    return a[2] % 3, (a[0] + 2 * a[5]) % 3, sum(a[3:]) % 2


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def ranks():
    weights = {(0, 0, 1), (1, 0, 1)}
    labels = {a for a in monomials(6) if max(a) <= 4 and weight(a) in weights}
    assert len(labels) == 67
    assert sum(weight(a)[0] == 0 for a in labels) == 41
    result = []
    for j in range(7):
        box = {a for a in monomials(j) if max(a) <= 4}
        multipliers = monomials(6 - j)
        visible = {a for a in box if any(add(a, b) in labels for b in multipliers)}
        compatible = {a for a in box if any(weight(add(a, b)) in weights for b in multipliers)}
        assert visible == compatible
        result.append(len(visible))
        if j == 4:
            missing = set()
            for a in box - visible:
                missing.add(''.join(letter * i for letter, i in zip('uvTxyw', a)))
            assert missing == {'uuTT', 'uTTx', 'uTTy', 'TTxw', 'TTyw'}
            print("Only possible quartics in the adjoint ideal", sorted(missing))
    assert result == [1, 6, 21, 56, 121, 156, 67]
    print("Lower bounds", result)


def ordinary_points():
    threshold = next(m for m in range(4, 16) if comb(m - 1, 3) >= 67)
    assert threshold == 10
    for m in range(4, 16):
        degree = m - 4
        count = sum(sum(q) == degree for q in product(range(degree + 1), repeat=4))
        assert count == comb(m - 1, 3)
    print("First ordinary multiplicity reaching 67", threshold)


if __name__ == "__main__":
    ranks()
    ordinary_points()
