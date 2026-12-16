"""Hermitian plane and Betti counts, prepared with OpenAI Codex assistance."""

from fractions import Fraction
from itertools import product
from math import prod


def gaussian(n, r, q):
    count = prod(Fraction(q**(n-i)-1, q**(r-i)-1) for i in range(r))
    assert int(count) == count
    return int(count)


def main():
    sizes = [gaussian(3, i, 25)*5**((3-i)**2) for i in range(4)]
    entries = [Fraction(x)-Fraction(1, 6) for x in [0, 1, -4, 21]]
    assert entries == [Fraction(-(-5)**i, 6) for i in range(4)]
    assert sizes == [1953125, 406875, 3255, 1]
    total = sum(sizes)
    assert total == prod(5**i+1 for i in [1, 3, 5])
    trace = total*entries[-1]
    norm = total*sum(n*g*g for n, g in zip(sizes, entries))
    box = [sum(sum(m) == 6*i for m in product(range(5), repeat=6)) for i in range(5)]
    assert trace**2/norm == sum(box) == 2605
    print("Plane count", total, "Gram ratio", trace**2/norm, "box", box)


if __name__ == '__main__':
    main()
