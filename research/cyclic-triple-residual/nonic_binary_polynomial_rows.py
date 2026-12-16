"""Elimination over F_2(u) and at a specified prime of F_2[u]. Integers encode polynomials."""
from functools import lru_cache

from nonic_binary_macaulay import monomials


@lru_cache(maxsize=32768)
def multiply(a, b):
    if a < b:
        a, b = b, a
    result = 0
    while b:
        lowest = b & -b
        b ^= lowest
        result ^= a << (lowest.bit_length()-1)
    return result


def remainder(a, b):
    assert b
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


@lru_cache(maxsize=32768)
def gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


@lru_cache(maxsize=32768)
def divide(a, b):
    if b == 1:
        return a
    result = 0
    while a:
        shift = a.bit_length()-b.bit_length()
        assert shift >= 0
        result |= 1 << shift
        a ^= b << shift
    return result


def order(a, prime):
    assert a
    count = 0
    while not remainder(a, prime):
        a = divide(a, prime)
        count += 1
    return count


class RowReduction:
    def __init__(self, prime=None):
        self.prime = prime
        self.inverted = set()

    def primitive(self, row):
        content = 0
        for entry in row:
            content = gcd(content, entry)
            if content == 1:
                return row
        if not content:
            return row
        if self.prime:
            while not remainder(content, self.prime):
                content = divide(content, self.prime)
        self.inverted.add(content)
        return [divide(x, content) for x in row]

    def clear(self, row, pivot, col):
        common = gcd(row[col], pivot[col])
        a, b = divide(pivot[col], common), divide(row[col], common)
        if self.prime:
            assert remainder(a, self.prime)
        return self.primitive([multiply(a, x) ^ multiply(b, y) for x, y in zip(row, pivot)])

    def reduce(self, values, width=None, backwards=True):
        rows = [self.primitive(list(r)) for r in values]
        columns = []
        for j in range(width if width is not None else (len(rows[0]) if rows else 0)):
            k = len(columns)
            candidates = [i for i in range(k, len(rows)) if rows[i][j]]
            if not candidates:
                continue
            def pivot_key(i):
                a = rows[i][j]
                return (order(a, self.prime) if self.prime else 0, a.bit_length())
            h = min(candidates, key=pivot_key)
            rows[k], rows[h] = rows[h], rows[k]
            columns.append(j)
            if not self.prime:
                self.inverted.add(rows[k][j])
            for i in range(k+1, len(rows)):
                if rows[i][j]:
                    rows[i] = self.clear(rows[i], rows[k], j)
        if backwards:
            for k in reversed(range(len(columns))):
                j = columns[k]
                for i in range(k):
                    if rows[i][j]:
                        rows[i] = self.clear(rows[i], rows[k], j)
        return rows, columns

    def kernel(self, values, n):
        reduced, pivots = self.reduce(values)
        rows = reduced[:len(pivots)]
        columns = []
        for i in range(n):
            if i in pivots:
                continue
            scale = 1
            for row, p in zip(rows, pivots):
                if row[i]:
                    scale = multiply(scale, divide(row[p], gcd(scale, row[p])))
            col = [0]*n
            col[i] = scale
            for row, p in zip(rows, pivots):
                if row[i]:
                    col[p] = multiply(row[i], divide(scale, row[p]))
            columns.append(self.primitive(col))
        return list(map(list, zip(*columns))) if columns else [[] for _ in range(n)]


def restrict_quadrics(quadrics, change):
    new = monomials(len(change[0]), 2)
    images = []
    for a, b in monomials(len(change), 2):
        images.append([multiply(change[a][i], change[b][j]) ^
                       (multiply(change[a][j], change[b][i]) if i != j else 0) for i, j in new])
    result = []
    for row in quadrics:
        values = [0]*len(new)
        for coefficient, image in zip(row, images):
            if coefficient:
                values = [v ^ multiply(coefficient, c) for v, c in zip(values, image)]
        result.append(values)
    return result
