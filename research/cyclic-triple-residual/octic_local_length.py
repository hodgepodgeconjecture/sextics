"""Test the generic fiber of the isolated 0123 denominator chart by local ring lengths."""
from functools import lru_cache
from itertools import combinations_with_replacement

import numpy as np

from nonic_mod_four_border import border as mod_four_border
from octic_component_support import four_component_point, special_field


def pack(row, bits):
    planes = (row[None, :] >> np.arange(bits)[:, None]) & 1
    return tuple(int.from_bytes(v, 'little') for v in np.packbits(planes, axis=1, bitorder='little'))


def unpack(planes, width):
    size = (width+7)//8
    return sum(np.unpackbits(np.frombuffer(v.to_bytes(size, 'little'), dtype=np.uint8),
                             bitorder='little')[:width].astype(np.int64) << j for j, v in enumerate(planes))


def add_shifted(planes, pivot, level=0):
    """Add 2**level times a packed row, including carries independently in each column."""
    carry = 0
    for j in range(level, len(planes)):
        x, y = planes[j], pivot[j-level]
        planes[j] = x ^ y ^ carry
        carry = (x & y) | ((x ^ y) & carry)


def even_relations(rows, bits):
    """Echelon basis of an even row module; record the valuation of each pivot."""
    if not len(rows):
        return [], []
    modulus = 1 << bits
    matrix = np.unique(np.asarray(rows, dtype=np.int64) % modulus, axis=0)
    assert not (matrix & 1).any()
    rank = 0
    valuations = []
    for valuation in range(1, bits):
        for col in range(matrix.shape[1]):
            pivots = np.flatnonzero((matrix[rank:, col] >> valuation) & 1)
            if not len(pivots):
                continue
            pivot = rank + pivots[0]
            matrix[[rank, pivot]] = matrix[[pivot, rank]]
            inverse = pow(int(matrix[rank, col] >> valuation), -1, modulus)
            matrix[rank] = (matrix[rank]*inverse) % modulus
            tail = matrix[rank+1:]
            tail[:] = (tail - (tail[:, col:col+1] >> valuation)*matrix[rank]) % modulus
            valuations.append(valuation)
            rank += 1
    assert not matrix[rank:].any()
    return matrix[:rank], valuations


class Presentation:
    """An additive presentation over the integers modulo a power of two."""
    def __init__(self, bits):
        self.bits = bits
        self.units = {}
        self.even = []

    def insert(self, row):
        planes = list(row)
        while planes[0]:
            col = planes[0].bit_length()-1
            if col not in self.units:
                self.units[col] = planes
                return
            add_shifted(planes, self.units[col])
        if any(planes):
            self.even.append(planes)

    def finish(self, width):
        bits = self.bits
        modulus = 1 << bits
        free = [j for j in range(width) if j not in self.units]
        positions = {j: i for i, j in enumerate(free)}
        image = np.zeros((width, len(free)), dtype=np.int64)
        for j in range(width):
            work = [1 << j] + [0]*(bits-1)
            for level in range(bits):
                while work[level]:
                    col = work[level].bit_length()-1
                    if col in self.units:
                        add_shifted(work, self.units[col], level)
                    else:
                        image[j, positions[col]] |= 1 << level
                        work[level] ^= 1 << col
        unit_rows = list(self.units.values())
        for i in range(0, len(unit_rows), 128):
            batch = np.array([unpack(v, width) for v in unit_rows[i:i+128]])
            assert not (batch @ image % modulus).any()
        projected = []
        for i in range(0, len(self.even), 128):
            batch = np.array([unpack(v, width) for v in self.even[i:i+128]])
            projected.extend(batch @ image % modulus)
        even, valuations = even_relations(projected, bits)
        layers = tuple(len(free)-sum(v <= j for v in valuations) for j in range(bits))
        return image, even, layers


def border(equations, n, bits, limit):
    """Present R/(f,(z)**(d+1)) from the preceding two displacement orders."""
    assert 1 <= bits <= 4
    modulus = 1 << bits
    maps, units, history = [], [], []
    size = 0
    even = []
    for degree in range(limit+1):
        width = 1 + n*size
        presentation = Presentation(bits)
        for v in even:
            packed = pack(v, bits)
            for i in range(n):
                presentation.insert(tuple(x << (1+i*size) for x in packed))
        if degree >= 2:
            last = maps[-1]
            positive = [[pack(v, bits) for v in group] for group in last]
            negative = [[pack(-v, bits) for v in group] for group in last]
            for i in range(n):
                for j in range(i):
                    for a, b in zip(positive[j], negative[i], strict=True):
                        # The two products use disjoint presentation blocks.
                        presentation.insert(tuple((x << (1+i*size)) | (y << (1+j*size))
                                                  for x, y in zip(a, b, strict=True)))

        @lru_cache(None)
        def evaluate(term, level):
            if not term:
                return units[level]
            return evaluate(term[1:], level-1) @ maps[level][term[0]] % modulus

        for equation in equations:
            value = np.zeros(width, dtype=np.int64)
            for term, coefficient in equation:
                if len(term) > degree:
                    continue
                if term:
                    start = 1 + term[0]*size
                    value[start:start+size] += coefficient*evaluate(term[1:], degree-1)
                else:
                    value[0] += coefficient
            presentation.insert(pack(value % modulus, bits))
        image, even, layers = presentation.finish(width)
        new_size = image.shape[1]
        units.append(image[0])
        maps.append(image[1:].reshape(n, size, new_size))
        size = new_size
        evaluate.cache_clear()
        history.append(layers)
        if degree and sum(history[-2]) == sum(layers):
            return history
    raise AssertionError('Displacement quotient lengths did not stabilize at the tested order.')


def local_equations(model, point, quartic):
    """On the chart x_3=1 the other coordinates are displacements from e_3."""
    assert np.flatnonzero(point).tolist() == [3] and point[3] == 1
    rest = [i for i in range(len(point)) if i != 3]
    index = {v: j for j, v in enumerate(rest)}
    def term(m):
        return tuple(index[v] for v in m if v != 3)
    pairs = list(combinations_with_replacement(range(len(point)), 2))
    equations = [[(term(m), int(c % 16)) for m, c in zip(pairs, row, strict=True) if c % 16]
                 for row in model]
    equations.append([(term(m), int(c)) for m, c in quartic.items() if c])
    return equations


def verify():
    # A ramified horizontal factor and its length-five vertical quotient.
    cubic = [((0, 0, 0), 1), ((), -2)]
    assert border([cubic], 1, 4, 16)[-1] == (3, 3, 3, 3)
    assert border([cubic, [((0,)*5, 1)]], 1, 4, 16)[-1] == (3, 2, 0, 0)
    equations = local_equations(*four_component_point(special_field()))
    layers = border(equations, 25, 4, 10)
    assert layers == [(1, 0, 0, 0), (8, 1, 0, 0), (23, 2, 0, 0), (39, 4, 0, 0),
                      (49, 5, 1, 0), (56, 5, 2, 0), (59, 5, 2, 0), (59, 5, 2, 0)]
    old = [[(m, c % 4) for m, c in row if c % 4] for row in equations]
    assert mod_four_border(old, 25, 10) == [v[:2] for v in layers]
    print('0123: stable layers modulo sixteen are 59, 5, 2, 0; generic fiber empty.')


if __name__ == '__main__':
    verify()
