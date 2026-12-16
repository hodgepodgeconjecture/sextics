"""Allow all smooth-source map deformations at the two reflection seeds."""
import numpy as np

from cyclic_degree_eighteen import errors, orient, rotations
from cyclic_genus_four import PIC, SLOTS, basis, kernel, rank, vec, weight
from cyclic_genus_four_node import Triple, on_conic
from cyclic_reflection_surfaces import seed
from small_denominator_bound import polynomial, source


class DegreeEighteen(Triple):
    def __init__(self, forms):
        self.modulus = 5
        v, p, x, y, ell, u, d = map(on_conic, forms)
        self.relations = ({(1, 1, 0, 0): 1}, d)
        self.sections = (self.mul(u, {(0, 0, 0, 2): 1}), v, p, x, y,
                         self.mul(ell, {(0, 0, 0, 1): 1}))
        self.prepare(polynomial)
        assert not self.value

    def block18(self, h):
        # The order-six generator of the canonical chart induces gamma inverse.
        rows = [u for u in basis(18) if -weight(u) % 3 == h]
        cols = [(i, u) for i in range(8) for u in basis(2 if i == 6 else 3)
                if (SLOTS[i]-weight(u)) % 3 == h]
        cols.extend((8, u) for u in PIC if -weight(u) % 3 == h)
        return rows, cols, np.column_stack([vec(self.column(*col), rows) for col in cols])

    def square(self, cols, tangent):
        """The shift-two tangents here can all be taken with fixed conic."""
        data = [{} for _ in range(9)]
        for (slot, m), c in zip(cols, tangent):
            if c:
                data[slot][m] = int(c)
        assert not data[6]
        h, rho = data[7:9]
        first, second = [[], []], [[], []]
        for f, g in zip(self.sections, data):
            a, b = self.local_parts(self.reduce(self.mul(rho, f)))
            a, b = self.total(a, g), self.total(b, g)
            # The second coefficient of the exponential transition is 1/2.
            forcing = self.total(self.jet(self.mul(rho, f), h, 1),
                                 self.reduce(self.mul(rho, a)),
                                 self.scale(self.reduce(self.mul(rho, rho, f)), 3))
            for store, pair in ((first, (a, b)), (second, self.local_parts(forcing))):
                for dest, part in zip(store, pair):
                    dest.append(part)

        def linear(v):
            return self.total(*(self.scale(self.mul(*([f]*5), g), 2)
                                for f, g in zip(self.sections, v)))

        out = []
        for a, b in zip(first, second):
            assert not self.total(self.jet(self.ambient, h, 1), self.reduce(linear(a)))
            out.append(self.total(self.jet(self.ambient, h, 2),
                                  self.jet(linear(a), h, 1), self.reduce(linear(b))))
        assert out[0] == out[1]
        rows, _, mat = self.block18(1)
        return kernel(mat.T) @ vec(out[0], rows) % 5


def eigenspaces(k, rows, cols, mat):
    def transform(m):
        i, j, a, b = m
        return (j, i, a, b), pow(k, j-i, 5)

    # On the Picard quotient the chart exchange contributes a minus sign.
    # The input matrix uses the associated graded for sections and Picard.
    s = np.zeros((len(cols), len(cols)), dtype=np.int64)
    for i, (a, v) in enumerate(cols):
        m, r = transform(v)
        if k == 1 and a in (3, 4):
            a = 7-a
        if (k == 2 and a == 0) or a == 8:
            r = -r
        s[cols.index((a, m)), i] = r
    t = np.zeros((len(rows), len(rows)), dtype=np.int64)
    for i, v in enumerate(rows):
        m, r = transform(v)
        t[rows.index(m), i] = r
    ordinary = [i for i, (a, _) in enumerate(cols) if a != 8]
    assert not np.any((mat @ s-t @ mat)[:, ordinary] % 5)
    pin = s+np.eye(len(cols), dtype=np.int64)
    pout = t+np.eye(len(rows), dtype=np.int64)
    return rank(pin), rank(pout), rank(pout @ mat)


def check(k):
    f, data = seed(k)
    c = DegreeEighteen(f)
    blocks = [c.block18(h) for h in range(3)]
    assert [m.shape for _, _, m in blocks] == [(37, 48), (33, 31), (35, 39)]
    ranks = [rank(m) for _, _, m in blocks]
    assert ranks == ([36, 28, 34] if k == 1 else [36, 27, 32])
    fixed = [eigenspaces(k, *block) for block in blocks]
    assert [(a, b) for a, b, _ in fixed] == [(27, 19), (18, 17), (22, 18)]
    assert [r for _, _, r in fixed] == ([19, 16, 18] if k == 1 else [19, 15, 17])
    _, cols, mat = blocks[2]
    keep = [i for i, (a, _) in enumerate(cols) if a != 6]
    assert len(keep) == 36 and rank(mat[:, keep]) == ranks[2]
    cols = [cols[i] for i in keep]
    vectors = kernel(mat[:, keep])
    q = [c.square(cols, v) for v in vectors]
    mixed = [(c.square(cols, v+w)-q[i]-q[j]) % 5
             for i, v in enumerate(vectors) for j, w in enumerate(vectors) if j < i]
    r = rank(np.stack(q+mixed))
    assert r == (0 if k == 1 else 5)
    print('Full ranks', ranks, 'reflection-fixed blocks', fixed, 'shift-two quadratic rank', r)

    if k == 1:
        jets = {(0, 0): orient(rotations(), f)}
        left = data[-1]
        values = errors(jets, 0, polynomial)[0, 0]
        assert not np.any(values % 5)
        obstruction = (values//5) @ left % 5
        pairing = errors(jets, 0, {source: 1})[0, 0] @ left % 5
        assert np.bincount(obstruction).tolist() == [5612, 5782, 5812, 5812, 5782]
        assert np.bincount(obstruction[pairing != 0]).tolist() == [3072, 3082, 3062, 3062, 3082]
        print('5,612 orientations pass the necessary divided equation. 3,072 also pass the source test.')


if __name__ == '__main__':
    for case in (1, 2):
        check(case)
