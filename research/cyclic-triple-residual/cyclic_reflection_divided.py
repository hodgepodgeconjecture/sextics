"""The unrestricted map test at degree-eighteen reflection seed I.

Use each orientation in the actual coordinates of the record. Work modulo
25 for the transverse terms. The last eight use a binary lift modulo 125.
"""
import argparse
from collections import Counter
from multiprocessing import Pool

import numpy as np

from cyclic_degree_eighteen import SPLIT, errors, linear_data, orient, rotations
from cyclic_genus_four import kernel, rank, vec
from cyclic_genus_four_node import factors, multiply, on_conic
from cyclic_reflection_surfaces import seed
from cyclic_reflection_transverse import DegreeEighteen
from small_denominator_bound import derivative, echelon, polynomial, source


def inverse(mat):
    """A right inverse on the image modulo five."""
    red, piv = echelon(np.column_stack([mat, np.eye(len(mat), dtype=np.int64)]), True, 5)
    piv = [i for i in piv if i < mat.shape[1]]
    result = np.zeros(mat.T.shape, dtype=np.int64)
    result[piv] = red[:len(piv), mat.shape[1]:]
    assert not np.any((mat @ result @ mat-mat) % 5)
    return result


def binary(x):
    f = np.split(x, SPLIT)
    value = np.zeros(37, dtype=np.int64)
    jac = np.zeros((37, 43), dtype=np.int64)
    for m, c in polynomial.items():
        powers, parts = factors(f, m)
        value += c*multiply(parts, 125)
        i = j = 0
        for z, p in zip(f, powers):
            if p:
                r = c*p*multiply(parts[:i]+parts[i+1:], 125)
                for l in range(len(z)):
                    jac[l:l+len(r), j+l] += r
            j += len(z)
            i += p
    return value % 125, jac % 125


def initial(f, data):
    _, _, piv, inv, q = data
    err = sum(v*multiply(factors(f, m)[1], 25) for m, v in polynomial.items()) % 25
    assert not np.any(err % 5) and q @ (err//5) % 5 == 0
    x = np.concatenate(f)
    # The reference Jacobian omits the unit seven, with inverse three.
    x[piv] += 5*(-3*inv @ (err//5) % 5)
    return x


def lift_invariant(x, data):
    """Lift to 125 and check the nonzero divided derivative on the two motions."""
    _, motions, _, _, q = data
    err, jac = binary(x)
    assert not np.any(err % 25)
    v = jac @ motions.T
    assert not np.any(v % 5)
    row = q @ (v//5) % 5
    assert np.any(row)
    i = np.flatnonzero(row)[0]
    delta = -(q @ (err//25))*pow(int(row[i]), -1, 5) % 5
    x = x+5*delta*motions[i]
    err, jac = binary(x)
    assert not np.any(err % 25) and q @ (err//25) % 5 == 0
    x += 25*(-inverse(jac) @ (err//25) % 5)
    assert not np.any(binary(x)[0])
    return x


class Lift(DegreeEighteen):
    def __init__(self, x):
        self.modulus = 25
        v, p, x1, y, ell, u, d = map(on_conic, np.split(x, SPLIT))
        self.relations = ({(1, 1, 0, 0): 1}, d)
        self.sections = (self.mul(u, {(0, 0, 0, 2): 1}), v, p, x1, y,
                         self.mul(ell, {(0, 0, 0, 1): 1}))
        self.prepare(polynomial)
        assert not self.value
        self.raw = [self.substitute(derivative(polynomial, i)) for i in range(6)]
        self.hess = [(i, j, self.reduce(self.substitute(derivative(derivative(polynomial, i), j))))
                     for i in range(6) for j in range(i+1)]

    def block(self, h):
        rows, cols, mat = self.block18(h)
        omit = 6 if h == 2 else 7
        keep = [i for i, (slot, _) in enumerate(cols) if slot != omit]
        mat = mat[:, keep]
        # The order-two symmetry acts on the canonical output by swapping A,B.
        plus = np.eye(len(rows), dtype=np.int64)
        for i, (a, b, k, l) in enumerate(rows):
            plus[i, rows.index((b, a, k, l))] += 1
        anti = kernel(np.column_stack([mat, plus]).T)
        return rows, [cols[i] for i in keep], mat, anti

    def order_two(self, cols, v, rows):
        data = [{} for _ in range(9)]
        for (slot, m), x in zip(cols, v):
            if x:
                data[slot][m] = int(x)
        h, rho = data[7:9]
        # rho^2 vanishes modulo 25 for the lifted shift-two directions here.
        assert not data[6] and all(x % 5 == 0 for x in rho.values())
        first, second = [[], []], [[], []]
        for f, g in zip(self.sections, data):
            a, b = self.local_parts(self.reduce(self.mul(rho, f)))
            a, b = self.total(a, g), self.total(b, g)
            force = self.total(self.jet(self.mul(rho, f), h, 1), self.reduce(self.mul(rho, a)))
            for store, pair in ((first, (a, b)), (second, self.local_parts(force))):
                for dest, part in zip(store, pair):
                    dest.append(part)
        out = []
        for a, b in zip(first, second):
            raw = self.total(*(self.mul(d, t) for d, t in zip(self.raw, a)))
            assert not self.total(self.jet(self.ambient, h, 1), self.reduce(raw))
            quad = self.total(*(self.scale(self.mul(e, a[i], a[j]), 13 if i == j else 1)
                                for i, j, e in self.hess if e))
            out.append(self.total(self.jet(self.ambient, h, 2), self.jet(raw, h, 1),
                                  self.linear(b), self.reduce(quad)))
        assert out[0] == out[1]
        return vec(out[0], rows)


def leading(x):
    c = Lift(x)
    r1, _, m1, a1 = c.block(1)
    _, c2, m2, a2 = c.block(2)
    assert a1.shape == (4, 33) and a2.shape == (1, 35)
    assert rank(m1) == m1.shape[1] == 28 and m2.shape == (35, 36)
    v = kernel(m2)
    assert v.shape == (2, 36)
    err = m2 @ v.T
    assert not np.any(err % 5)
    linear = a2 @ (err//5) % 5
    keep = kernel(linear)
    tangents = keep @ v % 5
    tangents += 5*(-inverse(m2) @ ((m2 @ tangents.T)//5) % 5).T
    assert not np.any(m2 @ tangents.T % 25)
    solve = inverse(m1)

    def value(z):
        b = c.order_two(c2, z, r1)
        y = -solve @ b % 5
        residual = (m1 @ y+b) % 25
        assert not np.any(residual % 5)
        return residual//5

    if len(tangents) == 1:
        b = value(tangents[0])
        return ('linear' if np.any(a1 @ b % 5) else 'exceptional'), kernel(m1.T) @ b % 5
    left, right = map(value, tangents)
    cross = value(tangents.sum(axis=0))-left-right
    q = a1 @ np.column_stack([left, cross, right]) % 5
    if rank(q) == 3:
        return 'three quadrics', None
    assert rank(q) == 2
    a, b, c0 = kernel(q)[0]
    assert (a*c0-b*b) % 5
    return 'two quadrics', None


def test(item):
    f, pairing = item
    data = linear_data(f)
    x = initial(f, data)
    kind, _ = leading(x)
    if kind == 'exceptional':
        z = lift_invariant(x, data)
        flag, full = leading(z)
        assert flag == 'exceptional' and np.any(full)
    return kind, pairing


def cases():
    f, data = seed(1)
    left = data[-1]
    r = rotations()
    jets = {(0, 0): orient(r, f)}
    values = errors(jets, 0, polynomial)[0, 0]
    assert not np.any(values % 5)
    liftable = (values//5) @ left % 5 == 0
    pairing = errors(jets, 0, {source: 1})[0, 0] @ left % 5 != 0
    assert len(r) == 28800 and liftable.sum() == 5612 and (pairing & liftable).sum() == 3072
    for a, p in zip(r[liftable], pairing[liftable]):
        rows = tuple(map(tuple, (a @ np.stack(f[:4]) % 5).tolist()))
        yield rows+f[4:], bool(p)


def main(workers):
    with Pool(workers) as pool:
        counts = Counter(pool.imap(test, cases(), chunksize=8))
    assert counts == {
        ('linear', True): 2912, ('linear', False): 2432,
        ('three quadrics', True): 148, ('three quadrics', False): 104,
        ('two quadrics', True): 4, ('two quadrics', False): 4,
        ('exceptional', True): 8,
    }
    for key in sorted(counts):
        print(key, counts[key])
    print('All eight exceptional lifts have nonzero full quadratic obstruction.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    main(parser.parse_args().workers)
