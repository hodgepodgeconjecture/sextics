"""The obstruction on one formal arc of the surface of quadratic pairs.

All computations are in F_5[r]/r^60. A column for L or N has been
divided by k before reduction. The first 60 coefficients suffice.
"""
from itertools import product

import numpy as np

from cyclic_quartic_double import A, D, ST, SEED, jacobian, matrices, rank, solve


# Free coordinates of order 1 through 59, three per order in solve() order.
FREE = ("330020442412143304133234231224324004340020210423410113134210"
        "022024140422240213131121243101402023143304230314233140231443"
        "112130032303123100241033441423120433130013141342440121120")
LENGTH = 60


def pad(f):
    out = np.zeros((LENGTH, 19), dtype=np.int64)
    out[0, :len(f)] = f
    return out


def times(*arrays, length=LENGTH):
    # Pack the coefficient of r^i t^j at 19*i+j. Every product used
    # below has total binary degree <= 18, so these blocks never overlap.
    v = arrays[0][:length]
    for w in arrays[1:]:
        v = np.convolve(v.ravel(), w[:length].ravel())[:length*19]
        v = v.reshape(length, 19) % 5
    return v


def fifth(f):
    # Used only on binary cubics.
    result = np.zeros_like(f)
    result[::5, ::5] = f[:(len(f)+4)//5, :4]
    return result


def equations(curve, length):
    v, t, b, z, big, h = (f[:length] for f in curve)

    def cubic(f):
        return times(f, f, f, length=length)

    def sixth(f):
        return times(fifth(f), f, length=length)

    eq1 = (cubic(t) + 4*times(v, times(b, b, length=length)-z, length=length)
           - times(pad(A), h, length=length))
    eq2 = (sixth(v)+sixth(t)+3*sixth(b)+3*cubic(z)
           - times(pad(D), cubic(big), length=length))
    assert not np.any(eq1[:, 10:] % 5)
    return np.hstack((eq1[:, :10], eq2)) % 5


def surface_arc():
    j, _ = matrices(SEED)
    right, ker = solve(j)
    digits = np.array(list(FREE), dtype=np.int64).reshape(LENGTH-1, 3)
    curve = [pad(f) for f in SEED]
    for i, row in enumerate(digits, 1):
        err = equations(curve, i+1)[i]
        correction = (-right@err+ker@row) % 5
        for w, part in zip(curve, np.split(correction, [4, 8, 12, 19, 24])):
            w[i, :len(part)] = part
    assert not np.any(equations(curve, LENGTH))
    return curve


def dual(curve):
    v, t, b, z, big, _ = curve
    lrow = [4*(times(b, b)-z), 3*times(t, t), 3*times(v, b), v, pad([0]), -pad(A)]
    mrow = [fifth(v), fifth(t), 3*fifth(b), 4*times(z, z),
            2*times(pad(D), big, big), pad([0])]
    j = np.array([jacobian([f[i] for f in lrow], [f[i] for f in mrow], -1)
                  for i in range(LENGTH)])
    assert np.array_equal(j[0], matrices(SEED)[1])
    right, ker = solve(j[0].T)
    assert ker.shape == (27, 1)
    out = np.zeros((LENGTH, 27), dtype=np.int64)
    out[0] = ker[:, 0]
    for i in range(1, LENGTH):
        out[i] = -right@np.einsum('kj,kji->i', out[:i][::-1], j[1:i+1]) % 5
    assert not np.any(pair(out, j))
    return out


def pair(ell, cols):
    return np.array([np.einsum('kj,kji->i', ell[:i+1][::-1], cols[:i+1]) % 5
                     for i in range(LENGTH)])


def span():
    curve = surface_arc()
    v, t, b, z, big, h = curve
    st = pad(ST)
    coords = [v, t, b, z, times(st, big)]
    columns, names = [], []
    for i, pre in enumerate([pad(A), 2*times(st, st, h),
                             -times(st, pad([1, 0, 1]), h)]):
        weight = 5 if i == 0 else 2
        for exps in product(range(weight+1), repeat=5):
            if sum(exps)+sum(exps[3:]) != weight:
                continue
            factors = [f for f, n in zip(coords, exps) for _ in range(n)]
            form = times(pre, *factors)
            assert not np.any(form[:, 18])
            columns.append(form[:, :18])
            names.append((i, exps))
    m = pair(dual(curve)[:, 9:], np.stack(columns, axis=2))
    assert m.shape == (60, 66) and rank(m) == 60
    zero = {names[j] for j in range(66) if not np.any(m[:, j])}
    expected = set()
    for row in np.eye(5, dtype=np.int64)[:3]:
        expected.add((0, tuple(5*row)))
        expected.add((0, tuple(row + [0, 0, 0, 2, 0])))
    assert zero == expected
    print('Order 59, section equations and dual checked. Rank 60 on 66 columns.')
    print('Zero columns modulo 5 are z times i^5 and z^5 times i for i = v,T,b.')


if __name__ == '__main__':
    span()
