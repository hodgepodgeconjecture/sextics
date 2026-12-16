"""Check all unitary orientations of the marked double-cover reduction.

The C++ helper enumerates the frames and uses 16 evaluation points in
F_25 for the unmarked obstruction. Here we construct the dual weights
and check the full marked obstruction at the 144 remaining orientations.
"""
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from cyclic_quartic_double import A, D, DEG, SEED, ST, matrices, mul, power, rank, solve


# a+5*b encodes a+b*lambda, lambda^2 = 3.
def encode(a, b):
    return (a % 5)+5*(b % 5)


i = np.arange(25)[:, None]
add = encode(i % 5+i.T % 5, i//5+i.T//5)
neg = encode(-(i % 5), -(i//5)).ravel()
prod = encode((i % 5)*(i.T % 5)+3*(i//5)*(i.T//5),
              (i % 5)*(i.T//5)+(i//5)*(i.T % 5))


def total(a):
    return encode(np.sum(a % 5, axis=-1), np.sum(a//5, axis=-1))


def mm(a, b):
    return total(prod[a[:, None, :], b.T[None, :, :]])


def red(a):
    a = a.copy()
    piv = []
    for j in range(a.shape[1]):
        r = len(piv)
        k = np.flatnonzero(a[r:, j])
        if not len(k):
            continue
        ix = r+k[0]
        a[[r, ix]] = a[[ix, r]]
        a[r] = prod[a[r], np.flatnonzero(prod[a[r, j]] == 1)[0]]
        co = a[:, j].copy()
        co[r] = 0
        a = add[a, prod[neg[co[:, None]], a[r]]]
        piv.append(j)
    return a, piv


def times(*fs):
    a = fs[0]
    for b in fs[1:]:
        out = np.zeros(len(a)+len(b)-1, int)
        for j, k in enumerate(b):
            out[j:j+len(a)] = add[out[j:j+len(a)], prod[a, k]]
        a = out
    return a


def twist_three(j, seed):
    # Besides the sections of V(-3), include the two Laurent monomials
    # representing H^1(O(-3)) via the weighted Euler vector.
    degrees = DEG[:len(seed)]
    offsets = np.cumsum([0]+[n+1 for n in degrees])
    cols = [j[:, lo+r] for lo, n in zip(offsets, degrees) for r in range(n-2)]
    for shift in (1, 2):
        e = np.hstack([np.pad(prod[f[shift:], w], (0, shift))
                       for f, w in zip(seed, [1, 1, 1, 2, 2, 3])])
        cols.append(total(prod[j, e]))
    a = np.stack(cols, axis=1)
    keep = list(range(16)) if len(seed) == 5 else [*range(7), *range(10, 26)]
    assert not np.any(np.delete(a, keep, axis=0))
    return a[keep]


def weights():
    j, jt = matrices(SEED)
    g, gt = j[10:, :24], jt[9:, :19]
    assert rank(g) == 19 and rank(gt) == 18
    test = twist_three(g, SEED[:5])
    assert test.shape == (16, 11) and rank(test) == 11
    dual = solve(test.T)[1].T
    ev = np.ones((16, 16), int)
    for j in range(15):
        ev[:, j+1] = prod[ev[:, j], np.arange(16)]
    g, piv = red(np.c_[ev, np.eye(16, dtype=int)])
    assert piv == list(range(16))
    w = mm(dual, g[:, 16:])
    assert np.array_equal(mm(w, ev), dual)
    return w


def jac(rows, offset):
    return np.vstack([np.hstack([np.array([np.pad(f, (j, n+offset-j))
                                           for j in range(n+offset+1)]).T
                                 for f, n in zip(row, DEG)]) for row in rows])


def marked(f):
    v, t, b, z, big, _ = SEED
    # Actual coordinates (u0, p, x+c*z_real, -x+c*z_real).
    assert not np.any(f[:2, 3]) and f[2, 3] == f[3, 3] != 0
    assert not np.any(add[f[2, :3], f[3, :3]])
    u0, p, x = mm(f[:3, :3], np.stack([v, t, b]))
    c = f[2, 3]
    cc = prod[c, c]
    xy = add[neg[times(x, x)], prod[z, cc]]
    ell = add[times(p, p, p), times(u0, xy)]
    for j in range(2, len(ell)):
        ell[j] = add[ell[j], ell[j-2]]
    assert not np.any(ell[-2:])
    h = ell[:-2]
    # Divide out the nonzero scalar c. All other mixed terms are even.
    err = times(ST, big, add[times(p, p, p),
                             times(u0, add[prod[3, times(x, x)], prod[z, cc]])])
    deriv = mm(f[:3, :3].T, np.stack([xy, prod[3, times(p, p)], prod[3, times(u0, x)]]))
    lrow = [*deriv, prod[cc, u0], np.zeros(6, int), neg[A % 5]]
    mrow = [power(v, 5), power(t, 5), 3*power(b, 5) % 5, 4*power(z, 2) % 5,
            2*mul(D, big, big) % 5, np.zeros(12, int)]
    j, jt = (jac([lrow, mrow], i) for i in [0, -1])
    mat = twist_three(j, [v, t, b, z, big, h])
    assert mat.shape == (23, 16)
    col = np.r_[np.zeros(7, int), err]
    assert [len(red(a)[1]) for a in [j, jt, mat, np.c_[mat, col]]] == [29, 26, 16, 17]


def main():
    w = weights()
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'unitary')
        subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra',
                        str(Path(__file__).with_suffix('.cpp')), '-o', exe], check=True)
        result = subprocess.run([exe], input=' '.join(map(str, w.ravel())),
                                text=True, stdout=subprocess.PIPE, check=True)
    rows = np.fromstring(result.stdout, sep=' ', dtype=np.int64).reshape(-1, 16)
    assert len(rows) == len(np.unique(rows, axis=0)) == 144
    for f in rows.reshape(-1, 4, 4):
        marked(f)
    print('All 144 remaining orientations fail the marked lift. Ranks 29, 26, 16, 17.')


if __name__ == '__main__':
    main()
