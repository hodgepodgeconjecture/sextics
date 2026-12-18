"""Two flat derivatives on the original line and a translated cyclic family.

See cyclic-prym-surface-flat.md for the rank criterion, lift and limitations.
Prepared with OpenAI Codex assistance.
"""
from itertools import combinations

from flint import nmod_mat
import numpy as np

from cyclic_prym_surface_higgs import CHAR, array, kernel, matrix, rank, reduction
from small_denominator_bound import add, gradient, monomials, polynomial, sub, units


def step(p, d, previous):
    # F(t) = 7 F_{5/7} - t S. Track the top reduction, its derivative,
    # and the component just one pole order below the top.
    index0, lower, source = previous
    index, proj, box = reduction(d, p)
    r = len(index) - len(box)
    a = nmod_mat(r, r, p)
    rhs = np.zeros((r, len(source)+len(box)), dtype=np.int64)

    def data(j, t):
        b = np.zeros(rhs.shape[1], dtype=np.int64)
        if t[j]:
            b[:len(source)] = lower[index0[sub(t, units[j])]] * t[j]
        for n, v in gradient[j].items():
            if max(n) < 5:
                assert int(v) % 5 == 0
                b[len(source):] += proj[index[add(t, n)]] * (int(v)//5)
        return b % p

    for m, i in index.items():
        if i >= r:
            continue
        j = next(j for j in range(6) if m[j] >= 5)
        t = tuple(x-5*y for x, y in zip(m, units[j]))
        for n, v in gradient[j].items():
            k = index[add(t, n)]
            if k < r:
                a[i, k] = v
        rhs[i] = data(j, t)
    sol = array(a.solve(matrix(rhs, p)))
    sol = np.vstack([sol, np.zeros((len(box), sol.shape[1]), dtype=np.int64)])
    # Test every partial multiple, including those not used in the solve.
    for j, g in enumerate(gradient):
        for t in monomials(d-5):
            if add(t, next(iter(g))) in index:
                lhs = sum(sol[index[add(t, n)]]*int(v) for n, v in g.items())
                assert np.array_equal(lhs % p, data(j, t))
    mixed = [m for m in polynomial if max(m) < 6]
    indices = np.array([[index[add(m, e)] for m in mixed] for e in source])
    m, h, dm = [np.sum(x[indices], axis=1).T % p for x in
                (proj, sol[:, :len(source)], sol[:, len(source):])]
    return (index, proj, box), (m, h, dm)


def sextic(p):
    first = reduction(6, p)
    second, (m, h, dm) = step(p, 12, first)
    _, (n, j, dn) = step(p, 18, second)
    rel = kernel(n @ m % p, p)
    delta = (dm + j @ m) % p
    gamma = (n @ ((m @ h + j @ m - dm) % p) - 2*dn @ m) % p
    result = (rank(m, p), rank(n @ m % p, p), rel.shape[1],
              rank(np.hstack([m, delta @ rel % p]), p), rank(gamma @ rel % p, p))
    assert result == (41, 26, 15, 56, 15)
    print("Sextic", result)


def surface(p):
    d = 21
    c = [0] + [pow(i, d, p) for i in (1, 2, 3)]
    b = [0] + [pow(u, -1, p) for u in c[1:]]

    def lam(i, x):
        return (c[i]*pow(x, d, p) + b[i]) % p

    z = []
    for i, j in combinations(range(4), 2):
        group = [(x, i, j) for x in range(p) if lam(i, x) == lam(j, x)]
        assert len(group) == d
        z.extend(group)
    z.extend((x, -1, -1) for x in range(p) if pow(x-1, 2*d, p) == pow(5, 2*d, p))
    size = len(z)
    assert size == 8*d == len(set(x for x, i, j in z))
    eye = np.eye(3, dtype=np.int64)
    ones = np.ones(3, dtype=np.int64)
    pairing = 2*eye - np.ones((3, 3), dtype=np.int64)
    r = np.zeros((size, 3, 3), dtype=np.int64)
    inverse = np.zeros_like(r)
    e = np.zeros((size, 3, 3*d-2), dtype=np.int64)
    f = np.zeros((size, 3, 2*d-1), dtype=np.int64)

    for k, (x, i, j) in enumerate(z):
        # Store 6 times each residue and an inverse on its image.
        if i == -1:
            r[k] = -eye
            inverse[k] = -eye
            factor = pow(2*d*pow(x-1, 2*d-1, p), -1, p)
            # Use (xi-1-t)^l for the moving numerator basis.
            f[k] = [np.array([factor*pow(x-1, l, p) % p for l in range(2*d-1)])]*3
        elif i == 0:
            w = ones - eye[j-1]
            r[k] = np.outer(w, eye[j-1])
            inverse[k] = np.outer(eye[j-1], w)*pow(2, -1, p) % p
        else:
            w = eye[i-1] - eye[j-1]
            r[k] = np.outer(w, w)
            inverse[k] = r[k]*pow(4, -1, p) % p
            u = lam(i, x)
            den = d*(c[i]-c[j])*pow(x, d-1, p)*(u-lam(6-i-j, x))
            factor = pow(den, -1, p)
            powers = [pow(x, l, p) for l in range(2*d-1)]
            q = powers + [u*v % p for v in powers[:d-1]]
            e[k] = np.outer(w, q)*factor % p

    r = r*pow(6, -1, p) % p
    inverse = inverse*6 % p
    assert not np.any(r.sum(0) % p)
    assert not np.any((r @ inverse % p @ r - r) % p)
    assert not np.any((pairing @ r - r.transpose(0, 2, 1) @ pairing) % p)
    pos = np.array([[x, int(i < 0)] for x, i, j in z], dtype=np.int64)
    diff = (pos[:, None] - pos[None, :]) % p
    inv = np.array([0] + [pow(i, -1, p) for i in range(1, p)])
    u = diff[:, :, 1]*inv[diff[:, :, 0]] % p

    def action(a, x):
        mat = (a @ r.reshape(size, -1) % p).reshape(size, 3, 3)
        values = (a @ x.reshape(size, -1) % p).reshape(x.shape)
        return (mat @ x - r @ values) % p

    def derivatives(x, sign):
        first = sign*action(u, x) % p
        second = sign*(action(-u*u % p, x) + action(u, first)) % p
        third = sign*(action(2*u**3 % p, x) + action(-u*u % p, first)
                      + action(u, second + sign*action(-u*u % p, x))) % p
        for y in (x, first, second, third):
            assert not np.any(y.sum(0) % p)
            assert not np.any((r @ inverse % p @ y - y) % p)
        return first, second, third

    def pair(y, x):
        return np.sum(y.transpose(0, 2, 1) @ pairing @ inverse % p @ x, axis=0) % p

    def joint(*vectors):
        a = np.concatenate([r, *vectors], axis=-1).reshape(3*size, -1)
        return rank(a, p) - 3

    e1, e2, e3 = derivatives(e, 1)
    f1, f2, f3 = derivatives(f, -1)
    for y, x in ((f, e), (f, e1), (f1, e)):
        assert not np.any(pair(y, x))
    product = pair(f1, e1)
    for y, x in ((f2, e), (f, e2)):
        assert not np.any((pair(y, x) + product) % p)
    rel = kernel(product, p)
    gamma = (2*pair(f2, e1) + pair(f1, e2)) % p
    assert not np.any((gamma + pair(f3, e)) % p)
    assert not np.any((pair(f, e3) + 2*pair(f1, e2) + pair(f2, e1)) % p)
    result = (joint(e), joint(e, e1), rank(product, p), rel.shape[1],
              joint(e, e1, e2 @ rel % p), rank(gamma @ rel % p, p))
    assert result == (61, 122, 41, 20, 142, 20)
    third = joint(e, e1, e2, e3)
    assert third == 244
    print("Surface", result, "third span", third)


if __name__ == "__main__":
    for prime in (2311, 3109):
        print("Prime", prime)
        surface(prime)
        sextic(prime)
