"""Volume periods and Chern numbers. Prepared with OpenAI Codex assistance."""

from itertools import product
from math import factorial

import numpy as np
import sympy as sp

from small_denominator_bound import polynomial, source, weight


def volume():
    diagonal = {tuple(6*int(i == j) for i in range(6)): 7 for j in range(6)}
    velocity = [m for m in polynomial if max(m) < 6]
    assert len(velocity) == 6 and polynomial == {**diagonal, **dict.fromkeys(velocity, 5)}
    assert all(weight(m) == (0, 0, 0) for m in velocity)
    assert source == (3, 0, 0, 3, 0, 0)
    box = [m for m in product(range(5), repeat=6) if sum(m) == 6]
    labels = [m for m in box if weight(m) == (0, 0, 0)]
    assert len(labels) == 41
    assert [sum(weight(m) == (j, 0, 1) for m in box) for j in (0, 1)] == [41, 26]
    assert weight(source) == (0, 0, 1)

    # Write every six-tuple of multiplicities with sum <= 41 as b+6c.
    # The residues of the resulting monomial depend only on b.
    n = 41
    b = np.array(list(product(range(6), repeat=6)), dtype=np.int64)
    c = np.array([r for r in product(range(n//6+1), repeat=6) if sum(r) <= n//6],
                 dtype=np.int64)
    rows = b @ velocity % 6
    cols = {m: i for i, m in enumerate(labels)}
    good = [(b[i], cols[tuple(r)]) for i, r in enumerate(rows) if tuple(r) in cols]
    scale = 6*c.sum(axis=1)
    for prime in (1009, 1013):
        assert sp.isprime(prime)
        fact = np.array([factorial(i) % prime for i in range(n+1)])
        inv = np.array([pow(int(z), -1, prime) for z in fact])
        factor = [int(i < 5) for i in range(6)]
        for a in range(6, 6*n+1):
            factor.append(factor[a-6]*(a-5)*pow(6, -1, prime) % prime)
        factor = np.array(factor)
        out = np.zeros((n+1, n), dtype=np.int64)
        for residue, j in good:
            mult = residue + 6*c[scale <= n-residue.sum()]
            order = mult.sum(axis=1)
            terms = fact[order]
            for mi, ai in zip(mult.T, (mult @ velocity).T):
                terms = terms*inv[mi]*factor[ai] % prime
            np.add.at(out[:, j], order, terms)
        out %= prime
        assert not out[0].any()
        assert set(np.nonzero(out[1])[0]) == {cols[m] for m in velocity}
        det = int(sp.Matrix(out[1:].tolist()).det(method="domain-ge")) % prime
        assert det
        print(f"orders 1 through {n}, lexicographic labels, determinant {det} modulo {prime}")


def chern():
    x, h, t, K, d, L = sp.symbols("x h t K d L")
    tx = sp.series((1+x*h)**6/(1+6*x*h), x, 0, 4).removeO()
    assert tx == 1 + 15*h**2*x**2 - 70*h**3*x**3
    imm = sp.expand((1+x*t)*(1-K*x+d*x**2)*(1+x*(K-t)))
    assert imm.coeff(x, 2) == d-K**2+t*K-t**2
    assert sp.expand(imm.coeff(x, 3)+t*K**2) == K*d + K*t**2
    # t^2 comes from the base, so Kd and K t^2 vanish.
    n = sp.series(tx/(1+x*t), x, 0, 4).removeO().expand()
    e2 = n.coeff(x, 2)+L*(L-t)
    assert sp.expand(n.coeff(x, 3)-(L-t)*e2) == (
        -70*h**3-15*L*h**2+2*t*L**2-2*t**2*L-L**3)
    assert sp.Rational(4, 225) < sp.Rational(1, 35)
    print("Chern identities and Hodge index constants passed")


if __name__ == "__main__":
    volume()
    chern()
