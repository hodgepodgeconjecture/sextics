"""Cyclicity of a fourth-order input to the full wave adjoints.

Python 3.10+, SymPy and python-flint 0.9. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations_with_replacement

from flint import nmod_mat

from cyclic_prym_wave import A, B, C, H, at, base, p


def differentiate(g, m, b, j):
    """Numerator of a derivative, using B^b (6p)^m and the common form phi."""
    value = 6*g.diff(j)*p-(6*m+1)*g*p.diff(j)
    if j == B and b:
        return value*B-6*b*g*p
    return value


def columns():
    # Apply 9 times the adjoint. Written denominators omit the factor 9.
    f = 6*p-(2*A*p.diff(A)+3*B*p.diff(B)+4*C*p.diff(C))
    g = -8*A*C*f
    g = -2*A*differentiate(g, 1, 2, B)-B**2*differentiate(g, 1, 2, C)
    g = differentiate(differentiate(g, 2, 3, C), 3, 3, C)
    q = at(p)
    v, = q.ring.gens
    cols = [6*(v**j).diff(v)*q-31*v**j*q.diff(v) for j in range(63)]
    for i in range(3):
        for word in combinations_with_replacement(range(3), i):
            if word == (1, 1):
                continue
            r = g
            for m, t in enumerate(word):
                r = differentiate(r, 4+m, 3+word[:m].count(1), base[t])
            cols.append(at(r)*q**(2-i))
    cols.append(at(H)*q**5)
    assert len(cols) == 73 and max(u.degree() for u in cols) == 72
    return [[int(g.get((i,), 0)) for i in range(73)] for g in cols]


if __name__ == "__main__":
    matrix = columns()
    for prime, expected in ((1009, 982), (1013, 533)):
        d = nmod_mat([[i % prime for i in r] for r in matrix], prime).det()
        assert d == expected
        print("Rank 73, determinant modulo", prime, d)
