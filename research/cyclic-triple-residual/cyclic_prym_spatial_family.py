"""Surface trace and the transverse derivative in the 38-coefficient family.

Use Python 3.10+, NumPy and python-flint 0.9.
Prepared with OpenAI Codex assistance.
"""

from collections import Counter
from itertools import combinations_with_replacement
from flint import nmod_mat
import numpy as np

from cyclic_prym_spatial_determinant import basis, curve, mat, mon, odd, p, plus, quotient

symbols = "uvTxyw"
weights = (2, 0, 0, 3, 3, 1)
mixed = ("uuuvxy", "uuuTTT", "uuxyww", "uvyyyw", "vTTTxy")
extra = "TTTuwy"
first = ("xxx", "yyy", "www", "uvw", "Tuw")


def words(d, w=3, b=0):
    for m in combinations_with_replacement(range(6), d):
        if sum(weights[i] for i in m) % 6 == w and (m.count(3) - m.count(4)) % 3 == b:
            yield "".join(symbols[i] for i in m)


def label(word):
    return tuple(word.count(x) for x in symbols)


def comparison():
    params = list(words(6, 0))
    probes = list(words(6))
    middle = [u for u in words(12) if max(label(u)) <= 4]
    assert (len(params), len(probes), len(middle)) == (38, 32, 104)
    assert all(max(label(v)) <= 4 for v in probes)
    assert Counter((u.count("T") + 1) % 3 for u in probes) == {1: 17, 2: 10, 0: 5}
    assert Counter((u.count("T") + 1) % 3 for u in middle) == {1: 41, 2: 41, 0: 22}
    products = {plus(label(t), label(n)) for t in params for n in probes}
    assert all(label(y) in products for y in middle)
    print("Parameters and primitive pieces", len(params), len(probes), len(middle), len(probes))

    size, rank, rows = quotient(curve()[1], 7, odd)
    assert p == 13 and size == (20, 31) and rank == 19 and rows.shape == (16, 1, 20)
    # On the diagonal of the c-adic test only the original curve at c=0 enters.
    where = [basis(7, odd).index(mon("v" + u.replace("T", "v"))) for u in probes]
    counts = (13, 9, 5, 4, 1)
    assert Counter(t.count("T") for t in probes) == dict(enumerate(counts))
    tests = []
    for j, n in enumerate(counts):
        mask = np.array([int(u.count("T") == j) for u in probes])
        tests.append(rows[:n, 0, where] * mask)
    det = int(mat(np.vstack(tests)).det())
    assert det == 2
    print("Diagonal blocks", counts, "determinant", det, "modulo", p)


def transverse(prime, b):
    """Multiply the probes by the omitted mixed term, modulo the six gradients."""
    coeff = 5 * pow(7, -1, prime) % prime
    out = list(map(label, words(12, 3, b)))
    index = {u: i for i, u in enumerate(out)}
    assert (len(index), sum(max(m) <= 4 for m in out)) == (355, 100)
    high = [m for m in out if max(m) >= 5]
    J = np.zeros((len(out), len(high)), dtype=np.int64)
    for i, m in enumerate(high):
        k = next(j for j, x in enumerate(m) if x >= 5)
        u = list(m)
        u[k] -= 6
        J[index[m], i] = 6
        for word in mixed:
            a = label(word)
            if a[k]:
                J[index[plus(u, a)], i] += coeff * a[k]

    def column(word):
        col = np.zeros(len(out), dtype=np.int64)
        col[index[label(word + extra)]] = 1
        return col

    def rank(A):
        return nmod_mat((A % prime).tolist(), prime).rank()

    assert rank(J) == len(high) == 255
    probes = list(words(6)) if b == 2 else [u + "uwy" for u in first]
    assert len(probes) == (32 if b == 2 else 5)
    gain = rank(np.column_stack([J] + [column(word) for word in probes])) - len(high)
    assert gain == (27 if b == 2 else 5)
    if b == 2:
        expected = [
            2 * column(u + "TTT") + coeff * (column(u + "uuu") + column(u + "vxy"))
            for u in first
        ]
        assert rank(np.column_stack(expected)) == 5
        assert rank(np.column_stack([J] + expected)) == 255
    print(prime, "output character", b, "gradient columns and gain", len(high), gain)


if __name__ == "__main__":
    comparison()
    for prime in (13, 1013):
        for b in (2, 1):
            transverse(prime, b)
