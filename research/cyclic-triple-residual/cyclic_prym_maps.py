"""Middle periods and multiplication for the threefold map test. Codex assisted."""

from pathlib import Path
import subprocess
import tempfile

import numpy as np
import sympy as sp

from cyclic_prym_period_kernel import direct_check
from small_denominator_bound import monomials, polynomial, source, weight


def determinant(rows, p):
    m = np.array(rows, dtype=np.int64)
    n = len(m)
    assert m.shape == (n, n) and 0 <= m.min() <= m.max() < p <= 131
    value = 1
    for i in range(n):
        k = next(j for j in range(i, n) if m[j, i])
        if k != i:
            m[[i, k]] = m[[k, i]]
            value = -value
        a = int(m[i, i])
        value = value*a % p
        m[i] = m[i]*pow(a, -1, p) % p
        m[i+1:] = (m[i+1:] - m[i+1:, i:i+1]*m[i]) % p
    assert np.array_equal(np.tril(m), np.eye(n, dtype=np.int64))
    return value


def main():
    diagonal = {tuple(6*int(i == j) for i in range(6)): 7 for j in range(6)}
    mixed = {m for m in polynomial if max(m) < 6}
    assert polynomial == {**diagonal, **dict.fromkeys(mixed, 5)}
    assert source == (3, 0, 0, 3, 0, 0)
    labels = [m for d in range(0, 25, 6) for m in monomials(d) if weight(m) == (0, 0, 0)]
    first, middle = [[m for m in labels if max(m) <= 4 and sum(m) == d] for d in (6, 12)]
    assert (len(labels), len(first), len(middle)) == (10942, 41, 120)
    assert first == sorted(first) and middle == sorted(middle)
    g1 = [int(m in mixed) for m in first]
    assert sum(g1) == 6

    matrix = sp.Matrix([[int(tuple(x-y for x, y in zip(b, a)) in mixed) for a in first]
                        for b in middle])
    pivots = list(matrix.T.rref()[1])
    assert len(pivots) == 41
    assert matrix[pivots, :].det(method="domain-ge") == 4
    print("Multiplication by S has rank 41, first independent rows give determinant 4",
          flush=True)

    source_path = Path(__file__).with_name("cyclic_prym_period_kernel.cpp")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "middle"
        subprocess.run(["g++", "-O3", "-std=c++17", "-DMIDDLE_LAYER", source_path, "-o", exe],
                       check=True)
        for p, reverse, expected in ((127, 0, 101), (131, 1, 86)):
            data = [p, len(labels), reverse, *(x for m in labels for x in m), *g1]
            result = subprocess.run([exe], input=" ".join(map(str, data)), text=True,
                                    check=True, capture_output=True)
            rows = [list(map(int, line.split())) for line in result.stdout.splitlines()]
            assert [r[0] for r in rows] == list(range(1, 122))
            assert all(len(r) == 203 and all(0 <= x < p for x in r) for r in rows)
            assert rows[0][1:42] == rows[0][162:] == g1
            assert all(not any(r[1:42]) for r in rows[1:])
            assert not any(rows[0][42:162])
            direct_check(rows, p, first, middle)
            value = determinant([r[42:162] for r in rows[1:]], p)
            assert value == expected
            print("Middle orders 2 through 121, expansion through 6, determinant", value,
                  "modulo", p, flush=True)


if __name__ == "__main__":
    main()
