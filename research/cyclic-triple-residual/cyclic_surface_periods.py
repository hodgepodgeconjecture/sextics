"""Fermat symbol checks for cyclic-surface-test.md. Run with assertions enabled."""
from collections import Counter
from itertools import product
from math import prod
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from cyclic_two_parameter_simplicity import MOVES, layers
from small_denominator_bound import add, weight, source, echelon

V = (0, 0, 1)
DUAL = (1, 0, 1)
OMEGA = (0, 0, 0)
CONJ = (1, 0, 0)
BOX = tuple(m for m in product(range(5), repeat=6) if sum(m) % 6 == 0)
PROTECTED = [m for m in BOX if sum(m) == 6 and weight(m) in (V, DUAL)]
EVEN = [m for m in BOX if sum(m) == 6 and weight(m) in (OMEGA, CONJ)]


def sizes():
    counts = Counter((weight(m), sum(m)//6) for m in BOX)
    dims = {key: [counts[key, i] for i in range(5)]
            for key in product(range(3), range(3), range(2))}
    assert V == weight(source) and source in PROTECTED
    assert dims[V] == [0, 41, 119, 26, 0] and dims[DUAL] == dims[V][::-1]
    assert dims[OMEGA] == [1, 41, 120, 26, 0] and dims[CONJ] == dims[OMEGA][::-1]
    assert max(sum(d) for k, d in dims.items() if k not in (V, DUAL, OMEGA, CONJ)) == 169
    assert len(PROTECTED) == len(EVEN) == 67
    assert [m for m in PROTECTED if weight(m) == V] == layers()[0]
    assert set(m for m in PROTECTED if weight(m) == DUAL) == {
        tuple(4-i for i in m) for m in layers()[2]}
    print("Both protected layers verified. The 14 smaller sectors have rank at most 169.")


def small_rows(box, prime):
    # Separate ordinary multiplication for the first 15 rows.
    result = []
    inv6 = pow(6, -1, prime)
    pos = {m: i for i, m in enumerate(box)}
    for k in range(5):
        for i in range(k+1):
            choices = [MOVES[0]]*i+[MOVES[1]]*(k-i)
            row = np.zeros(len(box), dtype=np.int64)
            for terms in product(*(list(move.items()) for move in choices)):
                m = (0,)*6
                for t, _ in terms:
                    m = add(m, t)
                if any(x % 6 == 5 for x in m):
                    continue
                value = prod(c for _, c in terms)
                for x in m:
                    for a in range(x//6):
                        value = value*(x % 6+1+6*a)*inv6 % prime
                row[pos[tuple(x % 6 for x in m)]] += value
            result.append(row % prime)
    return np.array(result)


def derivatives(exe, prime):
    box = [m for m in BOX if weight(m) == OMEGA]
    args = [str(prime)]
    for move in MOVES:
        assert len(move) == 6
        for m, c in move.items():
            assert weight(m) == OMEGA
            args.append(" ".join(map(str, (c,)+m)))
    args += [" ".join(map(str, m)) for m in box]
    run = subprocess.run([exe], input="\n".join(args)+"\n", text=True,
                         capture_output=True, check=True)
    rows = np.fromstring(run.stdout, dtype=np.int64, sep=" ").reshape(190, 188)
    assert np.array_equal(rows[:15], small_rows(box, prime))
    assert len(echelon(rows[:171], prime=prime)[1]) == 171
    assert len(echelon(rows, prime=prime)[1]) == 188
    print(f"At {prime}, ranks through orders 17 and 18 are 171 and 188.")


if __name__ == "__main__":
    sizes()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"periods"
        subprocess.run([os.getenv("CXX", "c++"), "-std=c++17", "-O3",
                        Path(__file__).with_suffix(".cpp"), "-o", exe], check=True)
        for p in (101, 109):
            derivatives(exe, p)
