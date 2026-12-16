"""Filtered Frobenius commutant over finite extensions at 37.

Cross-checks every coefficient by an independent expansion.
Requires Python 3.10+, NumPy, SymPy, PyYAML, python-flint 0.9.0 and C++17.
Prepared with OpenAI Codex assistance.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from cyclic_prym_middle import P, TERMS, annihilator, degrees, labels, modmat, replay, vectors


def coefficients(exe, inputs, outputs):
    """Supply one target exponent vector at a time, in label order."""
    a = np.array(inputs, dtype=np.int64)+1
    b = np.array(outputs, dtype=np.int64)+1
    exps = (P*a[:, None, :]-b[None, :, :]).reshape(-1, 6)
    n = exps.sum(axis=1)//6
    assert P == 37 and exps.min() >= 0
    args = np.column_stack((n, exps))
    data = "".join(" ".join(map(str, row))+"\n" for row in args.tolist())
    out = subprocess.check_output([exe], input=data.encode())
    return np.fromstring(out, dtype=np.int64, sep=" ").reshape(len(a), len(b))


def sectors():
    totals, first = Counter(), Counter()
    for m in product(range(5), repeat=6):
        if sum(m) % 6:
            continue
        w = ((1+m[2]) % 3, (m[0]+2*m[5]) % 3, (1+sum(m[3:])) % 2)
        opp = (-w[0] % 3, -w[1] % 3, w[2])
        totals[min(w, opp)] += 1
        if sum(m) == 6:
            first[w] += 1
    totals[0, 0, 0] += 1  # ambient class
    assert totals.pop((1, 0, 0)) == 372 and totals.pop((1, 0, 1)) == 376
    assert sorted(totals.values()) == [93, 97, 156, 176, 330, 332, 336, 338]
    for sign in (0, 1):
        assert (first[1, 0, sign], first[2, 0, sign]) == (41, 26)


def other_pair(exe, folder):
    # The positive T sign in the other parity has no step zero.
    # Compute first-step entries directly and through multiplication by P(Z).
    def odd(q):
        return [m for m in vectors(6, 6*q) if m[2] % 3 == 1
                and (m[0]+2*m[5]) % 3 == 0 and sum(m[3:]) % 2 == 0]

    first, second = odd(1), odd(2)
    N, free = annihilator(1, first)
    assert (len(first), len(free)) == (27, 26)
    direct = coefficients(exe, first, first)
    alt = Path(folder)/"other"
    src = Path(__file__).with_name("cyclic_prym_middle.cpp")
    subprocess.run(["c++", "-std=c++17", "-O3", src, "-o", alt], check=True)
    data = subprocess.check_output([alt, str(P), "1", "0", "0", "first"])
    via = np.fromstring(data, dtype=np.int64, sep=" ").reshape(len(first), len(second))
    M = np.array([[TERMS.get(tuple(a[i]-b[i] for i in range(6)), 0)
                   for b in first] for a in second], dtype=np.int64)
    assert np.array_equal(direct, via@M % P**3)
    assert not (direct % P).any()
    W = N@(-direct//P) % P
    A = W[:, free]
    assert not ((A@N-W) % P).any()
    U = modmat(A)
    assert degrees(U.charpoly()) == [1, 1, 1, 1, 1, 4, 6, 11]
    assert int(U.det()) == 14 and int((U**6).det()) == P-1
    print("Other parity, plus sign, first determinant", U.det(), "sixth power", (U**6).det())


def array(m):
    return np.asarray(m.tolist(), dtype=np.int64)


def arrows(A, B, D):
    inv = array(modmat(A).inv())
    out = [B]
    for _ in range(5):
        out.append((D@out[-1] % P)@inv % P)
    return np.stack(out)


def check_pair(h, k, blocks):
    # X maps row coordinates from sign h into sign k.
    length = (4, 6)[k]
    left = blocks[h][:length]
    right = blocks[k][:length]
    a, b = left.shape[2], right.shape[2]
    full = np.column_stack(right)
    T = modmat(full)
    assert T.rank() == 119
    ker, r = T.nullspace()
    assert r == length*b-119 and r >= 24
    # Only 24 columns are needed. Check independence and annihilation.
    K = array(ker)[:, :24]
    assert not (full@K % P).any() and modmat(K).rank() == 24
    K = K.reshape(length, b, 24)
    # E[z,i,s,t] = sum_j C_{h,j}[i,s] K[j,t,z].
    # Multiplication by flattened X gives the 24 required column relations.
    E = np.einsum("jis,jtz->zist", left, K, optimize=True)
    equations = E.reshape(24*119, a*b) % P
    if h == k:
        identity = np.eye(a, dtype=np.int64).reshape(-1)
        assert not (equations@identity % P).any()
    rank = modmat(equations).rank()
    assert rank == a*b-int(h == k)
    print("Signs", h, k, "rank", rank, "in", a*b, "entries")


def main():
    blocks = {}
    entries = 0
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/"middle_check"
        src = Path(__file__).with_name("cyclic_prym_middle_check.cpp")
        subprocess.run(["c++", "-std=c++17", "-O3", src, "-o", exe], check=True)

        def inspect(h, values, A, B, D):
            nonlocal entries
            first, second = labels(1, h), labels(2, h)
            assert np.array_equal(coefficients(exe, first+second, second), values)
            if h == 1:
                assert int(modmat(A).det()) == 1
            entries += values.size
            blocks[h] = arrows(A, B, D)

        replay(inspect)
        sectors()
        other_pair(exe, folder)
    assert entries == 392001
    print("Independent coefficient checks", entries, "mod", P**3)
    for h, k in product(range(2), repeat=2):
        check_pair(h, k, blocks)


if __name__ == "__main__":
    main()
