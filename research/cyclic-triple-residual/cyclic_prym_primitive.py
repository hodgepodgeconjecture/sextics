"""Test pure middle subobjects on the whole primitive H4 at 37.

Python 3.10+, NumPy, SymPy, PyYAML, python-flint 0.9.0 and C++17.
Prepared with OpenAI Codex assistance.
"""
import argparse
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import sympy as sy

from cyclic_prym_centralizer import coefficients
from cyclic_prym_middle import HERE, P, TERMS, annihilator, modmat, record, vectors


def weight(m):
    return m[2] % 3, (m[0]+2*m[5]) % 3, sum(m[3:]) % 2


def indices(q, h):
    return [m for m in vectors(6, 6*q) if weight(m) == h]


def block(exe, check, h):
    zero, first, second = (indices(i, h) for i in range(3))
    N, free = annihilator(2, second)
    n = len(free)
    assert n == sum(1 for m in second if max(m) <= 4)
    assert np.array_equal(N[:, free], np.eye(n, dtype=np.int64))
    M = np.array([[TERMS.get(tuple(x-y for x, y in zip(a, b)), 0)
                   for b in first] for a in second], dtype=np.int64)
    assert not (N@M % P).any()

    inputs = zero+first+second
    data = subprocess.check_output([exe, str(P), *map(str, h)])
    entries = np.fromstring(data, dtype=np.int64, sep=" ").reshape(len(inputs), len(second))
    assert np.all((entries >= 0) & (entries < P**3))
    if check is not None:
        assert np.array_equal(entries, coefficients(check, inputs, second))

    i, j = len(zero), len(zero)+len(first)
    H, S, T = entries[:i], entries[i:j], entries[j:]
    numerator = T-2*M@S
    if zero:
        assert zero == [(0,)*6] and h == (0, 0, 0)
        v = np.array([TERMS.get(r, 0) for r in first], dtype=np.int64)
        numerator += (M@v)[:, None]*H
    assert not (numerator % P**2).any()
    R = N@(numerator//P**2 % P) % P

    D = R[:, free]
    B = (R-D@N) % P
    columns = B
    ranks = []
    for _ in range(12):
        rank = modmat(columns).rank()
        assert not ranks or rank > ranks[-1]
        ranks.append(rank)
        if rank == n:
            break
        columns = np.column_stack((B, D@columns % P))
    assert ranks[-1] == n
    print("Weight", h, "dimension", n, "ranks", ranks, flush=True)
    return n, entries.size


def products():
    v, t, a, b = sy.symbols("v t a b")
    coords = 0, v, t, a*v, 0, b*t
    line = sum(c*sy.prod(z**e for z, e in zip(coords, m)) for m, c in TERMS.items())
    assert sy.expand(line-7*((1+a**6)*v**6+(1+b**6)*t**6)) == 0
    for x, y, z in product(range(1, 6), repeat=3):
        d = x*y*z
        c2 = x*y+y*z+x*z-6*(x+y+z)+36
        assert 6*d*c2-d*d == d*(6-x)*(6-y)*(6-z) > 0


def main(cross_check):
    record()
    products()
    total = entries = 0
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/"coefficients"
        check = Path(folder)/"independent" if cross_check else None
        for target, suffix in ((exe, ""), (check, "_check")):
            if target is not None:
                src = HERE/("cyclic_prym_middle"+suffix+".cpp")
                subprocess.run(["c++", "-std=c++17", "-O3", src, "-o", target], check=True)
        for h in product(range(3), range(3), range(2)):
            n, count = block(exe, check, h)
            total += n
            entries += count
    assert total == 1751 and entries == 2469843
    print("Total middle dimension", total, "coefficients", entries, "cross-checked", cross_check)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cross-check", action="store_true")
    main(parser.parse_args().cross_check)
