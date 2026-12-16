"""Supplement to cyclic_surface_inertia.py. Run with assertions enabled.

Build the 360-curve intersection matrix by deck cosets, without character
tables. Check ranks by integer projector traces and rerun (10) in C++.
"""
from itertools import combinations, product
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

VERTICES = list("ABCD")
SLOTS = ["AB", "CD", "AC", "BD", "AD", "BC"]
TYPES = VERTICES + SLOTS
GROUP = np.array(list(product(range(6), repeat=5)), dtype=np.int64)
WEIGHTS = 6**np.arange(4, -1, -1, dtype=np.int64)


def meet(i, j):
    if i == j:
        return False
    if min(len(i), len(j)) == 1:
        return bool(set(i) & set(j))
    return set(i).isdisjoint(j)


def incidence():
    # Work modulo simultaneous scaling by subtracting the last slot.
    gen = {}
    for i in TYPES:
        g = np.array([int(i in slot) for slot in SLOTS], dtype=np.int64)
        gen[i] = (g[:5] - g[5]) % 6

    label, actions = {}, {k: [] for k in TYPES}
    for block, i in enumerate(TYPES):
        neighbors = [gen[j] for j in TYPES if meet(i, j)]
        assert len(neighbors) == 3
        subgroup = np.array(list(product(range(6), repeat=3))) @ neighbors % 6
        ids = np.full(len(GROUP), -1, dtype=np.int64)
        reps = []
        for g, point in enumerate(GROUP):
            if ids[g] >= 0:
                continue
            ids[(point+subgroup) % 6 @ WEIGHTS] = len(reps)
            reps.append(point)
        assert len(reps) == 36 and np.all(np.bincount(ids) == 216)
        assert ids[gen[i] @ WEIGHTS] == ids[0]
        label[i] = 36*block + ids
        for k in TYPES:
            actions[k].extend(label[i][(np.array(reps)+gen[k]) % 6 @ WEIGHTS])

    matrix = -6*np.eye(360, dtype=np.int64)
    for i, j in combinations(TYPES, 2):
        if meet(i, j):
            # A common group representative gives an intersection.
            matrix[label[i], label[j]] = matrix[label[j], label[i]] = 1
    assert np.all((matrix == 1).sum(axis=1) == 18)
    actions = {k: np.array(p) for k, p in actions.items()}
    for p in actions.values():
        assert np.array_equal(np.sort(p), np.arange(360))
        assert np.array_equal(matrix[p][:, p], matrix)
    return matrix, actions


def dimensions():
    matrix, actions = incidence()
    # The polynomial below acts by scale on the kernel. The zero product
    # checks its image lies there, so division by scale projects onto it.
    eye = np.eye(360, dtype=np.int64)
    kernel, scale = eye, 1
    for root in (12, -18, -12, -6):
        kernel = kernel @ (matrix - root*eye)
        scale *= -root
    assert not np.any(matrix @ kernel)
    image = scale*eye - kernel
    assert np.trace(image) == 280*scale

    def verify_fixed(keys, order, dimension):
        # Each averaging operator commutes with the image projector and
        # all other averages. Their product projects onto the common part.
        total, denominator = image, scale
        for k in keys:
            p = actions[k]
            step = p if order == 6 else p[p]
            idx = np.arange(360)
            summed = np.zeros_like(total)
            for _ in range(order):
                summed += total[idx]
                idx = step[idx]
            assert np.array_equal(idx, np.arange(360))
            total = summed
            denominator *= order
        assert np.trace(total) == dimension*denominator

    # Three sets of six group sums leave 20 dimensions per type.
    for block, i in enumerate(TYPES):
        rows = slice(36*block, 36*(block+1))
        maps = np.maximum(matrix[rows], 0)
        balanced = 36*np.eye(36, dtype=np.int64) - maps @ maps.T + 2
        assert not np.any(balanced @ maps)
        assert np.trace(balanced) == 20*36
        assert np.array_equal(balanced @ balanced, 36*balanced)

    for edge in ("AC", "AD", "BC", "BD"):
        for vertex in edge:
            verify_fixed([vertex, edge], 6, 70)
            verify_fixed([vertex, edge], 3, 96)
        verify_fixed([*edge, edge], 3, 64)
    for vertex in VERTICES:
        verify_fixed([vertex]+[e for e in ("AC", "AD", "BC", "BD") if vertex in e], 3, 64)
    print("Deck cosets and integer traces verified. Rank 280, balanced blocks 20,"
          " fixed dimensions 70, 96 and 64.", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions for the audit.")
    dimensions()
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp)/"inertia_audit"
        subprocess.run([os.getenv("CXX", "c++"), "-std=c++17", "-O3",
                        str(Path(__file__).with_suffix(".cpp")), "-o", str(binary)], check=True)
        subprocess.run([str(binary)], check=True)
