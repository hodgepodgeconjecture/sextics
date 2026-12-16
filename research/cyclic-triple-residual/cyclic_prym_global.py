"""Strong ordinarity constraints and the dimension 186 calculation.

Prepared with OpenAI Codex assistance. Run in the same directory as
cyclic_prym_middle.py with the dependencies of its replay.
"""

from math import prod

import numpy as np

from cyclic_prym_middle import P, modmat, replay


STEPS = ((41, 119, 26), (26, 119, 41))


def inspect(sign, values, A, B, D):
    """Test every simple column summand of the squarefree first matrix."""
    del values
    a, b, _ = STEPS[sign]
    I = np.eye(a, dtype=np.int64)
    expected = ({3: 40, 7: 17, 8: 15, 23: 6}, {10: 12, 16: 8})[sign]
    results = {}
    for f, e in modmat(A).charpoly().factor()[1]:
        r = f.degree()
        assert e == 1 and r not in results
        R = np.zeros(A.shape, dtype=np.int64)
        for c in reversed(f.coeffs()):
            R = (R @ A + int(c)*I) % P
        ker, dim = modmat(R).nullspace()
        K = np.asarray(ker.tolist(), dtype=np.int64)[:, :dim]
        assert dim == r == modmat(K).rank() and not (R @ K % P).any()
        cols = [B @ K % P]
        n = expected[r]
        for _ in range(n - 1):
            cols.append(D @ cols[-1] % P)
        assert modmat(np.column_stack(cols)).rank() == b
        results[r] = n
    assert results == expected and sum(results) == a
    print('sign', sign, 'all middle ranks 119, (first degree, blocks)', sorted(results.items()))


def prefix_weight(r, steps):
    first, middle, _ = steps
    return r + max(0, r - first) + max(0, r - first - middle)


def graded():
    assert [prefix_weight(186, s) for s in STEPS] == [357, 387]
    deficits = [4*r - sum(prefix_weight(r, s) for s in STEPS) for r in range(1, 186)]
    assert min(deficits) > 0
    print('proper equal ranks', len(deficits), 'minimum determinant deficit', min(deficits))

    options = []
    for m in range(2, 187):
        if 186 % m:
            continue
        n = 186 // m
        for a in range(1, m):
            for b in range(1, n):
                if a*b == 41:
                    options.append((m - a)*(n - b))
    assert sorted(options) == [42, 42, 52, 52]
    print('possible opposite extremes for a tensor product', sorted(set(options)))


def roots(kind, rank):
    """Positive roots in the simple root basis for simply laced diagrams."""
    edges = [(i - 1, i) for i in range(1, rank - int(kind != 'A'))]
    if kind == 'D':
        edges.append((rank - 3, rank - 1))
    elif kind == 'E':
        assert rank == 6
        edges.append((2, 5))
    else:
        assert kind == 'A'
    near = [[] for _ in range(rank)]
    for i, j in edges:
        near[i].append(j)
        near[j].append(i)
    out = set()
    queue = [tuple(int(i == j) for i in range(rank)) for j in range(rank)]
    while queue:
        a = queue.pop()
        if a in out:
            continue
        out.add(a)
        for i in range(rank):
            if 2*a[i] - sum(a[j] for j in near[i]) == -1:
                t = list(a)
                t[i] += 1
                queue.append(tuple(t))
    count = {'A': rank*(rank + 1)//2, 'D': rank*(rank - 1), 'E': 36}
    assert len(out) == count[kind]
    return sorted(out)


def small_weights(kind, rank):
    """Count nontrivial dominant highest weights of dimension at most 186."""
    positive = roots(kind, rank)
    denom = prod(sum(r) for r in positive)
    count = 0
    largest = 0

    def search(start, vector):
        nonlocal count, largest
        for i in range(start, rank):
            shifted = [x + r[i] for x, r in zip(vector, positive)]
            dim, rem = divmod(prod(shifted), denom)
            assert rem == 0
            if dim > 186:
                continue
            assert dim < 186
            count += 1
            largest = max(largest, dim)
            search(i, shifted)

    search(0, [sum(r) for r in positive])
    return count, largest


def classify():
    for kind, ranks in [('A', range(2, 19)), ('D', (5, 7)), ('E', (6,))]:
        results = [small_weights(kind, n) for n in ranks]
        print(kind, 'weights tested', sum(z[0] for z in results),
              'largest admitted dimension', max(z[1] for z in results))


if __name__ == '__main__':
    graded()
    classify()
    replay(inspect)
