"""Exclude all ordinary base denominators with a triple center over the (X0,Y0) line."""
from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from nonic_base_denominators import base_family, write_rows
from nonic_common_field import first_equation_chart
from nonic_field_elimination import primitive
from nonic_target_elliptic import cubic_family
from nonic_varying_cubic_obstruction import chart_equations, eliminate_mixed, quartic_dual


def triple_equations():
    _, denominators = base_family()
    chart = cubic_family(denominators)
    family, _, _, _, _ = first_equation_chart((0,)*5)
    scales = []
    for j, d in enumerate(denominators):
        m, v = next(iter(family[j][0].items()))
        scale = sp.Rational(d.coeff_monomial(m), v)
        assert all(d.coeff_monomial(t) == scale*c for t, c in family[j][0].items())
        scales.append(scale)
    embedding = sp.diag(sp.diag(*scales)*chart, sp.eye(231))
    equations = chart_equations(embedding)
    assert embedding.shape == (259, 250) and len(equations) == 1816

    # A pair of ordinary coefficients have opposite mixed terms. Their sum
    # on the full chart is a nonzero multiple of the origin coordinate times v18.
    target = (0, 18)
    signatures = defaultdict(set)
    for row in sorted(equations, key=len):
        signature = tuple(sorted((k, v) for k, v in row.items() if k != target))
        opposite = tuple((k, -v) for k, v in signature)
        coefficient = row.get(target, 0)
        if any(v != -coefficient for v in signatures.get(opposite, ())):
            break
        signatures[signature].add(coefficient)
    else:
        raise AssertionError('Missing rational linear combination isolating v0*v18')
    print('A rational two-row identity forces v18=0 on the affine chart.', flush=True)

    # The origin coordinate is nonzero for every actual denominator. Set v18=0.
    reduced = []
    for row in equations:
        terms = {(i-(i>18), j-(j>18)): c for (i, j), c in row.items() if i != 18 and j != 18}
        if terms:
            reduced.append(primitive(terms))
    assert len(reduced) == 1816
    return eliminate_mixed(reduced, 18, (4158, 1783, 31))


def triangular_quintic_test(quadrics, n, path, binary, expected, seed=401):
    """Test quintic spanning, using one triangular rewriting per eligible monomial."""
    quartics, space = quartic_dual(quadrics, n, path, binary)
    qindex = {m: i for i, m in enumerate(quartics)}
    quintics = list(combinations_with_replacement(range(n), 5))
    index = {m: i for i, m in enumerate(quintics)}
    count = space.shape[1]
    # In echelon order each free quartic is the last nonzero entry of its dual vector.
    free = np.array([np.flatnonzero(column)[-1] for column in space.T])
    assert np.array_equal(space[free], np.eye(count, dtype=int))
    is_free = set(free)
    parent = np.array([[index[tuple(sorted((i,)+quartics[t]))] for t in free] for i in range(n)])
    levels = np.zeros(len(quintics), dtype=int)
    groups, constraints = defaultdict(list), defaultdict(list)
    terminals = []
    for u in reversed(range(len(quintics))):
        monomial = quintics[u]
        options = []
        for k, i in enumerate(monomial):
            if k and i == monomial[k-1]:
                continue
            t = qindex[monomial[:k]+monomial[k+1:]]
            if t not in is_free:
                successors = parent[i, space[t] != 0]
                assert (successors > u).all()
                options.append((int(levels[successors].max(initial=0))+1, i, t))
        if not options:
            terminals.append(u)
            continue
        level, i, t = min(options)
        levels[u] = level
        groups[level, i].append((u, t))
        for _, j, q in options:
            if j != i:
                constraints[j].append((u, q))

    width = len(terminals)
    assert (count, width) == expected
    # Each dot product sums at most count nonnegative multiples, bounded by 100^2.
    # Binary floating point thus computes integer matrix products exactly.
    dtype = np.float32 if count*100**2 < 2**24 else np.float64
    assert count*100**2 < 2**53
    def multiply(t, values):
        return (space[t].astype(dtype) @ values).astype(np.int64) % 101
    evaluations = np.zeros((len(quintics), width), dtype=np.uint8)
    evaluations[terminals, np.arange(width)] = 1
    for (_, i), entries in sorted(groups.items()):
        u, t = np.array(entries).T
        values = evaluations[parent[i]].astype(dtype)
        for k in range(0, len(u), 256):
            evaluations[u[k:k+256]] = multiply(t[k:k+256], values)

    # A fixed subsample suffices if it gives a full-rank minor. The computation
    # uses the measured rank, so the choice of the subset has no probabilistic role.
    alternatives = [(i, u, t) for i, entries in sorted(constraints.items()) for u, t in entries]
    order = np.random.default_rng(seed).permutation(len(alternatives))[:4*width]
    samples = defaultdict(list)
    for k in order:
        i, u, t = alternatives[k]
        samples[i].append((u, t))
    def rows():
        for i, entries in samples.items():
            u, t = np.array(entries).T
            values = evaluations[parent[i]].astype(dtype)
            for k in range(0, len(u), 256):
                residual = (multiply(t[k:k+256], values)-evaluations[u[k:k+256]]) % 101
                for r in residual:
                    ix = np.flatnonzero(r)
                    if len(ix):
                        yield ix, r[ix]
    data = path/'rows'
    write_rows(data, width, rows())
    rank = int(subprocess.check_output([binary, data], text=True))
    assert rank == width, (rank, width)
    print(f'Quartic dual dimension {count}; triangular quintic test has full rank {width}.', flush=True)


if __name__ == '__main__':
    quadrics = triple_equations()
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        binary = path/'rank'
        subprocess.run(['c++', '-O3', '-std=c++17', Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                        '-o', binary], check=True)
        triangular_quintic_test(quadrics, 18, path, binary, (1149, 3417))
