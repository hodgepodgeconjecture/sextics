"""Test all products of an invariant quadratic and a diagonal sextic residue over Q5."""
from collections import Counter

import numpy as np

from octic_five_adic_model import P, denominator_model, second_digit, substitute
from octic_fermat_triple_residues import diagonal_indices
from octic_shared_shear_lifts import integral_pairs
from octic_shear_pole_tests import independent_columns
from octic_three_coordinate_residues import exclude_pole_directions
from octic_unramified_shear_families import affine_space, rational_points


def verify():
    forms, _ = denominator_model(keep=4)
    ds, ns = integral_pairs()
    syzygies, multiples = independent_columns()
    ix = diagonal_indices().ravel()
    assert len(set(ix)) == 20
    restricted = substitute(forms, np.eye(36, dtype=np.int64)[:, ix], P)
    quadratics = np.array(list(rational_points(4)), dtype=np.int64)
    i, j = np.triu_indices(len(ix))
    totals = Counter()
    patterns = Counter()
    for a in rational_points(5):
        products = (np.asarray(a)[None, :, None]*quadratics[:, None, :] % P).reshape(-1, len(ix)).T
        totals['all'] += products.shape[1]
        values = restricted @ (products[i]*products[j]) % P
        for k in np.flatnonzero(~values.any(axis=0)):
            totals['base'] += 1
            p = np.zeros(36, dtype=np.int64)
            p[ix] = products[:, k]
            p = p * pow(int(p[np.flatnonzero(p)[0]]), -1, P) % P
            data = second_digit(forms, p)
            if data is None:
                continue
            totals['through25'] += 1
            space = affine_space(*data)
            if space is None:
                continue
            patterns[tuple(a)] += 1
            if tuple(a) in ((0, 0, 0, 1, 0), (0, 1, 0, 0, 0)):
                continue  # Y0 and X1 are excluded for every compatible cubic component.
            assert a == [1, 1, 1, 4, 1] and quadratics[k, -1] == 0
            exclude_pole_directions(p, *space, ds, ns, syzygies, multiples)
    assert totals == {'all': 121836, 'base': 1842, 'through25': 529}
    assert patterns == {(0, 0, 0, 1, 0): 156, (0, 1, 0, 0, 0): 140, (1, 1, 1, 4, 1): 31}
    print(dict(totals), 'last mixed residues excluded:', patterns[(1, 1, 1, 4, 1)], flush=True)


if __name__ == '__main__':
    verify()
