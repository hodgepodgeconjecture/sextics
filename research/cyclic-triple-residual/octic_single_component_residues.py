"""Exclude the X0 and Y0 single-component denominator reductions over Q5."""
from collections import Counter
from itertools import islice

import numpy as np

from low_degree_corrections import monomial_fields
from octic_five_adic_model import P, denominator_model, second_digit, substitute
from octic_shared_shear_lifts import integral_pairs
from octic_shear_pole_tests import independent_columns
from octic_three_coordinate_residues import exclude_pole_directions
from octic_unramified_shear_families import affine_space, rational_points


def verify():
    forms, _ = denominator_model(keep=4)
    ds, ns = integral_pairs()
    syzygies, multiples = independent_columns()
    fields = monomial_fields(3, (0, 0, 0), remove_euler=True)
    for component in (0, 3):
        indices = [j+1 for j, (i, _) in enumerate(fields) if i == component]
        basis = np.eye(36, dtype=np.int64)[:, indices]
        forms_on_slice = substitute(forms, basis, P)
        points = rational_points(len(indices))
        i, j = np.triu_indices(len(indices))
        counts = Counter()
        support_sizes = Counter()
        while batch := list(islice(points, 1024)):
            x = np.array(batch, dtype=np.int64).T
            counts['projective'] += x.shape[1]
            base = x[:, ~(forms_on_slice @ (x[i]*x[j]) % P).any(axis=0)]
            counts['base'] += base.shape[1]
            for p in (basis @ base).T:
                data = second_digit(forms, p)
                if data is None:
                    continue
                counts['through25'] += 1
                space = affine_space(*data)
                if space is None:
                    continue
                support = tuple(np.flatnonzero(p))
                support_sizes[len(support)] += 1
                assert set(support) <= {19, 20, 21, 22, 24}
                if len(support) <= 3:
                    continue  # Covered by the full sparse census.
                assert support in ((19, 20, 21, 22), (20, 21, 22, 24))
                dimension = exclude_pole_directions(p, *space, ds, ns, syzygies, multiples)
                counts['leading'] += bool(dimension)
        print(component, dict(counts), dict(support_sizes), flush=True)
        if component == 0:
            assert (counts['projective'], counts['base'], counts['through25']) == (781, 2, 0)
        else:
            assert (counts['projective'], counts['base'], counts['through25']) == (97656, 1406, 281)
            assert support_sizes == {1: 4, 2: 32, 3: 112, 4: 128}


if __name__ == '__main__':
    verify()
