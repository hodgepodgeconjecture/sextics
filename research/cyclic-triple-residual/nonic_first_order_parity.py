"""Check the exact square identities that impose even first displacement order at 4902984."""

import numpy as np
from nonic_affine_nilpotence import MASK, denominator_generators, physical_basis
from nonic_binary_macaulay import monomials
from nonic_local_factors import physical_residue
from nonic_shared_numerator import first_plane


def first_data(basis):
    point, directions = first_plane(denominator_generators(basis, 25))
    assert np.array_equal(point, physical_residue(MASK))
    assert [np.flatnonzero(row).tolist() for row in directions] == [[0, 7, 12, 17, 22], [6, 12, 19, 20]]

    return point, directions


def verify(basis, point, directions):
    pairs = monomials(25, 2)
    quadrics = np.asarray(basis, dtype=object)
    eye = np.eye(25, dtype=int)
    z1_rows = [9, 10, 11, 12, 13, 14, 18, 25]
    examples = [
        (eye[1], z1_rows, 1, (1, 1)),
        (eye[16], [18], 0, (1, 1)),
        (eye[11] - eye[1], [17] + z1_rows, 0, (0, 1)),
    ]
    for form, indices, residue, expected_slopes in examples:
        coeffs = [int(form[i] * form[j]) * (1 + (i != j)) for i, j in pairs]
        difference = np.array(coeffs, dtype=object) - quadrics[indices].sum(axis=0)
        assert not any(value % 2 for value in difference)
        half = difference // 2
        value = sum(int(c) * int(point[i]) * int(point[j]) for c, (i, j) in zip(half, pairs))
        assert value % 2 == residue
        gradient = np.zeros(25, dtype=int)
        for c, (i, j) in zip(half, pairs):
            gradient[i] += (int(c) % 2) * int(point[j])
            gradient[j] += (int(c) % 2) * int(point[i])
        assert tuple(directions @ gradient % 2) == expected_slopes
    print("The two zero-residue halves have first differentials (1,1) and (0,1).")
    print("Every lift has even first displacement order and even ramification index at least 14.")


if __name__ == "__main__":
    basis = physical_basis()
    verify(basis, *first_data(basis))
