"""Restrict first directions at arbitrary ramification using a normalized square chart."""

import numpy as np
from nonic_affine_nilpotence import physical_basis
from nonic_binary_macaulay import monomials
from nonic_first_order_parity import first_data
from nonic_local_factors import translated_equations
from nonic_local_series import filtered_relations
from nonic_shared_numerator import right_solve
from nonic_three_factor_lifts import echelon, kernel
from nonic_weighted_denominator import square_data, packed_quadrics, multiples, additional_initials


def sqrt_chart(basis, point, directions):
    forms, residues, derivatives = square_data(basis, point, directions)
    _, pivots = echelon(np.array(forms, dtype=np.uint8))
    assert np.array_equal(forms[:, pivots], np.eye(len(forms), dtype=int))
    change = np.eye(25, dtype=object)
    weights = [0] * 25
    for j, row in zip(pivots, forms):
        change[j] = -row
        change[j, j] = 1
        weights[j] = 1
    quadrics = packed_quadrics(basis, weights, change, 2, 10)
    batches = [(2, [r[:2] for r in quadrics])]
    for degree, upper in ((3, 700), (4, 8722)):
        rows, rank = additional_initials(multiples(quadrics, degree), 2, upper, keep=2)
        assert rank == upper
        batches.append((degree, rows))
    center = point.copy()
    center[pivots] = residues
    plane = np.zeros((25, 2), np.uint8)
    plane[pivots] = derivatives
    assert len(echelon(plane)[1]) == 2
    assert np.flatnonzero(plane[:, 0] ^ plane[:, 1]).tolist() == [11]
    return batches, center, plane


def translated_jets(batches, center):
    # In O/(pi^2), the two coefficient planes give F_2[pi]/pi^2.
    # The units z_3=1 and pi^2=2 are fixed throughout.
    order = [3] + [j for j in range(25) if j != 3]
    generators = []
    tags = []
    slopes = []
    for degree, rows in batches:
        terms = monomials(25, degree)
        pos = {t: i for i, t in enumerate(terms)}
        perm = [pos[tuple(sorted(order[i] for i in t))] for t in terms]
        width = (len(terms) + 7) // 8

        def unpack(x):
            return np.unpackbits(np.frombuffer(x.to_bytes(width, "little"), np.uint8), bitorder="little")[
                : len(terms)
            ]

        low = np.array([unpack(a) for a, b in rows], np.uint8)
        high = np.array([unpack(b) for a, b in rows], np.uint8)
        ev = center[np.array(terms)].prod(1).astype(np.uint8)
        assert not (low @ ev % 2).any()
        tags.extend((high @ ev % 2).tolist())
        derivative = np.zeros((len(terms), 24), np.uint8)
        for i, term in enumerate(terms):
            for k, j in enumerate(term):
                if j != 3 and all(center[l] for l in term[:k] + term[k+1:]):
                    derivative[i, j-int(j > 3)] ^= 1
        slopes.extend(high @ derivative % 2)
        generators.append((degree, low[:, perm]))
    equations = translated_equations(center[order], generators)
    return [(c, row) for c, (_, row) in zip(tags, equations, strict=True)], np.array(slopes)


def implicit_slopes(equations, slopes):
    """Compute pi times the linear part after eliminating the unit Jacobian minor."""
    n = slopes.shape[1]
    jac = np.array([[row.get((i,), 0) for i in range(n)] for _, row in equations], np.uint8)
    _, dep = echelon(jac)
    _, selected = echelon(jac[:, dep].T)
    minor = jac[selected][:, dep]
    free = [i for i in range(n) if i not in dep]
    tangent = kernel(jac)
    assert np.array_equal(tangent[free], np.eye(len(free), dtype=np.uint8))
    constants = np.array([c for c, _ in equations], np.uint8)
    offset = np.zeros(n, np.uint8)
    offset[dep] = right_solve(minor, constants[selected, None])[:, 0]
    reduced = slopes @ tangent % 2
    for i, (_, row) in enumerate(equations):
        for term, c in row.items():
            assert c == 1
            if len(term) == 2:
                a, b = term
                if offset[a]:
                    reduced[i] ^= tangent[b]
                if offset[b]:
                    reduced[i] ^= tangent[a]
    reduced ^= jac[:, dep] @ right_solve(minor, reduced[selected]) % 2
    assert not reduced[selected].any()
    return reduced


def verify(basis, point, directions):
    batches, center, plane = sqrt_chart(basis, point, directions)
    equations, slopes = translated_jets(batches, center)
    reduced = implicit_slopes(equations, slopes)
    result = filtered_relations(equations, np.delete(plane, 3, axis=0), 8, linear_tags=reduced)
    # Nine degree-eight coefficients, one divided constant and eleven divided linear coefficients.
    expected = np.zeros((2, 21), np.uint8)
    expected[0, [0, 8]] = 1
    expected[1, 10] = 1
    assert np.array_equal(result, expected)
    print("The degree-eight restriction is A^8+B^8 with zero divided constant and all divided slopes zero.")


if __name__ == "__main__":
    basis = physical_basis()
    verify(basis, *first_data(basis))
