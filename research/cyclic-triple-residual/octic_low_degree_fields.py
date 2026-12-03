"""Rule out the invariant octic equations over number fields of degree at most three."""
from itertools import product

import numpy as np

from octic_dyadic_model import (
    binary_echelon, geometric_cover, integral_model, polar_matrices,
    row_basis, solve_linear, special_plane, substitute,
)


def value(forms, x):
    i, j = np.triu_indices(len(x))
    return forms @ (x[i] * x[j])


def derivative(forms, x):
    return polar_matrices(forms, len(x)) @ x


def quotient(linear, polynomials):
    rows, pivots = binary_echelon(np.column_stack((linear, polynomials)))
    r = sum(i < linear.shape[1] for i in pivots)
    return rows[r:len(pivots), linear.shape[1]:]


def binary_affine_points(forms, n):
    # The geometric calculation first reduces the binary enumeration to
    # a handful of small linear spaces. Test the original system on each.
    points = set()
    for basis, _ in geometric_cover(forms, n, nonzero=(0,)):
        k = basis.shape[1]
        assert k <= 8
        for bits in product(range(2), repeat=k):
            x = basis @ np.array(bits) % 2
            if x[0] and not np.any(value(forms, x) % 2):
                points.add(tuple(x))
    return [np.array(x, dtype=np.int64) for x in sorted(points)]


def unramified(forms):
    G, mixed, _ = special_plane(forms)
    center = quotient(mixed, G)
    assert not geometric_cover(center, 4, keep=(3,))
    w = np.eye(36, dtype=np.int64)[3]
    J = derivative(forms, w)
    f = value(forms, w)
    y, kernel = solve_linear(J, f // 2)
    H = np.column_stack((y, kernel))
    equations = substitute(forms, H, 2)
    assert not np.any((J @ kernel) % 2)
    equations[:, 1:H.shape[1]] ^= ((J @ kernel) // 2) % 2
    assert not np.any((f + 2 * J @ y) % 4)
    equations[:, 0] ^= ((f + 2 * J @ y) // 4) % 2
    assert not geometric_cover(quotient(J, equations), H.shape[1], nonzero=(0,))


def ramified_blocks(forms):
    i, j = np.triu_indices(36)
    center, normal = j < 4, i >= 4
    mixed = ~(center | normal)
    columns = forms[:, mixed]
    rows, pivots = binary_echelon(np.column_stack((columns, np.eye(len(forms), dtype=np.int64))))
    r = sum(k < columns.shape[1] for k in pivots)
    assert r == 35
    changed = rows[:, columns.shape[1]:] @ forms
    assert not np.any(changed[:, center] % 2) and not np.any(changed[r:, mixed] % 2)
    return changed, r, center, mixed, normal


def quadratic_model(blocks, u, b):
    # pi^2 = 2u + 2b*pi. Substitute (l,pi*v), divide the first rows by
    # pi, the remaining rows by pi^2, and clear the odd unit denominators.
    S, r, c, m, x = blocks
    P = np.zeros_like(S)
    T = np.zeros_like(S)
    P[:r, m] = u * S[:r, m]
    P[:r, c] = -b * S[:r, c]
    T[:r, c] = S[:r, c] // 2
    T[:r, x] = u * S[:r, x]
    P[r:, c] = (u + 2 * b**2) * (S[r:, c] // 2)
    T[r:, c] = -b * (S[r:, c] // 2)
    P[r:, m] = -b * u * S[r:, m]
    T[r:, m] = u * (S[r:, m] // 2)
    P[r:, x] = u * u * S[r:, x]
    # Verify the polynomial identities before reduction in the uniformizer.
    for sl, level in ((slice(None, r), 1), (slice(r, None), 2)):
        real, imag = P[sl], T[sl]
        for _ in range(level):
            real, imag = 2 * u * imag, real + 2 * b * imag
        target = u**level * S[sl]
        assert np.array_equal(real[:, c], target[:, c]) and not imag[:, c].any()
        assert np.array_equal(imag[:, m], target[:, m]) and not real[:, m].any()
        assert np.array_equal(real[:, x], 2 * u * target[:, x])
        assert np.array_equal(imag[:, x], 2 * b * target[:, x])
    return P, T


def cubic_model(blocks):
    # pi^3=2; after the same substitution and division the coefficients
    # are the three integral arrays in the basis 1,pi,pi^2.
    S, r, c, m, x = blocks
    P, T, U = (np.zeros_like(S) for _ in range(3))
    P[:r, m], P[r:, x] = S[:r, m], S[r:, x]
    T[:r, x], T[r:, c] = S[:r, x], S[r:, c] // 2
    U[:r, c], U[r:, m] = S[:r, c] // 2, S[r:, m] // 2
    return P, T, U


def next_digit(P, T, w, constant):
    J = derivative(P, w)
    y, kernel = solve_linear(J, value(T, w))
    H = np.column_stack((y, kernel))
    Q = substitute(P, H, 2)
    Q[:, :H.shape[1]] ^= (derivative(T, w) @ H) % 2
    Q[:, 0] ^= constant % 2
    return y, kernel, quotient(J, Q)


def quadratic_extensions(blocks):
    w = np.eye(36, dtype=np.int64)[3]
    for u, b in ((1, 0), (-1, 0), (5, 0), (-5, 0), (-1, 1), (-3, 1)):
        P, T = quadratic_model(blocks, u, b)
        assert not geometric_cover(P, 36, keep=(3,), nonzero=range(4), first_order=T)
        _, kernel, Q = next_digit(P, T, w, value(P, w) // 2)
        assert not geometric_cover(Q, 1 + kernel.shape[1], nonzero=(0,))
        print('Quadratic model eliminated:', u, b)


def last_cubic_digit(P, T, U, w, y):
    J, J1, J2 = (derivative(f, w) for f in (P, T, U))
    z0, kernel = solve_linear(J, value(U, w) + J1 @ y + value(P, y))
    coupling = J1 + derivative(P, y)
    rhs = value(P, w) // 2 + J2 @ y + value(T, y) + coupling @ z0
    solution = solve_linear(np.column_stack((coupling @ kernel, J)), rhs)
    if solution is None:
        return False
    v, free = solution
    k = kernel.shape[1]
    Z = np.column_stack((z0 + kernel @ v[:k], kernel @ free[:k]))
    H = np.column_stack((v[k:], free[k:]))
    Q = substitute(P, Z, 2)
    carry = value(T, w) + J @ y
    assert not np.any(carry % 2)
    Q[:, 0] ^= (carry // 2 + value(U, y)) % 2
    Q[:, :Z.shape[1]] ^= (coupling @ H + (J2 + derivative(T, y)) @ Z) % 2
    assert not geometric_cover(quotient(J, Q), Z.shape[1], nonzero=(0,))
    return True


def cubic_extension(blocks):
    P, T, U = cubic_model(blocks)
    assert not geometric_cover(P, 36, keep=(3, 31), nonzero=range(4), first_order=T)
    third, fourth = 0, 0
    for last in (0, 1):
        w = np.eye(36, dtype=np.int64)[3]
        w[31] = last
        y, kernel, Q = next_digit(P, T, w, value(U, w))
        points = binary_affine_points(Q, 1 + kernel.shape[1])
        third += len(points)
        for point in points:
            fourth += last_cubic_digit(P, T, U, w, y + kernel @ point[1:])
    assert (third, fourth) == (96, 2)
    print('Totally ramified cubic eliminated; successive counts of liftable first corrections:', third, fourth, 0)


if __name__ == '__main__':
    model = integral_model()
    unramified(model)
    print('Unramified extensions eliminated modulo 8.')
    blocks = ramified_blocks(model)
    quadratic_extensions(blocks)
    cubic_extension(blocks)
