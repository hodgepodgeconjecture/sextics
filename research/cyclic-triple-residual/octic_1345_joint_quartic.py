"""Test the shared-numerator quartic together with the nonzero-t quadrics at e22."""
import argparse
import base64
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import zlib

import numpy as np

from octic_1345_boundary_graph import graph_test
from octic_1345_critical_quartics import shared_quartic_planes
from octic_1345_dyadic_directions import chart, digits, multiple_pivot_layers
from octic_1345_index_four import exclude
from octic_dyadic_model import binary_echelon, geometric_cover, linear_kernel


def components(planes, bits, axis):
    planes = np.moveaxis(planes, axis, 0).astype(np.int64)
    powers = 1 << np.arange(bits)
    return [np.tensordot(powers, parity, axes=1) for parity in (planes[::2], planes[1::2])]


def divided_row(model, W, degrees, path, indices):
    witness_path = Path(__file__).with_name('octic-1345-joint-quartic-witness.json')
    witness = json.loads(witness_path.read_text())
    order, bits = witness['divisionOrder'], witness['bits']
    assert witness['rhoPowerOnH'] == 5 and bits == order//2+1 and bits <= 16
    raw = zlib.decompress(base64.b64decode(witness['weights'], validate=True))
    pairs = list(combinations_with_replacement(range(len(W)), 2))
    assert witness['rows'] == len(pairs)*len(model) == 31744
    weights = np.frombuffer(raw, dtype='u1' if bits <= 8 else '<u2').astype(np.int64)
    assert weights.size == 2*witness['rows'] and weights.max() < 1 << bits
    u, v = weights.reshape(len(pairs), len(model), 2).transpose(2, 0, 1)
    # Coefficient arithmetic in Z[rho]/(2**bits), with rho**2=2.
    a, b = components(digits(model, degrees, 1, 2, 2*bits), bits, 1)
    h, k = components(shared_quartic_planes(path, W, 2*bits), bits, 0)
    real, odd = 8*k, 4*h  # rho**5 times the separately normalized quartic
    re = u @ a + 2*(v @ b)
    im = u @ b + v @ a
    for m, r, i in zip(pairs, re, im, strict=True):
        cols = [indices[tuple(sorted(m+p))] for p in pairs]
        real[cols] += r
        odd[cols] += i
    assert not (real % (1 << ((order+1)//2))).any()
    assert not (odd % (1 << (order//2))).any()
    reduced = ((real, odd)[order % 2] >> (order//2)) & 1
    point = indices[(22,)*4]
    assert order == 14 and not (reduced[point] & 1)
    return int.from_bytes(np.packbits(reduced, bitorder='little'), 'little'), int((odd[point] >> 7) & 1)


def index_seven(model):
    for a, counts in [(2, [1, 1]), (3, [1, 1, 1, 1])]:
        # For h < 1/2 only normal 22 attains the first order, by the index-six proof.
        root = tuple(0 if i < 4 else a + (i != 22) for i in range(31))
        assert exclude(model, a, 7, root=root) == counts
        print(f'Index seven, order {a}/7: excluded with chart widths {counts}.', flush=True)


def evaluations(rows, masks):
    active = 0
    for mask in masks:
        active |= mask
    return np.array([[(part & mask).bit_count() % 2 for mask in masks]
                     for row in rows for part in (row & active,)], dtype=np.uint8)


def local_equations(rows, constants, indices):
    coordinates = [i for i in range(31) if i != 22]
    linear = [1 << indices[tuple(sorted((i, 22, 22, 22)))] for i in coordinates]
    jacobian = evaluations(rows, linear)
    tangent = linear_kernel(jacobian)
    dimension = tangent.shape[1]
    assert dimension == 13
    pairs = list(combinations_with_replacement(range(dimension), 2))
    columns = {m: i for i, m in enumerate(pairs)}
    masks = [0]*len(pairs)
    # Restrict the terms of displacement degree two to the Jacobian kernel.
    for i, j in combinations_with_replacement(range(len(coordinates)), 2):
        column = indices[tuple(sorted((coordinates[i], coordinates[j], 22, 22)))]
        for a, b in product(np.flatnonzero(tangent[i]), np.flatnonzero(tangent[j])):
            masks[columns[tuple(sorted((a, b)))]] ^= 1 << column
    quadratic = evaluations(rows, masks)
    reduced, pivots = binary_echelon(np.column_stack((jacobian, quadratic, constants)))
    rank = len(coordinates)-dimension
    assert sum(i < len(coordinates) for i in pivots) == rank == 17
    return reduced[rank:len(pivots), len(coordinates):]


def verify(path):
    model, W, degrees = chart()
    index_seven(model)
    # Seven digits retain the first correction even on a pivot divided five times.
    layers, indices = multiple_pivot_layers(model, degrees, 1, 2, 4, 7)
    col = indices[(22,)*4]
    rows = [r[0] for r in layers]
    constants = [(r[1] >> col) & 1 for r in layers]
    del layers
    assert len(rows) == 29728 and not any((r >> col) & 1 for r in rows)
    new, next_digit = divided_row(model, W, degrees, path, indices)
    assert new.bit_count() == 5703 and new.bit_length() not in {r.bit_length() for r in rows}
    original_equations = local_equations(rows, constants, indices)
    rows.append(new)
    constants.append(next_digit)
    equations = local_equations(rows, constants, indices)
    assert np.array_equal(equations, original_equations)
    assert equations.shape == (31, 92)
    assert not equations[-1, :-1].any() and equations[-1, -1] == 1
    homogeneous = equations[:-1, :-1]
    assert not geometric_cover(homogeneous, 13)
    print('All 29,729 reduced quartics vanish at e22. The Jacobian rank is 17.', flush=True)
    print('The 30 homogeneous quadrics have no nonzero geometric direction. '
          'At displacement scale 2^(1/4) the equations imply 1=0.', flush=True)
    print('On support 1345 every candidate has h=1/2 and even dyadic index at least eight.')
    graph_test(model, degrees, rows, indices)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('shared_quartic', type=Path, help='JSON exported by octic_shared_quartic.py')
    verify(parser.parse_args().shared_quartic)
