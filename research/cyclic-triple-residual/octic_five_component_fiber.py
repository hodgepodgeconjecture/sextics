"""Determinant eliminants for the t=1 chart and a projective slice exclusion."""
import argparse
from itertools import combinations_with_replacement as powers
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from octic_cover_slices import cubic_forms
from octic_dyadic_model import substitute
from octic_five_component_graph import primitives
from octic_support_grevlex import next_piece
from small_denominator_bound import echelon

P = 101
LABELS = [0, *range(2,36)]
PAIRS = list(powers(LABELS,2))


def direction_space(k):
    rows = [i for i,j in enumerate(LABELS) if j not in (0,3)]
    space = np.zeros((35,k), dtype=np.int64)
    space[rows[:k]] = np.eye(k, dtype=int)
    space[rows[k:]] = np.random.default_rng(1024).integers(-5,6,(len(rows)-k,k))
    return space


def macaulay_rows(equations, H, offset, index, prime):
    k = H.shape[1]
    lower = list(powers(range(k),2))+[(i,) for i in range(k)]+[()]
    quadratic = substitute(equations, np.column_stack((H, offset)), prime)
    ext_pairs = list(powers(range(k+1),2))
    quadratic = quadratic[:,[ext_pairs.index(m+(k,)*(2-len(m))) for m in lower]]
    rows = np.zeros(((k+1)*64,len(index)), dtype=np.int64)
    for i in range(k):
        rows[64*i:64*(i+1), [index[tuple(sorted((*m,i)))] for m in lower]] = quadratic
    rows[k*64:, [index[m] for m in lower]] = quadratic
    return rows


def residual_matrix(rows, normal, extra, basis, index, prime):
    residual = rows[extra] @ normal % prime
    blocks = [residual]
    for i in range(18):
        multiplication = normal[[index[tuple(sorted((*m,i)))] for m in basis]]
        blocks.append(residual @ multiplication % prime)
    return np.vstack(blocks)


def projection(equations):
    # Coordinates on q0=t fixed: q=H*x+offset(t,y). q3 is exactly x17.
    unit = np.eye(35, dtype=int)
    H = np.column_stack((direction_space(21)[:,:17], unit[:,LABELS.index(3)]))
    assert np.array_equal(np.sort(H[1:19].argmax(axis=0)), np.arange(18))
    assert np.array_equal(H[1:19].T @ H[1:19], np.eye(18, dtype=int))
    k = H.shape[1]
    pairs, cubes = list(powers(range(k),2)), list(powers(range(k),3))
    lower = pairs+[(i,) for i in range(k)]+[()]
    at_infinity = substitute(equations, H, P)
    _, quadratic_pivots = echelon(at_infinity, prime=P)
    assert len(quadratic_pivots) == 64
    leading = cubes + [pairs[i] for i in quadratic_pivots]
    basis = [m for j,m in enumerate(lower) if j not in quadratic_pivots]
    terms = leading + basis
    index = {m:j for j,m in enumerate(terms)}
    assert len(cubes) == 1140 and len(basis) == 126
    # Test the leading coefficient of the base determinant at (t,y)=(0,e15).
    offset = unit[:,-1]
    rows = macaulay_rows(equations, H, offset, index, P)
    _, cubic_pivots = echelon(rows[:k*64,:len(cubes)].T, prime=P)
    assert len(cubic_pivots) == len(cubes)
    selected = cubic_pivots + list(range(k*64,(k+1)*64))
    extra = sorted(set(range(k*64))-set(cubic_pivots))
    reduced,pivots = echelon(rows[selected], reduced=True, prime=P)
    assert pivots == list(range(len(leading)))
    normal = np.vstack((-reduced[:,len(leading):] % P, np.eye(len(basis),dtype=int)))
    check = residual_matrix(rows, normal, extra, basis, index, P)
    _, minor = echelon(check.T, prime=P)
    assert len(extra) == 12 and len(minor) == len(basis)
    degree = sum(3 + int(i >= len(extra)) for i in minor) - sum(map(len,basis))
    assert degree == 260
    print('Eighteen hidden coordinates, 126 spanning monomials, 12 residual cubics.')
    print('The 228-by-126 base matrix has a degree-260 minor nonzero at (0,e15) modulo 101.')
    return {'parameter_labels':LABELS, 'hidden_columns':H.tolist(), 'offset_rows':[0,*range(19,35)],
            'leading_monomials':leading, 'basis':basis, 'pivot_rows':selected,
            'residual_rows':extra, 'base_minor_rows':minor, 'base_degree':degree}


def inverse(matrix, prime):
    n = len(matrix)
    reduced, pivots = echelon(np.column_stack((matrix, np.eye(n,dtype=int))), reduced=True, prime=prime)
    assert pivots == list(range(n))
    return reduced[:,n:]


def eliminate_base_coordinate(integral, recipe):
    prime = 1009
    equations = np.array([[v % prime for v in row] for row in integral], dtype=np.int64)
    H = np.array(recipe['hidden_columns'])
    leading, basis = recipe['leading_monomials'], recipe['basis']
    index = {m:j for j,m in enumerate(leading+basis)}
    fixed = recipe['pivot_rows']
    n = len(leading)
    cubes = n-64
    samples = []
    # The two diagonal blocks of the pivot matrix are constant on the line.
    for z in range(5):
        offset = np.zeros(35,dtype=int)
        offset[-2:] = [1,z]
        rows = macaulay_rows(equations,H,offset,index,prime)
        pivot = rows[fixed]
        if not z:
            cube_inverse = inverse(pivot[:cubes,:cubes],prime)
            quad_inverse = inverse(pivot[cubes:,cubes:n],prime)
        quadratic = quad_inverse @ (-pivot[cubes:,n:]) % prime
        cubic = cube_inverse @ ((-pivot[:cubes,n:]-pivot[:cubes,cubes:n] @ quadratic) % prime) % prime
        normal = np.vstack((cubic,quadratic,np.eye(len(basis),dtype=int)))
        assert not (pivot @ normal % prime).any()
        samples.append(residual_matrix(rows,normal,recipe['residual_rows'],basis,index,prime))
    vandermonde = np.array([[i**j for j in range(5)] for i in range(5)],dtype=int)
    coeff = (inverse(vandermonde,prime) @ np.reshape(samples,(5,-1)) % prime).reshape(np.shape(samples))
    row_degrees = [3]*12 + [4]*216
    cutoff = 6
    columns = [(i,j) for i,m in enumerate(basis) for j in range(cutoff-len(m)+1)]
    indices = {m:i for i,m in enumerate(columns)}
    shifts = sorted(((i,j) for i,d in enumerate(row_degrees) for j in range(cutoff-d+1)),
                    key=lambda ij:(row_degrees[ij[0]]+ij[1],ij))
    lifted = np.zeros((len(shifts),len(columns)),dtype=int)
    for row,(i,shift) in enumerate(shifts):
        for j,m in enumerate(basis):
            degree = row_degrees[i]-len(m)
            assert not coeff[degree+1:,i,j].any()
            for k in range(degree+1):
                lifted[row,indices[j,k+shift]] = coeff[k,i,j]
    _, minor = echelon(lifted.T,prime=prime)
    assert lifted.shape == (696,650) and len(minor) == 650
    degree = sum(row_degrees[shifts[i][0]]+shifts[i][1] for i in minor)
    degree -= sum(len(basis[i])+j for i,j in columns)
    assert degree == 641
    recipe.update({'lifted_columns':columns, 'lifted_minor_rows':[shifts[i] for i in minor],
                   'lifted_degree':degree})
    print('Eliminated y15. A degree-641 minor is nonzero at (t,y0,...,y14)=(0,0,...,1) modulo 1009.')


def check_slice(equations, size, directory):
    H = direction_space(size-2)
    plane = np.column_stack((H, np.eye(35,dtype=int)[:,[0,LABELS.index(3)]]))
    q = substitute(equations, plane, P)
    pieces = [1,size,len(list(powers(range(size),2)))-len(echelon(q,prime=P)[1])]
    monomials,forms = cubic_forms(q, size, directory, reverse_lex=True)
    pieces.append(forms.shape[1])
    for _ in range(2):
        if not forms.shape[1]:
            break
        monomials,forms = next_piece(monomials, forms, size, directory)
        pieces.append(forms.shape[1])
    assert pieces == {23:[1,23,212,828,0], 25:[1,25,261,1325,1691,0]}[size]
    print('Excluded projective linear space of dimension',size-1,'at all t and q3. Hilbert pieces:',pieces)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('affine', type=Path)
    parser.add_argument('scalar', type=Path)
    parser.add_argument('--output', type=Path, help='Write the exact determinant recipe and pivot indices.')
    parser.add_argument('--slices', action='store_true', help='Also replay both homogeneous slice exclusions.')
    args = parser.parse_args()
    integral = primitives(json.loads(args.affine.read_text()), json.loads(args.scalar.read_text()), PAIRS)
    equations = np.array([[v % P for v in row] for row in integral], dtype=np.int64)
    recipe = projection(equations)
    eliminate_base_coordinate(integral, recipe)
    if args.output:
        args.output.write_text(json.dumps(recipe, separators=(',',':'))+'\n')
    if args.slices:
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            subprocess.run(['c++','-O3','-std=c++17',Path(__file__).with_name('nonic_ordinary_rank.cpp'),
                            '-o',directory/'rank'],check=True)
            for size in (23,25):
                check_slice(equations,size,directory)
