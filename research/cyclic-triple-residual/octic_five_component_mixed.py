"""Test the mixed center/normal order on the five-component section."""
import argparse
import json
from pathlib import Path
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp

from octic_1345_boundary_numerator import ordinary_rows_on_basis
from octic_dyadic_model import binary_echelon, linear_kernel, solve_linear, substitute
from octic_equations import monomial_fields
from octic_five_component_endpoints import assert_module_contains, numerator_initials
from octic_five_component_initials import PAIRS, TRIPLES, chart, denominator_rows, weighted_pivots


def project(nuisance, columns):
    """Apply all binary row combinations canceling the nuisance columns."""
    echelon, pivots = binary_echelon(np.column_stack((nuisance, columns)))
    rank = sum(i < nuisance.shape[1] for i in pivots)
    return echelon[rank:len(pivots), nuisance.shape[1]:]


def solution(matrix, rhs):
    result = solve_linear(matrix, rhs)
    assert result is not None
    return result[0]


def check_pencil(nuisance, constant, slope):
    width = constant.shape[1]
    pencil = project(nuisance, np.column_stack((constant, slope))).reshape(-1, 2, width)
    assert_module_contains(pencil, 0, 0)
    return len(pencil), width


def denominator_digits(section, change, *, blocks=None):
    if blocks is None:
        blocks = denominator_rows(section, change)
    for planes, terms in zip(blocks, (PAIRS, TRIPLES)):
        width = len(terms)
        packed, next_digit = [], []
        for initial, row, valuation in weighted_pivots(planes, np.zeros(width, dtype=int), 1):
            assert valuation+1 < len(row) and not (initial & 1)
            packed.append(np.frombuffer(initial.to_bytes((width+7)//8, 'little'), np.uint8))
            next_digit.append(row[valuation+1] & 1)
        packed = np.array(packed)
        assert len(packed) == len(planes)
        rows = np.unpackbits(packed, axis=1, bitorder='little')[:,:width]
        assert not rows[:,[i for i,m in enumerate(terms) if max(m)<3]].any()
        yield rows, np.array(next_digit)


def verify(section):
    change = chart()
    fields = [f for i,f in enumerate(monomial_fields(3,(0,0,0),remove_euler=True),1)
              if i not in (1,3)]
    ordinary = numerator_initials(ordinary_rows_on_basis(fields, change), 0, 1)
    linear = ordinary[:,:34*129].reshape(-1,34,129).astype(int)
    quad = ordinary[:,34*129:].astype(int)
    assert not quad[:,[i for i,m in enumerate(PAIRS) if max(m)<3]].any()
    (den, q_digit), (cubic, cubic_digit) = denominator_digits(section, change)
    normal = np.zeros(31, dtype=int)
    normal[[10,29]] = 1
    pole = np.zeros(129, dtype=int)
    pole[[97,110,115,124]] = 1
    at_p, at_b, at_c = (linear[:,j] for j in range(3))
    assert not (linear[:,:3] @ pole % 2).any()
    kernel = linear_kernel(at_p)
    pivots = binary_echelon(kernel.T)[1]
    complement = at_p[:,[i for i in range(129) if i not in pivots]]
    assert complement.shape[1] == 122 and kernel.shape[1] == 7
    coordinates = solution(kernel, pole)
    assert np.flatnonzero(coordinates).tolist() == [0,4]
    transverse = kernel[:,1:]  # together with the normalized pole these span the kernel

    def ln(direction):
        return np.tensordot(linear[:,3:], direction, axes=(1,0)) % 2

    leading = ln(normal)
    first = solution(complement, leading @ pole)
    k_indices = [i for i in range(129) if i not in pivots]
    first_full = np.zeros(129, dtype=int)
    first_full[k_indices] = first
    assert check_pencil(complement, at_c @ transverse, at_b @ transverse) == (10,6)

    jac = [den[:,[PAIRS.index((j,i)) for i in range(3,34)]] for j in range(3)]
    unit = np.eye(31, dtype=int)[10]
    jac0 = np.vstack((jac[0], unit))
    assert not (jac[0] @ normal % 2).any()
    tangent = linear_kernel(jac0)
    center_corrections = [solution(jac0, np.r_[j @ normal, 0]) for j in jac[1:]]
    mixed = [(m @ first_full + ln(r) @ pole) % 2
             for m,r in zip((at_b,at_c),center_corrections)]
    scalar = quad[:,[PAIRS.index((0,j)) for j in (13,32)]].sum(axis=1) % 2
    exceptional = transverse[:,0]
    tangent_linear = [ln(w) for w in tangent.T]
    nuisance = np.column_stack((complement, *[l @ pole for l in tangent_linear],
                                at_b @ exceptional, at_c @ exceptional, leading @ exceptional,
                                *[l @ exceptional for l in tangent_linear]))
    rest = transverse[:,1:]
    constant = np.column_stack((scalar, at_c @ rest, mixed[1]))
    slope = np.column_stack((0*scalar, at_b @ rest, mixed[0]))
    assert check_pencil(nuisance, constant, slope) == (10,7)
    print('All finite b/c slopes excluded by the rank-six and rank-seven pencils.')

    # On the b-dominant chart the first-order center kernel is constant.
    projected = project(complement, at_b @ kernel)
    image_pivots = binary_echelon(projected)[1]
    b_kernel = kernel @ linear_kernel(projected) % 2
    assert b_kernel.shape == (129,3) and not (at_b @ b_kernel % 2).any()
    b_complement = np.column_stack((complement, at_b @ kernel[:,image_pivots]))
    assert len(binary_echelon(b_complement)[1]) == 126
    next_pair = project(b_complement, np.column_stack((at_c @ b_kernel, leading @ b_kernel)))
    assert not next_pair[:,3:].any()
    forced = b_kernel @ linear_kernel(next_pair[:,:3]) % 2
    assert np.array_equal(forced, pole[:,None])
    print('If v(b)<v(c)<=h, the leading pole is again unique.')

    fixed = np.zeros(129, dtype=int)
    fixed[[39,54,67,76,83,90,111,117,120,126]] = 1
    assert not (np.stack((at_p,at_b,leading)) @ fixed % 2).any()
    verify_normal_displacement(den, cubic, np.r_[q_digit,cubic_digit], normal)
    verify_second_normal(den, cubic, quad, linear, fixed, b_kernel, normal)


def verify_normal_displacement(den, cubic, next_digit, normal):
    """Find a scalar combination whose value in the leading normal direction starts with b."""
    # Index center monomials b^i c^j after a=1. Use the multipliers 1,b,c.
    through_two = [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
    through_three = through_two + [(3,0),(2,1),(1,2),(0,3)]
    width = len(den)+len(cubic)
    zero = np.zeros((width,31),np.uint8)
    normals = [3+i for i in np.flatnonzero(normal)]
    pairs = [(i,j) for i in normals for j in normals if i<=j]
    jac, quadratic = {}, {}
    polar = zero.copy()
    for (i,j) in through_two:
        d = i+j
        center = (1,)*i+(2,)*j
        block = zero.copy()
        if d<=1:
            prefix = (0,)*(1-d)+center
            block[:len(den)] = den[:,[PAIRS.index((*prefix,k)) for k in range(3,34)]]
            values = np.zeros(width,np.uint8)
            if d==0:
                values[:len(den)] = den[:,[PAIRS.index(m) for m in pairs]].sum(axis=1)%2
            values[len(den):] = cubic[:,[TRIPLES.index((*prefix,*m)) for m in pairs]].sum(axis=1)%2
            quadratic[i,j] = values
        prefix = (0,)*(2-d)+center
        block[len(den):] = cubic[:,[TRIPLES.index((*prefix,k)) for k in range(3,34)]]
        jac[i,j] = block
    for k in range(3,34):
        terms = [tuple(sorted((i,k))) for i in normals if i!=k]
        polar[:len(den),k-3] = den[:,[PAIRS.index(t) for t in terms]].sum(axis=1)%2
        polar[len(den):,k-3] = cubic[:,[TRIPLES.index((0,*t)) for t in terms]].sum(axis=1)%2

    pairs31 = list(combinations_with_replacement(range(31),2))
    translated = [(i+3,j+3) for i,j in pairs31]
    quadratic_normal = np.vstack((den[:,[PAIRS.index(m) for m in translated]],
                                  cubic[:,[TRIPLES.index((0,*m)) for m in translated]]))
    nuisance, values = [], []
    for i,j in through_two[:3]:
        columns = [jac.get((a-i,b-j),zero) for a,b in through_three]
        columns.extend((next_digit if i+j==0 else 0*next_digit,
                        quadratic[0,0] if i+j==0 else zero[:,0]))
        nuisance.append(np.column_stack(columns))
        linear_b = quadratic.get((1-i,-j),zero[:,0])
        values.append(np.column_stack((polar if i+j==0 else zero,
                                       quadratic_normal if i+j==0 else 0*quadratic_normal,
                                       linear_b)))
    rows = project(np.vstack(nuisance),np.vstack(values))
    polar_rows, quadratic_rows = rows[:,:31], project(rows[:,:31],rows[:,31:])
    # A row with zero polar part and nonzero b coefficient forces 2r <= m.
    assert quadratic_rows[:,-1].any()
    unit = np.eye(31,dtype=int)[10]
    tangent = linear_kernel(np.vstack((jac[0,0], unit, polar_rows)))
    assert tangent.shape == (31,12)
    reduced = np.column_stack((substitute(quadratic_rows[:,:-1],tangent,2), quadratic_rows[:,-1]))
    echelon, pivots = binary_echelon(reduced)
    assert reduced.shape[1]-1 in pivots  # b/delta^2 cannot be nonzero
    variables = sp.symbols('v:12')
    monomials = [variables[i]*variables[j] for i,j in combinations_with_replacement(range(12),2)]
    equations = [sum(m for m,k in zip(monomials,row[:-1]) if k) for row in echelon[:len(pivots)]]
    basis = sp.groebner(equations,*variables,modulus=2)
    for i, row in enumerate(tangent):
        value = sum(v for v,k in zip(variables,row) if k)
        if i not in (0,22):
            assert basis.reduce(sp.sympify(value)**4)[1] == 0
    print('The relative normal order r satisfies 0 < 2r < m. Only original directions 0,23 remain.')


def verify_second_normal(den, cubic, quad, linear, pole, center_kernel, normal):
    """Check the specific first-normal ansatz over F2(b), allowing arbitrary second jets."""
    nrows = len(den)+len(cubic)+len(quad)
    ordinary = slice(len(den)+len(cubic), nrows)
    # Coefficients of 1, b, b^2 in the linear system at normal degree two.
    # Unknowns are 31 normals, 129 numerator corrections, the scalar at
    # degree one, its three free Koszul companions, and the c displacement at degree two.
    blocks = np.zeros((3, nrows, 165), dtype=np.uint8)
    rhs = np.zeros((3,nrows), dtype=np.uint8)
    active = [i+3 for i in np.flatnonzero(normal)]
    normal_pairs = [(i,j) for i in active for j in active if i<=j]
    for degree in range(3):
        jac = blocks[degree,:,:31]
        if degree < 2:
            jac[:len(den)] = den[:,[PAIRS.index((degree,j)) for j in range(3,34)]]
            blocks[degree,ordinary,31:160] = linear[:,degree]
            blocks[degree,ordinary,160] = quad[:,[PAIRS.index((degree,j)) for j in active]].sum(axis=1)%2
            rhs[degree,len(den):ordinary.start] = cubic[:,[TRIPLES.index((degree,*m)) for m in normal_pairs]].sum(axis=1)%2
        centers = (0,)*(2-degree)+(1,)*degree
        jac[len(den):ordinary.start] = cubic[:,[TRIPLES.index((*centers,j)) for j in range(3,34)]]
        assert not (jac[:ordinary.start] @ normal % 2).any()
    blocks[0,ordinary,:31] = linear[:,3:] @ pole % 2
    blocks[0,ordinary,161:164] = linear[:,active].sum(axis=1) @ center_kernel % 2
    blocks[0,ordinary,164] = linear[:,2] @ pole % 2
    rhs[0,:len(den)] = den[:,[PAIRS.index(m) for m in normal_pairs]].sum(axis=1)%2
    residual = project(np.column_stack(blocks), rhs.T)
    assert np.array_equal(residual, [[1,0,0],[0,1,0]])
    print('The explicit binary pole works to first normal order on the b-line.')
    print('The affine second-order system for that fixed first jet contains 1=0 over F2(b).')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('section', type=Path)
    args = parser.parse_args()
    verify(json.loads(args.section.read_text()))
