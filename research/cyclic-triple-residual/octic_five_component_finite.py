"""Exclude the finite section and certify finiteness on the full proper five-component support."""
import argparse
import json
from pathlib import Path

import numpy as np

from octic_five_component_affine import export_affine, full_quadrics, verify_unramified
from octic_endpoint_fibers import (CENTERS, CUBIC_INDEX, N, PAIRS, SHIFT, TRIPLES,
                                   divided_cubics, integral_model, monomials, quartic_jets,
                                   scaled_model, shear, substitute)
from octic_equations import monomial_fields
from octic_five_component_endpoints import numerator_initials, verify_denominators
from octic_five_component_initials import PAIRS as SECTION_PAIRS
from octic_five_component_initials import chart, denominator_rows
from octic_five_component_mixed import (binary_echelon, denominator_digits, linear_kernel,
                                        ordinary_rows_on_basis, project, solution,
                                        verify_normal_displacement)


def check_numerator_direction(change):
    fields = [f for i,f in enumerate(monomial_fields(3,(0,0,0),remove_euler=True),1)
              if i not in (1,3)]
    rows = numerator_initials(ordinary_rows_on_basis(fields, change),0,1)
    linear = rows[:,:34*129].reshape(-1,34,129).astype(int)
    quad = rows[:,34*129:].astype(int)
    a,b,c = (linear[:,j] for j in range(3))
    normal = linear[:,13]+linear[:,32]
    pole = np.zeros(129,dtype=int)
    pole[[97,110,115,124]] = 1
    assert not (linear[:,:3] @ pole % 2).any()
    assert not quad[:,[i for i,m in enumerate(SECTION_PAIRS) if max(m)<3]].any()
    kernel = linear_kernel(a)
    unused = binary_echelon(kernel.T)[1]
    complement = a[:,[i for i in range(129) if i not in unused]]
    solution(complement, normal @ pole)
    center = project(complement,b @ kernel)
    four = kernel[:,binary_echelon(center)[1]]
    w = kernel @ linear_kernel(center) % 2
    assert not (b @ w % 2).any()
    pivot = np.flatnonzero(solution(w,pole))[0]
    two = np.delete(w,pivot,axis=1)
    lower = np.column_stack((complement,b @ four))
    assert len(binary_echelon(lower)[1]) == 126
    scalar = quad[:,[SECTION_PAIRS.index((0,j)) for j in (13,32)]].sum(axis=1)
    rest = project(lower,np.column_stack((c @ two, normal @ two, scalar,
                                         linear[:,3] @ pole,linear[:,25] @ pole)))
    assert np.array_equal(rest,np.eye(7,dtype=int)[[0,1,4,6]])
    print('On m < v(c) <= h every second direction with a nonzero e23 coefficient fails the numerator test.')


def check_quartics():
    # Original 32 normals; e11,e30 are the two entries of n.
    inclusion = np.eye(36,dtype=int)[:,[0,2,3,*range(4,36)]]
    plane = substitute(integral_model(),inclusion,256)
    digits = np.stack([(plane >> i) % 2 for i in range(5)])
    cubics = divided_cubics(digits[:4].astype(np.uint8),pairs=PAIRS,index=CUBIC_INDEX,
                            expected_count=13,ramification=1)
    jets = quartic_jets(((digits,PAIRS),(cubics,TRIPLES)),N,(0,1,2),1)
    pure = len(monomials(3,4))
    mixed = pure + 32*len(monomials(3,3))
    binary = jets[:,pure:]
    assert not binary[:,:pure].any()  # the next digit at P is additive on these rows
    pairs = monomials(32,2)
    q = binary[:,mixed:mixed+len(pairs)]  # a^2 times normal pairs
    def pair(i,j):
        return q[:,pairs.index(tuple(sorted((i,j))))]
    n_value = pair(11,11)^pair(11,30)^pair(30,30)
    polar = np.column_stack([sum((pair(i,j) for j in (11,30) if i!=j),
                                  np.zeros(len(q),int)) % 2 for i in range(32)])
    nuisance = np.column_stack((binary[:,:mixed],n_value))
    first = project(nuisance,np.column_stack((jets[:,0],polar[:,0],polar[:,23])))
    assert np.array_equal(first,[[1,0,0],[0,1,0]])
    second = project(np.column_stack((nuisance,polar)),np.column_stack((jets[:,0],pair(23,23))))
    assert np.array_equal(second,[[1,1]])
    print('The second direction is e23 and its original coefficient squares to 2 to leading order.')

    change = np.eye(N,dtype=int)
    for i,j in enumerate(SHIFT):
        change[CENTERS+j,i] = 1
    forms = scaled_model(digits,change,pairs=PAIRS,centers=CENTERS,expected_rank=34)
    cubics = divided_cubics(forms[:4].astype(np.uint8),pairs=PAIRS,index=CUBIC_INDEX,
                            expected_count=149)
    sources = [(shear(f[:3],t,14,(33,),2),t) for f,t in ((forms,PAIRS),(cubics,TRIPLES))]
    jets = quartic_jets(sources,N,(0,3,14),2,order=0)
    restricted = jets[:,pure:]
    target = np.eye(pure,dtype=int)[monomials(3,4).index((0,2,2,2))]
    solution(restricted.T,target)
    print('The translated quartic restricts to H times the cube of the normalized unit. The section is empty.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('section',type=Path)
    parser.add_argument('--output',type=Path,help='Export the exact affine quadrics and ordinary matrix on the surviving q3=1 chart.')
    args = parser.parse_args()
    section = json.loads(args.section.read_text())
    change = chart()
    quadrics,cubics = denominator_rows(section,change)
    # Exclude the independently generated shared cubic. Only the 34 times
    # 63 multiples of extendible quadrics enter the family argument.
    blocks = quadrics,cubics[1:]
    assert len(blocks[1]) == 34*63
    verify_denominators(section,change,blocks=blocks)
    (den,digit),(cubic_rows,cubic_digit) = denominator_digits(section,change,blocks=blocks)
    n = np.zeros(31,dtype=int)
    n[[10,29]] = 1
    verify_normal_displacement(den,cubic_rows,np.r_[digit,cubic_digit],n)
    check_numerator_direction(change)
    check_quartics()
    rows,pairs = full_quadrics()
    print('The full 63 quadrics and the projective numerator rank condition have finite joint locus on q1=0.')
    verify_unramified(rows)
    if args.output:
        export_affine(args.output,rows,pairs)
