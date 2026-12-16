"""Global quadrics, exact ordinary rank matrix and the unramified test on support 12345."""
import json
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, lcm, prod

import numpy as np
import sympy as sp

from octic_1345_boundary_numerator import LEAD, MODULUS, remainder
from octic_dyadic_model import integral_basis, lattice_change, substitute
from octic_equations import accumulate, algebra, cross, load_lift, monomial_fields, ordinary_blocks, ordinary_columns, ordinary_equations
from octic_five_component_endpoints import geometric_test, restrict
from octic_five_component_initials import coefficient_planes, weighted_initials
from octic_shear_pole_tests import independent_columns


def full_quadrics():
    fields = monomial_fields(3,(0,0,0),remove_euler=True)[1:]
    rows,rank = ordinary_equations(ordinary_blocks(fields,*load_lift()[:2]))
    labels = [i for i in range(36) if i!=1]
    pairs = list(combinations_with_replacement(labels,2))
    kept = [i for i,m in enumerate(pairs) if 3 not in m]
    restricted = np.array([[row[i]%107 for i in kept] for row in rows],dtype=int)
    assert (len(rows),rank,len(algebra.echelon(restricted,prime=107)[1])) == (63,1418,63)
    return rows,pairs


@cache
def rational_remainder(m):
    """Rational normal form modulo 7F, monic in X2 after dividing by seven."""
    if m[2] < 6:
        return {m:Fraction(1)}
    base = algebra.sub(m,LEAD)
    result = {}
    for term,coeff in algebra.polynomial.items():
        if term != LEAD:
            for exp,value in rational_remainder(algebra.add(base,term)).items():
                result[exp] = result.get(exp,0)-Fraction(coeff,algebra.polynomial[LEAD])*value
    result = {k:v for k,v in result.items() if v}
    reduced = {k:v.numerator*pow(v.denominator,-1,MODULUS)%MODULUS for k,v in result.items()}
    assert {k:v for k,v in reduced.items() if v} == remainder(m)
    return result


def affine_ordinary(pairs):
    fields = monomial_fields(3,(0,0,0),remove_euler=True)[1:]
    ds,ns,_,_ = ordinary_blocks(fields,*load_lift()[:2])
    koszul,multiples = independent_columns()
    linear,quadratic = ordinary_columns((ds,ns,koszul,multiples))
    labels = [i for i in range(36) if i!=1]
    keys = [(j,(i,)) for i in labels for j in range(len(koszul))]
    keys += [(len(koszul),pair) for pair in pairs]
    rows = {}
    for (j,term),poly in zip(keys,linear[len(multiples):]+quadratic,strict=True):
        key = j,tuple(i for i in term if i!=3)
        for m,coeff in poly.items():
            for exp,value in rational_remainder(m).items():
                row = rows.setdefault(exp,{})
                row[key] = row.get(key,0)+coeff*value
    # Independent check of the dehomogenization and numerator-column order
    # by building one denominator and vector field before taking their cross.
    probe = {i:2*i+1 for i in labels}
    probe[3] = 1
    coefficients = [i-57 for i in range(129)]+[3]
    denominator, numerator = {}, [{} for _ in range(6)]
    for i,d,field in zip(labels,ds,ns,strict=True):
        accumulate(denominator,d,probe[i])
        for component,part in zip(numerator,field,strict=True):
            accumulate(component,part,probe[i]*coefficients[-1])
    for weight,field in zip(coefficients[:-1],koszul,strict=True):
        for component,part in zip(numerator,field,strict=True):
            accumulate(component,part,weight)
    check = {}
    for m,value in cross(denominator,numerator).items():
        for exp,multiplier in rational_remainder(m).items():
            check[exp] = check.get(exp,0)+multiplier*value
    output = []
    for exp,row in sorted(rows.items()):
        terms = [(j,m,v) for (j,m),v in sorted(row.items()) if v]
        if terms:
            scale = lcm(*(v.denominator for _,_,v in terms))
            content = gcd(*(int(scale*v) for _,_,v in terms))
            entries = [[j,m,int(scale*v)//content] for j,m,v in terms]
            value = sum(v*coefficients[j]*prod(probe[i] for i in m) for j,m,v in entries)
            assert value*content == check.pop(exp,0)*scale
            output.append([exp,entries])
    assert not any(check.values())
    assert len(koszul)==129
    return output


def export_affine(path, rows, pairs):
    # Homogeneous quadrics are necessary on the whole projective support.
    # Dehomogenizing by q3 preserves distinct quadratic monomials.
    equations = [[[[i for i in pair if i!=3],v] for pair,v in zip(pairs,row) if v] for row in rows]
    free = [i for i in range(36) if i not in (1,3)]
    point = {i:i-13 for i in free}
    for row,affine in zip(rows,equations):
        source = sum(v*point.get(i,1)*point.get(j,1) for (i,j),v in zip(pairs,row))
        assert source == sum(v*prod(point[i] for i in m) for m,v in affine)
    ordinary = affine_ordinary(pairs)
    print(f'Exporting {len(equations)} quadrics and {len(ordinary)} rows of the 130-column rank matrix.')
    path.write_text(json.dumps({'gauge':'q1=0, q3=1','free_parameter_indices':free,
                                'quadrics':equations,
                                'ordinary_rows':ordinary,
                                'row_format':'[sextic-ring monomial, list of [column, denominator factors, integer coefficient]]. '
                                             'Empty factors have value one. Columns 0..128 are reduced Koszul coefficients; '
                                             'column 129 is the scalar. Impose rank < 130; an actual numerator needs scalar = 1.'},
                               separators=(',',':'))+'\n')


def pure_center(initials, terms, variables):
    """Cancel every coefficient involving a normal before restricting to the center."""
    mask = sum(1 << j for j,t in enumerate(terms) if max(t)<4)
    pivots, pure = {}, set()
    for row in initials:
        other, center = row & ~mask, row & mask
        while other and (i := other.bit_length()-1) in pivots:
            old, value = pivots[i]
            other ^= old
            center ^= value
        if other:
            pivots[other.bit_length()-1] = other, center
        elif center:
            pure.add(center)
    return [sum(sp.prod(variables[i] for i in terms[j]) for j in range(len(terms)) if row>>j&1)
            for row in pure]


def verify_unramified(rows):
    change,order = lattice_change()
    change = change[:,order]
    column, = np.flatnonzero(change[1])
    assert column == 5
    change = np.delete(np.delete(change,column,axis=1),1,axis=0)
    quadrics = integral_basis(substitute(integral_basis(rows,500,40),change,2**40),40,14)
    pairs = list(combinations_with_replacement(range(35),2))
    triples = list(combinations_with_replacement(range(35),3))
    where = {m:j for j,m in enumerate(triples)}
    cubics = []
    for i in range(35):
        block = np.zeros((len(quadrics),len(triples)),dtype=np.int64)
        block[:,[where[tuple(sorted((i,*m)))] for m in pairs]] = quadrics
        cubics.extend(coefficient_planes(block,12))
    variables = sp.symbols('l:4')
    graph = {3:-1, **{i:i-4 for i in range(4,35)}}
    center, fiber = [], []
    for planes,terms in [(coefficient_planes(quadrics,12),pairs),(cubics,triples)]:
        degrees = np.array([sum(i>=4 for i in m) for m in terms])
        initials = list(weighted_initials(planes,degrees,1))
        center.extend(pure_center(initials,terms,variables))
        fiber.extend(restrict(initials,terms,graph))
    for i in range(4):
        affine = [p.subs(variables[i],1) for p in center]
        free = variables[:i]+variables[i+1:]
        basis = sp.groebner(affine,*free,modulus=2)
        assert list(basis) == ([1] if i<3 else list(free))
    geometric_test(fiber,31,[],empty=True)
    print('The full support has no solution with all primitive normals of valuation at least one.')
