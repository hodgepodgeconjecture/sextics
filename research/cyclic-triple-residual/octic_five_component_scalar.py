"""Recover an additional exact quadric on the nonzero scalar chart of support 12345."""
import argparse
from itertools import combinations_with_replacement
import json
from math import gcd
from pathlib import Path

import numpy as np

from octic_equations import algebra, load_lift, monomial_fields, ordinary_blocks, ordinary_equations, residual_rows
from octic_five_component_affine import full_quadrics
from octic_five_component_section import shared_cubic


def extra_quadric(rows, cubic, pairs):
    # The only common factor of the cubic terms on q0=0 is index 31
    # in the compressed variable order (original q32).
    multiplier = 31
    boundary = {m:v for m,v in cubic.items() if 0 not in m}
    assert set.intersection(*(set(m) for m in boundary)) == {multiplier}
    quotient = [boundary.get(tuple(sorted((*m,multiplier))),0) for m in pairs]
    columns = [{i:r[j] for i,r in enumerate([*rows,quotient]) if r[j]}
               for j,m in enumerate(pairs) if 0 not in m]
    relations,rank = residual_rows(columns+[{i:1} for i in range(64)],len(columns))
    assert rank == 63 and len(relations) == 1
    weights = relations[0]
    assert weights[-1]
    combination = {m:sum(w*r[j] for w,r in zip(weights[:-1],rows,strict=True))
                   for j,m in enumerate(pairs)}
    divided = {}
    for term in combinations_with_replacement(range(35),3):
        value = weights[-1]*cubic.get(term,0)
        if multiplier in term:
            pair = list(term)
            pair.remove(multiplier)
            value += combination[tuple(pair)]
        if value:
            assert term[0] == 0
            divided[term[1:]] = value
    content = gcd(*divided.values())
    assert len(divided) == 616 and content
    return [divided.get(m,0)//content for m in pairs]


def verify(output=None):
    rows,_ = full_quadrics()
    fields = monomial_fields(3,(0,0,0),remove_euler=True)[1:]
    terms,coefficients = shared_cubic(fields,rows)
    cubic = {term:c for term,c in zip(terms,coefficients,strict=True) if c}
    pairs = list(combinations_with_replacement(range(35),2))
    extra = extra_quadric(rows,cubic,pairs)
    ds,ns,k,multiples = ordinary_blocks(fields,*load_lift()[:2])
    zero,rank = ordinary_equations((ds[1:],ns[1:],k,multiples))
    assert (rank,len(zero)) == (1413,66)
    for matrix,expected in (([*rows,extra],64),(zero,66)):
        primitive = [[v//content for v in r] for r in matrix if (content := gcd(*r))]
        reduced = np.array([[v%101 for v in r] for r in primitive])
        assert len(algebra.echelon(reduced,prime=101)[1]) == expected
    if output:
        labels = [0,*range(2,36)]
        def affine(items,indices):
            return [[[indices[i] for i in m if indices[i]!=3],v] for m,v in items if v]
        zero_pairs = list(combinations_with_replacement(range(34),2))
        data = {'gauge':'q1=0, q3=1; t=q0',
                'shared_cubic':affine(cubic.items(),labels),
                'additional_quadric_when_t_nonzero':affine(zip(pairs,extra),labels),
                'quadrics_when_t_zero':[affine(zip(zero_pairs,r),labels[1:]) for r in zero]}
        output.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('1154-term shared cubic. At t nonzero there are 64 independent quadrics. At t zero there are 66.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='Export the additional equations on the q3=1 chart.')
    verify(parser.parse_args().output)
