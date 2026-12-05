"""Verify the first non-Jacobian denominator class and its second-equation obstruction."""
import json
from itertools import product
from pathlib import Path

import sympy as sp
import small_denominator_bound as algebra

axes=algebra.axes
A=sp.sympify(algebra.record['A'])
F=algebra.F
p=algebra.P

def field_coefficients(f):
    coefficients={}
    for m,c in sp.Poly(f,*axes).terms():
        if c:
            coefficients[m]=int(c.p)*pow(int(c.q),-1,p)%p
    return coefficients

def hilbert(degree,h=None):
    return sum(sum(m)==degree and (h is None or algebra.weight(m)==h)
               for m in product(range(5),repeat=6))

def jacobian_rank(degree,h):
    return sum(algebra.weight(m)==h for m in algebra.monomials(degree))-hilbert(degree,h)

def rank_with_class(f,degree,h):
    c=field_coefficients(f)
    assert c and all(sum(m)==degree and algebra.weight(m)==h for m in c)
    cols=algebra.jacobian_columns(degree,h)
    _,pivots=algebra.echelon(algebra.basis_matrix(cols+[c]))
    rank=sum(i<len(cols) for i in pivots)
    assert rank==jacobian_rank(degree,h)
    assert len(pivots)==rank+1
    return rank,len(pivots)

def load_lift():
    data=json.loads(Path(__file__).with_name('octic-source-lift.json').read_text())
    D=sp.sympify(data['D'])
    N=[sp.sympify(f) for f in data['N']]
    assert len(N)==len(axes)
    assert sp.expand(sum(n*F.diff(z) for n,z in zip(N,axes))-A*D)==0
    B=sp.expand(D*sum(n.diff(z) for n,z in zip(N,axes))
                -sum(n*D.diff(z) for n,z in zip(N,axes)))
    return D,N,B

def main():
    for d,expected in ((7,666),(8,950)):
        rank=algebra.multiplication_rank(d)
        assert rank==expected
        print('Degree',d,'multiplication rank and source dimension:',rank,hilbert(d))
    D,N,B=load_lift()
    print('Degree-eight denominator, Jacobian and augmented ranks:',rank_with_class(D,8,(0,0,0)))
    print('Degree-sixteen obstruction, Jacobian and augmented ranks:',rank_with_class(B,16,algebra.weight(algebra.source)))

if __name__=='__main__':main()
