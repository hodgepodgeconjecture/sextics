"""Local incidence dimension at the four-line members via an Artinian linear section."""
from collections import Counter
from math import prod

import numpy as np

from cyclic_elliptic_quartics import CurveChart, cubic_lines
from small_denominator_bound import echelon, monomials

PRIME = 37
EXPECTED = {1:[1,4,5,4,0], 3:[1,5,9,8,5,2,0], 4:[1,5,9,5,0]}


class LinearSection:
    def __init__(self, axis, line=(0,-1,0,-1), *, chart=None):
        self.chart = chart if chart is not None else CurveChart(line,axis,prime=PRIME,beta=6)
        prime = self.chart.prime
        identity = np.eye(24,dtype=int)
        assert not self.chart.residual([]).any()
        matrix = np.array([self.chart.residual([v])[1] for v in identity]).T
        reduced, pivots = echelon(matrix,reduced=True,prime=prime)
        free = [i for i in range(24) if i not in pivots]
        kernel = identity[free]
        kernel[:,pivots] = -reduced[:len(pivots),free].T % prime
        assert not (matrix @ kernel.T % prime).any()
        self.matrix = matrix
        self.pivots = pivots
        self.rows = echelon(matrix.T,prime=prime)[1]
        self.remaining = [i for i in range(24) if i not in self.rows]
        minor = matrix[self.rows][:,pivots]
        n = len(pivots)
        self.inverse = echelon(np.c_[minor, np.eye(n,dtype=int)],reduced=True,prime=prime)[0][:,n:]
        assert np.array_equal(self.inverse @ minor % prime,np.eye(n,dtype=int))
        coefficients = np.array([3,7,4,11,19][:len(free)-1])
        self.basis = (kernel[1:]+coefficients[:,None]*kernel[0]) % prime

    def coefficients(self, degree):
        """Eliminate pivot coordinates on rays and interpolate homogeneous coefficients."""
        prime = self.chart.prime
        terms = list(monomials(degree,len(self.basis)))
        sample = np.array(terms)
        evaluation = [[prod(int(x)**a for x,a in zip(pt,m)) % prime for m in terms] for pt in sample]
        values = []
        for point in sample:
            path = [point @ self.basis % prime]
            for k in range(2,degree+1):
                correction = np.zeros(24,dtype=int)
                residual = self.chart.residual([*path,correction])[-1]
                correction[self.pivots] = -self.inverse @ residual[self.rows] % prime
                path.append(correction)
            corrected = (residual + self.matrix @ correction) % prime
            assert not corrected[self.rows].any()
            values.append(corrected[self.remaining])
        reduced, pivots = echelon(np.c_[evaluation,values],reduced=True,prime=prime)
        assert pivots == list(range(len(terms)))
        return reduced[:,len(terms):].T


def graded_dimensions(forms, variables, degree, prime=PRIME):
    terms = [e for k in range(2,degree+1) for e in monomials(k,variables)]
    index = {e:i for i,e in enumerate(terms)}
    rows = []
    for k in range(degree-1):
        for multiplier in monomials(k,variables):
            block = np.zeros((forms[2].shape[0],len(terms)),int)
            for d,matrix in forms.items():
                if k+d <= degree:
                    cols = [index[tuple(x+y for x,y in zip(exponent,multiplier))]
                            for exponent in monomials(d,variables)]
                    block[:,cols] = matrix
            rows.extend(block)
    pivots = set(echelon(rows,prime=prime)[1])
    return [1,variables]+[sum(sum(e)==k and j not in pivots for j,e in enumerate(terms))
                          for k in range(2,degree+1)]


def verify():
    fiber = cubic_lines(PRIME, 6)
    smooth = []
    singular = []
    for a,b,c,d in fiber:
        if a*b*c*d*(a*d-b*c) % PRIME:
            smooth.append((a,b,c,d))
        else:
            assert a==c==0 and b==d and (b**3+1) % PRIME==0
            singular.append((a,b,c,d))
    assert (len(smooth),len(singular)) == (24,3)
    for axis,expected in EXPECTED.items():
        lengths = Counter()
        for line in smooth:
            section = LinearSection(axis,line)
            variables = len(section.basis)
            if not variables:
                lengths[1] += 1
                continue
            forms = {}
            for degree in range(2,8):
                forms[degree] = section.coefficients(degree)
                dimensions = graded_dimensions(forms,variables,degree)
                if dimensions[-1]==0:
                    lengths[sum(dimensions)] += 1
                    break
            else:
                raise AssertionError((axis,line,'nonterminal smooth section'))
        assert lengths == {1:{2:21,6:3}, 3:{1:24}, 4:{2:24}}[axis]
        print('Axis',axis,'smooth section lengths and counts',dict(lengths),flush=True)
        section = LinearSection(axis)
        variables = len(section.basis)
        limit = len(expected)-1
        forms = {d:section.coefficients(d) for d in range(2,limit+1)}
        dimensions = graded_dimensions(forms,variables,limit)
        assert dimensions == expected
        print('Axis',axis,'graded dimensions',dimensions,'section length',sum(dimensions),flush=True)


if __name__ == '__main__':
    verify()
