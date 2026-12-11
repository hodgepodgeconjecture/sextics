"""Curves on three cubic-surface pencils and their embedded second-order tests."""
from functools import lru_cache
from itertools import product
from collections import defaultdict, Counter

import numpy as np
import sympy as sp

from small_denominator_bound import echelon, monomials, polynomial

P, BETA = 577, 158


def cubic_lines(prime=P, beta=BETA):
    """U=aY+bW, V=cY+dW. Verify each line and its simple incidence root."""
    inv32 = pow(32, -1, prime)
    h = 5*pow(28, -1, prime) % prime

    def binary_cubic(u, v):
        return (u + v) * (u*u + 14*u*v + v*v) * inv32 % prime

    def gradient(u, v):
        return (3*(u*u + 10*u*v + 5*v*v)*inv32 % prime,
                3*(5*u*u + 10*u*v + v*v)*inv32 % prime)

    u, v, y = sp.symbols('u v y')
    plane = (u+v)*(u*u+14*u*v+v*v)*inv32 + (1+beta**6)*y**3 + h*beta**3*(u-v)*y**2
    partial = [plane.diff(x) for x in (u, v, y)]
    for x, others in ((u, (v, y)), (v, (u, y)), (y, (u, v))):
        assert list(sp.groebner([f.subs(x, 1) for f in partial], *others, modulus=prime)) == [1]
    hessian = sp.hessian(plane, (u, v, y)).det()
    assert sp.Poly(hessian, u, v, y, modulus=prime).rem(sp.Poly(plane, u, v, y, modulus=prime))
    lines = []
    for b, d in product(range(1, prime), repeat=2):
        if binary_cubic(b, d) != prime-1:
            continue
        gu, gv = gradient(b, d)
        for t in range(prime):
            a, c = t*gv % prime, -t*gu % prime
            au, av = gradient(a, c)
            if (b*au+d*av+h*beta**3*(b-d)) % prime:
                continue
            if (binary_cubic(a, c)+1+beta**6+h*beta**3*(a-c)) % prime:
                continue
            jac = []
            for z in range(4):
                left, right = a*z+b, c*z+d
                gu0, gv0 = gradient(left, right)
                gu0 += h*beta**3*z*z
                gv0 -= h*beta**3*z*z
                assert (binary_cubic(left, right) + 1 + (1+beta**6)*z**3
                        + h*beta**3*(left-right)*z*z) % prime == 0
                jac.append([z*gu0, gu0, z*gv0, gv0])
            assert len(echelon(jac, prime=prime)[1]) == 4
            lines.append((a,b,c,d))
    assert len(set(lines)) == len(lines) == 27
    return lines


def clean(f, prime):
    return {m:int(x % prime) for m,x in f.items() if x % prime}


def truncated_product(f, g, order, prime):
    result = defaultdict(int)
    for (i, *v), a in f.items():
        for (j, *w), b in g.items():
            if i+j <= order:
                result[(i+j, *[x+y for x,y in zip(v,w)])] += a*b
    return clean(result, prime)


class CurveChart:
    """Flat complete-intersection chart in coordinates s,t,m,w and the two planes."""
    linear = list(monomials(1, 4))
    quad = [m for m in monomials(2, 4) if m[0]<2 and m[1]<2]
    sextic = [m for m in monomials(6, 4) if m[0]<2 and m[1]<2]

    def __init__(self, line, axis, prime=P, beta=BETA, *, infinity=False, nongraph=False):
        self.line = line
        self.axis = axis
        self.prime = prime
        self.beta = beta
        self.infinity = infinity
        self.nongraph = nongraph

    def residual(self, directions):
        """Coefficients of F after normal reduction modulo the two moving quadrics."""
        prime = self.prime
        order = len(directions)
        a,b,c,d = self.line
        s,t,m,w = [tuple(v) for v in np.eye(4, dtype=int).tolist()]
        def series(*layers):
            return clean({(i,*e):n for i,f in enumerate(layers) for e,n in f.items()}, prime)
        def expansion(basis, start):
            return [dict(zip(basis, v[start:start+len(basis)])) for v in directions]
        m2, w2 = tuple(2*j for j in m), tuple(2*j for j in w)
        squares = [series({m2:a,w2:b}, *expansion(self.quad,0)),
                   series({m2:c,w2:d}, *expansion(self.quad,8))]
        if self.nongraph:
            s,t,m,w = s,m,w,t
        half = pow(2, -1, prime)
        subs = {0:series({}, *expansion(self.linear,20)),
                2:series({m:self.beta}, *expansion(self.linear,16)),
                5:series({w:1}), self.axis:series({m:1})}
        if self.infinity:
            subs[2],subs[self.axis] = subs[self.axis],subs[2]
        i,j = sorted({1,3,4}-{self.axis})
        subs[i], subs[j] = series({s:half,t:half}), series({s:half,t:-half})

        @lru_cache(None)
        def power(i, k):
            if not k:
                return {(0,0,0,0,0):1}
            return truncated_product(power(i,k-1),subs[i],order,prime)

        total = defaultdict(int)
        for exponent, coefficient in polynomial.items():
            f = {(0,0,0,0,0):int(coefficient)*pow(7,-1,prime) % prime}
            for i, k in enumerate(exponent):
                if k:
                    f = truncated_product(f,power(i,k),order,prime)
            for key, value in f.items():
                total[key] += value

        @lru_cache(None)
        def reduce(k, exponent):
            i = next((j for j in (0,1) if exponent[j]>=2),None)
            if i is None:
                return {(k,*exponent):1}
            base = list(exponent)
            base[i] -= 2
            out = defaultdict(int)
            for (j,*term), value in squares[i].items():
                if k+j <= order:
                    exp = tuple(x+y for x,y in zip(base,term))
                    for key, mult in reduce(k+j,exp).items():
                        out[key] += value*mult
            return clean(out, prime)

        normal = defaultdict(int)
        for (k,*exponent), value in clean(total, prime).items():
            for key, mult in reduce(k,tuple(exponent)).items():
                normal[key] += value*mult
        return np.array([[normal[(k,*e)] % prime for e in self.sextic] for k in range(order+1)])


def check_chart(chart):
    prime = chart.prime
    a,b,c,d = chart.line
    assert a*b*c*d*(a*d-b*c) % prime
    unit = np.eye(24,dtype=int)
    assert not chart.residual([]).any()
    matrix = np.array([chart.residual([row])[1] for row in unit]).T
    reduced, pivots = echelon(matrix,reduced=True,prime=prime)
    free = [i for i in range(24) if i not in pivots]
    kernel = unit[free]
    kernel[:,pivots] = -reduced[:len(pivots),free].T % prime
    assert not (matrix @ kernel.T % prime).any()
    assert not kernel[0,20:].any() and kernel[0,16:20].any()
    zero = np.zeros(24,dtype=int)
    def obstruction(v):
        jet = chart.residual([v,zero])
        assert not jet[:2].any()
        return jet[2]
    def in_image(v):
        return len(echelon(np.column_stack((matrix,v)),prime=prime)[1]) == len(pivots)
    assert in_image(obstruction(kernel[0]))
    if chart.axis == 3:
        assert len(free)==1
    else:
        assert len(free)==2 and kernel[1,20:].any()
        u,v = kernel
        # In the cokernel the mixed term vanishes and the transverse square survives.
        assert in_image(obstruction(u+v)-obstruction(u)-obstruction(v))
        assert not in_image(obstruction(v))
    return len(free)


if __name__ == '__main__':
    lines = cubic_lines()
    for axis in (1,3,4):
        counts = Counter(check_chart(CurveChart(line,axis)) for line in lines)
        print('Axis',axis,'tangent dimension counts',dict(counts),flush=True)
