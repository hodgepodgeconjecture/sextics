"""Classify coordinate-monomial twisted cubics and test every characteristic-zero seed."""
from collections import Counter
from itertools import permutations, product
import numpy as np
from paired_plane_audit import F, coords, sp
from monomial_conic_source import modrank

T = sp.Symbol('T')
p = 13
terms = sp.Poly(F, *coords).terms()
weights = (1, 3, 3, 0, 0, 2)
def possible_patterns(degree):
    possible = set()
    for pattern in set(permutations((0,0,1,degree-1,degree,degree))):
        counts = Counter(sum(i*j for i,j in zip(exp,pattern)) for exp,c in terms)
        if min(counts.values()) > 1:
            possible.add(pattern)
    return possible

assert possible_patterns(3) == {weights, tuple(3-i for i in weights)}
# At d >= 8 restriction degrees are i*(d-1)+j with 0 <= i,j <= 6.
# Distinct bidegrees give distinct powers, so d=8 covers every larger d.
assert all(not possible_patterns(degree) for degree in range(4,9))

# Recover the coefficient equations directly from the pinned polynomial.
x,w,a,b = sp.symbols('x w a b')
base = (T,x*T**3,w*T**3,1,a,b*T**2)
restricted = sp.Poly(F.subs(dict(zip(coords,base))),T)
assert restricted == sp.Poly(7*(a**6+1) + T**6*(7+5*a*b*b+5*a*x*(1+a*a*b)) +
                             T**12*(7*b**6+5*w**3*(1+a*b+a*x)) +
                             7*T**18*(x**6+w**6),T)
def check(a,d):
    k = 10
    P = lambda f: sp.Poly(f,T,modulus=p)
    B = P(T)
    n = P(-1-k*a*T*T)
    h = P(k*a*(1+a*a*T))
    f = B**6*h**4+k*d**3*n**3*((1+a*B)*h+a*n)
    assert f.degree() == 10 and sp.gcd(f,f.diff()*n*h*B).degree() == 0
    f = f.monic()
    I = np.eye(10,dtype=np.int64)
    companion = np.zeros_like(I)
    companion[1:,:-1] = I[:-1,:-1]
    companion[:,-1] = [-int(f.nth(i))%p for i in range(10)]
    def matrix(poly):
        out = np.zeros_like(I)
        for coeff in poly.all_coeffs():out = (out@companion+int(coeff)*I)%p
        return out
    X = matrix((n*sp.invert(h,f))%f)
    scale = [I,X,d*X%p,I,a*I%p,companion]
    powers = [[I] for _ in scale]
    for v,row in zip(scale,powers):
        for _ in range(6):row.append(row[-1]@v%p)
    J = np.zeros((19,24,10,10),dtype=np.int64)
    exact = np.zeros((19,10,10),dtype=np.int64)
    for exp,coeff in terms:
        degree = sum(i*j for i,j in zip(weights,exp))
        value = I
        for row,e in zip(powers,exp):value=value@row[e]%p
        exact[degree] += int(coeff)*value
        for j,e in enumerate(exp):
            if not e:continue
            value = I
            for i,m in enumerate(exp):value=value@powers[i][m-(i==j)]%p
            for shift in range(4):
                J[degree-weights[j]+shift,4*j+shift] += int(coeff)*e*value
    assert not np.any(exact%p)
    rank = modrank(J.transpose(0,2,1,3).reshape(190,240))
    return rank

if __name__ == '__main__':
    units = [v for v in range(1,p) if pow(v,6,p)==p-1]
    result = Counter(check(a,d) for a,d in product(units,repeat=2))
    print('Ranks on all degree-ten algebras:',result)
    assert result == {190:36}
