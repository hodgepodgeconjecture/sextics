"""Finite algebra and Cauchy sums for the 1291-line configuration.

Python 3.10 or later and python-flint 0.9.0. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations
from math import prod
from pathlib import Path
import subprocess
import tempfile

from flint import fq_default_ctx, fq_default_poly_ctx, nmod_poly


K = fq_default_ctx(5, 3, "b")
R = fq_default_poly_ctx(K)
z = R.gen()
b = K.gen()
assert b**3+3*b+3 == 0
table = [K([j % 5, j//5 % 5, j//25]) for j in range(125)]
N = 1290
A0 = (29, 92, 1, 17, 0, 26)
B0 = (39, 72, 20, 70, 1, 43)


def candidates():
    source = Path(__file__).with_name("cyclic_prym_star_directions.cpp")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"directions"
        subprocess.run(["c++", "-std=c++17", "-O3", source, "-o", exe], check=True)
        rows = subprocess.check_output([exe], text=True).splitlines()
    return [R([table[int(x)] for x in row.split()]) for row in rows]


def locate(terms):
    u, v, w, det = candidates()
    a = [R([table[x]]) for x in A0]
    b0 = [R([table[x]]) for x in B0]
    p = [y+z**5*x for x,y in zip(a,b0)]
    x = [h**5 for h in p]
    y = [x0**25*z+y0**25 for x0,y0 in zip(a,b0)]
    c = x[0]*y[1]-x[1]*y[0]

    # Keep nonzero simple candidates and intersect with two of the equations.
    # No completeness of the search or resultant formula is required.
    r = det//det.gcd(det.derivative())
    r = r//r.gcd(u*z*c)
    d = [R([]) for _ in range(6)]
    for j,h in zip((2,3,5), (u,v,w)):
        h = h % r
        d[j] = c*h % r
        d[0] += (y[j]*x[1]-x[j]*y[1])*h
        d[1] += (x[j]*y[0]-y[j]*x[0])*h
    r = r.gcd(sum((f**6 for f in d), R([])))
    e4 = sum((3*f**2*g**4 for f,g in zip(d,p)), R([]))
    for term in terms:
        for ij in combinations(range(6), 2):
            e4 += 3*prod((d if h in ij else p)[j] for h,j in enumerate(term))
    r = r.gcd(e4)
    assert r.is_monic() and r.is_squarefree() and r.degree() == N and r[0] != 0
    inv = d[2].inverse_mod(r)
    d = [(f*inv) % r for f in d]

    # Change the generator to t = z^5. For a function g on the old roots,
    # take every fifth moment of g, via the expansion at infinity of
    # (g r' mod r)/r. Lagrange interpolation then gives g on the t-roots.
    m = R([x**5 for x in r.coeffs()])
    assert m.is_squarefree()
    reciprocal = r.reverse().inverse_series_trunc(5*N)
    im = m.derivative().inverse_mod(m)

    def convert(g):
        top = (g*r.derivative()) % r
        series = (top.reverse(N-1)*reciprocal).truncate(5*N)
        lower = R([series[5*j] for j in range(N)])
        num = (lower*m.reverse()).truncate(N).reverse(N-1)
        answer = num.mul_mod(im,m)
        assert answer.compose_mod(z**5,r) == g
        return answer

    return a, b0, [convert(g) for g in d], m


def constant(x=0):
    return nmod_poly([x % 125], 125)


class Ring:
    """One element in the unramified algebra modulo 125, in basis 1,b,b^2.

    Each slot is a polynomial in the attachment parameter t. The one
    modulus for t is installed by setup(), with a monic integral lift.
    """

    def __init__(self, data=0):
        if isinstance(data, tuple):
            self.val = data
        elif isinstance(data, int):
            self.val = constant(data), constant(), constant()
        elif not data:
            self.val = (constant(),)*3
        else:
            cols = zip(*(c.to_list() for c in data.coeffs()))
            self.val = tuple(nmod_poly([int(u) for u in row], 125) for row in cols)
            assert len(self.val) == 3

    def size(self):
        return max(v.length() for v in self.val)

    def reduce(self, divisor=1):
        """Check coefficientwise divisibility, then divide and reduce mod 5."""
        values = []
        for i in range(self.size()):
            digits = [int(v[i]) for v in self.val]
            assert all(d % divisor == 0 for d in digits)
            values.append(table[sum(((d//divisor) % 5)*5**k
                                    for k,d in enumerate(digits))])
        return R(values)

    def residue(self, divisor=1):
        return Ring(self.reduce(divisor))

    def component(self, i):
        return Ring(tuple(constant(int(v[i])) for v in self.val))

    def __add__(self, y):
        if isinstance(y, int):
            return Ring((self.val[0]+y % 125, *self.val[1:]))
        return Ring(tuple(a+b for a,b in zip(self.val,y.val)))

    __radd__ = __add__

    def __neg__(self):
        return Ring(tuple(-p for p in self.val))

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return y+(-self)

    def raw(self, y):
        # Product before reduction in t. Use b^3 = -3b-3.
        a,b,c = self.val
        d,e,g = y.val
        j,h,i = a*d, b*e, c*g
        k = (a+b)*(d+e)-j-h
        l = (b+c)*(e+g)-h-i
        o = (a+c)*(d+g)-j-i+h
        return Ring((j-3*l, k-3*(l+i), o-3*i))

    def __mul__(self, y):
        if isinstance(y, int):
            return Ring(tuple(p*(y % 125) for p in self.val))
        val = self.raw(y)
        if val.size() <= N:
            return val
        top = val.reverse(2*N-2).raw(self.recip).cut(N-1).reverse(N-2)
        return (val-self.mod.raw(top)).cut(N)

    __rmul__ = __mul__

    def __pow__(self, e):
        assert e >= 0
        if e == 0:
            return Ring(1)
        if e == 1:
            return self
        if e % 2:
            return self*(self**(e-1))
        half = self**(e//2)
        return half*half

    def inv(self):
        y = Ring(self.reduce().inverse_mod(self.mod.reduce()))
        for _ in range(2):
            y = y*(2-self*y)
        assert (self*y-1).size() == 0
        return y

    def diff(self):
        return Ring(tuple(v.derivative() for v in self.val))

    def reverse(self, k):
        return Ring(tuple(v.reverse(k) for v in self.val))

    def cut(self, k):
        return Ring(tuple(v.truncate(k) for v in self.val))

    def trace(self):
        return (self*self.dm).component(N-1)

    def cauchy(self):
        """Regular value and derivative after removing the pole on each sheet."""
        num = self*self.dm
        c0 = (num.diff()-self*self.d2)*self.im
        c1 = (63*num.diff().diff()-c0*self.d2-self*self.d3)*self.im
        return c0,c1

    @classmethod
    def setup(cls, m):
        cls.mod = Ring(m)
        rev = cls.mod.reverse(N)
        u = Ring(m.reverse().inverse_series_trunc(N))
        for _ in range(2):
            u = u.raw(2-rev.raw(u).cut(N)).cut(N)
        assert (u.raw(rev).cut(N)-1).size() == 0
        cls.recip = u
        cls.dm = cls.mod.diff()
        cls.im = cls.dm.inv()
        cls.d2 = cls.dm.diff()*63
        cls.d3 = cls.dm.diff().diff()*21
        assert (Ring(1).trace()-N).size() == 0


def model(terms):
    a,b0,d,m = locate(terms)
    Ring.setup(m)
    return [list(map(Ring,row)) for row in (a,b0,d)]+[Ring(z)]
