"""Exact checks for cyclic-elliptic-normal.md. No search or float arithmetic."""
from itertools import combinations_with_replacement, product

import sympy as sp

from small_denominator_bound import polynomial, source


class F:
    """The ring (Z/125)[r]/(r^2-3)."""
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a = a % 125
        self.b = b % 125

    def __add__(self, y):
        if type(y) == int:
            return F(self.a + y, self.b)
        return F(self.a + y.a, self.b + y.b)
    __radd__ = __add__

    def __neg__(self):
        return F(-self.a, -self.b)

    def __sub__(self, y):
        return self + -y

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if type(y) == int:
            return F(self.a * y, self.b * y)
        return F(self.a * y.a + 3 * self.b * y.b, self.a * y.b + self.b * y.a)
    __rmul__ = __mul__

    def __pow__(self, n):
        if n == 0:
            return F(1)
        if n < 0:
            return (F(self.a, -self.b) * pow((self.a ** 2 - 3 * self.b ** 2) % 125, -1, 125)) ** (-n)
        if n == 1:
            return self
        y = self ** (n // 2)
        return y * y * self if n % 2 else y * y

    def unit(self):
        return bool(self.a % 5 or self.b % 5)

    def __bool__(self):
        return bool(self.a or self.b)

    def div5(self):
        assert not self.unit()
        return F(self.a // 5, self.b // 5)


def rank(columns, check_last=False):
    """Rank modulo five. Optionally check determinant valuation one as well."""
    A = [list(row) for row in zip(*columns)]
    h, w = len(A), len(columns)
    i = 0
    for j in range(w):
        k = next((k for k in range(i, h) if A[k][j].unit()), None)
        if k is None:
            if check_last:
                assert i == j == h-1 == w-1 and A[i][j].div5().unit()
            continue
        A[k], A[i] = A[i], A[k]
        z = A[i][j] ** (-1)
        A[i] = [a*z for a in A[i]]
        for k in range(i+1, h):
            # Eliminate even the nonunits to retain determinant precision.
            c = A[k][j]
            A[k] = [a-c*b for a, b in zip(A[k], A[i])]
        i += 1
    return i


def mul(a, b, t):
    # Multiply in the affine ring Y^2 = X^3 + t X + 1.
    C = {}
    for (i, y), p in a.items():
        for (j, v), q in b.items():
            u = p * q
            if y + v == 2:
                for n, d in enumerate([u, t * u, F(0), u]):
                    k = (i + j + n, 0)
                    C[k] = C.get(k, F(0)) + d
            else:
                k = (i + j, y + v)
                C[k] = C.get(k, F(0)) + u
    return {k: v for k, v in C.items() if v}


def power(a, n, t):
    if n == 0:
        return {(0, 0): F(1)}
    if n == 1:
        return a
    u = power(a, n // 2, t)
    v = mul(u, u, t)
    return v if n % 2 == 0 else mul(v, a, t)


basis = [{(j, 0): F(1)} for j in range(4)] + [{(j, 1): F(1)} for j in range(2)]


def coord(u):
    return {next(iter(b)): e for b, e in zip(basis, u) if e}


def vector(d):
    return [d.get((i, 0), F(0)) for i in range(19)] + [d.get((i, 1), F(0)) for i in range(17)]


def equations(M, t=F(0)):
    U = [coord(u) for u in M]
    z = [F(0)] * 36
    for powers, k in polynomial.items():
        d = {(0, 0): F(k)}
        for u, n in zip(U, powers):
            if n:
                d = mul(d, power(u, n, t), t)
        z = [a + b for a, b in zip(z, vector(d))]
    return z


def jac(M, t):
    U = [coord(u) for u in M]
    cols = []
    for i in range(6):
        col = {}
        for powers, k in polynomial.items():
            if not powers[i]:
                continue
            d = {(0, 0): F(k * powers[i])}
            for j, (u, n) in enumerate(zip(U, powers)):
                n -= int(j == i)
                if n:
                    d = mul(d, power(u, n, t), t)
            for m, c in d.items():
                col[m] = col.get(m, F(0)) + c
        cols.extend((vector(mul(col, z, t)) for z in basis))
    return cols


def dt(M, t):
    # Degree at most three in t, and 12^(-1) = -52 mod 125.
    e = [equations(M, t+n) for n in (-2, -1, 1, 2)]
    return [(a-8*b+8*c-d)*(-52) for a, b, c, d in zip(*e)]


def universal_relation():
    x, a, b = sp.symbols("x a b")
    f = x**3+a*x+b
    d = a**3+3*b**2
    poly = lambda g: sp.Poly(g, x, a, b, modulus=5)
    P = poly((x**6+a*b*x-d)*f**3).as_expr()
    assert all(P.coeff(x, j) == 0 for j in (4, 9, 14))
    K = sp.Matrix(4, 4, lambda i,j: -P.coeff(x, 5*i+j))
    assert poly(K.det()+d**4).is_zero
    # Odd outputs after the eight pivot columns x^(5i+j) Y, j=0,1.
    g = sp.Poly(f**2, x)
    holes = [i for i in range(17) if i%5 not in (0, 1)]
    shifts = [5*i+j for i in range(2) for j in range(4)]
    C = sp.Matrix([[g.nth(k-j) if k>=j else 0 for j in shifts] for k in holes])
    minor = lambda i: C.extract([k for k in range(9) if k!=i], range(8)).det()
    assert poly(minor(0)-a**2*d).is_zero
    assert poly(minor(2).subs(a,0)-b**4).is_zero
    print("The universal sixth-power relation has rank six and is unique up to scale.")


def translation():
    x, s = sp.symbols("x s")
    f = x**3+s*x**2+x
    rows = []
    for sign in (1, -1):
        B = [(1+sign*x**3,0), (x+sign*x**2,0), (1-sign*x,1)]
        for a, j in B:
            for b, k in B:
                g = sp.Poly(a.xreplace({x:x**5})*b*f**((j*5+k)//2),x)
                rows.append([g.nth(i) if (j+k)%2==0 else 0 for i in range(10)]
                            +[g.nth(i) if (j+k)%2==1 else 0 for i in range(8)])
    D = sp.Matrix(rows).det(method="domain-ge")
    assert sp.Poly(D-(s**2-4)**2,s,modulus=5).is_zero
    print("The translation-invariant block is invertible on every smooth model.")


def seed():
    return [[F(a,b) for a,b in row] for row in (
        [(49,22), (49,26), (67,109), (39,38), (111,73), (6,119)],
        [(32,107), (107,107), (103,74), (55,93), (1,115), (1,103)],
        [(112,105), (53,42), (54,104), (69,78), (14,47), (9,73)],
        [(64,46), (34,80), (1,9), (108,23), (60,57), (20,22)],
        [(122,110), (74,51), (23,18), (11,22), (42,33), (97,115)],
        [(62,119), (15,106), (0,56), (34,36), (45,87), (1,1)])]


def lift(M):
    assert source == (3,0,0,3,0,0)
    t = F(0,20)
    assert rank(M) == 6 and M[5][5].unit() and (4*t**3+27).unit()
    assert not any(equations(M,t))
    J = jac(M,t)[:-1]
    assert rank(J+[dt(M,t)], check_last=True) == 35
    print("The 36 coefficients vanish modulo 125. The Jacobian determinant has valuation one.")


def orbit(M):
    zero = F(0)
    root = F(2,1)
    assert (root-1).unit() and not (root**3-1).unit()
    indices = list(combinations_with_replacement(range(6),2))
    cols = [vector(mul(coord(M[i]), coord(M[j]), zero)) for i,j in indices]
    assert rank(cols) == 12
    nontrivial = 0
    for i,j,k in product(range(3), range(3), range(2)):
        weights = [root**i, F(1), root**j, F((-1)**k), F((-1)**k),
                   root**(-i)*(-1)**k]
        for powers in polynomial:
            val = F(1)
            for weight,n in zip(weights,powers):
                val *= weight**n
            assert not (val-1).unit()
        other = [[x*weights[a]*weights[b] for x in v]
                 for v,(a,b) in zip(cols,indices)]
        joint = rank([a+b for a,b in zip(cols,other)])
        if i or j or k:
            assert joint > 12
            nontrivial += 1
    assert nontrivial == 17
    print("The 18 translates have distinct spaces of quadratic equations.")


if __name__ == "__main__":
    universal_relation()
    translation()
    lift(seed())
    orbit(seed())
