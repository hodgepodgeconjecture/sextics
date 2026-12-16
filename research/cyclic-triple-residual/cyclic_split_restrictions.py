"""Dominant determinants and split projective three-spaces. Exact rank,
coefficient and resultant checks for cyclic-split-restrictions.md.
"""
from collections import Counter
from math import prod
from random import Random

import numpy as np
import sympy as sp

from cyclic_pfaffian_dominance import P, monomials, add, rank
from cyclic_two_parameter_simplicity import MIXED, SECOND
from norm_global_bad_locus import F, k as fixed_k

u, v, T, x, y, w = coordinates = sp.symbols("X0 X1 X2 Y0 Y1 Y2")
k, b, p, d, z = sp.symbols("k b p d z")


def expression(move):
    return sum(a*prod(t**i for t, i in zip(coordinates, m)) for m, a in move.items())


def check_splitting():
    family = sum(t**6 for t in coordinates) + k*expression(MIXED) + b*expression(SECOND)
    assert sp.expand(family.subs({k: fixed_k, b: 0})-F) == 0
    c = k-b
    U, E, Z, K = u**3, u*x*w, T**3, T*x**2
    W, S, V, Y = w**3, u*T*w, T**2*x, x**3
    for a, basis in ((0, [U, E, Z, K]), (3, [W, S, V, Y])):
        assert set(monomials(3, a, (1, 4))) == {
            sp.Poly(f, *coordinates).monoms()[0] for f in basis}
    assert len(monomials(6, 0, (1, 4))) == 16

    restriction = family.subs({v: p*T, y: d*x})
    r, j, i, s, ell, t = sp.symbols("r j i s l t")
    split = ((U+k*(Z+p*d*K)/2)**2 - (r*E+j*Z+i*K)**2
             + (W-b*Y/2)**2 - (s*S+ell*V+t*Y)**2)
    diff = sp.Poly(split-restriction, u, T, x, w)
    terms = {
        S**2: -s**2, E**2: -r**2-c*d, E*Z: -2*r*j-2*s*ell-k*d-b*p**3,
        E*K: -2*r*i-2*s*t-k*p*d**3, Z**2: k**2/4-j**2-1-p**6-b*p**3,
        Z*K: k**2*p*d/2-2*j*i-ell**2-p*(k*d+b),
        K**2: k**2*p**2*d**2/4-i**2-2*ell*t+b*p**2,
        Y**2: b**2/4-t**2-1-d**6,
    }
    assert sp.expand(diff.as_expr()-sum(m*f for m, f in terms.items())) == 0
    L = c*(k**2*d-2*k*d-2*b)+k*d**2*(k*d+b*z)
    M = c*(k**2*d**2+4*b)+k**2*d**5
    H = b**2/4-1-d**6
    A = 4*c*d*(z**2+b*z+1-k**2/4)-(k*d+b*z)**2
    B = 32*c*L*H-z*M**2

    def reduce(f):
        g = f.subs({s: 0, j: -(k*d+b*p**3)/(2*r), i: -k*p*d**3/(2*r)})
        return sp.cancel(g.expand().subs(r**2, -c*d))

    assert reduce(terms[Z**2] + A.subs(z, p**3)/(4*c*d)) == 0
    assert reduce(terms[Z*K] - p*L.subs(z, p**3)/(2*c) + ell**2) == 0
    assert reduce(terms[K**2] - p**2*M/(4*c) + 2*ell*t) == 0
    assert sp.cancel(4*(p*L.subs(z, p**3)/(2*c))*H - (p**2*M/(4*c))**2
                     - p*B.subs(z, p**3)/(16*c**2)) == 0

    # Resultant as the value at the linear root times its denominator squared.
    a2, a1, a0 = sp.Poly(A, z).all_coeffs()
    b1, b0 = sp.Poly(B, z).all_coeffs()
    R = a2*b0**2-a1*b0*b1+a0*b1**2
    assert sp.degree(R, d) == 22
    R0 = 1024*(k-2+d**2)**2*(1+d**6)**2 - k**2*d**6*(k+d**3)**4*((k**2+k*d)/4-1)
    assert sp.expand(R.subs(b, 0)-4*d**3*k**7*R0) == 0
    for a, h, N in ((3, 1, 22), (fixed_k, 0, 19)):
        subs = {k: a, b: h}
        f = sp.Poly((R if h else R0).subs(subs), d, domain=sp.QQ)
        assert f.degree() == N and f.is_sqf
        for g in (d, b0, b1, H):
            assert sp.gcd(f, sp.Poly(g.subs(subs), d, domain=sp.QQ)).degree() == 0
        num, den = (26, 36) if h else (8, 40)
        motion(family, a, h, num, den, f, A, B, L, M, H)
        print(f"{a}, {h}: {N} simple d values and {3*N} split three-spaces")
    assert sp.gcd(sp.Poly(d**2-2, d, modulus=5),
                  sp.Poly(1+d**6, d, modulus=5)).degree() == 0



def motion(family, a, h, num, den, rpoly, A, B, L, M, H):
    """Lift a point at 53. Irreducibility and the deck orbit transfer ranks."""
    from itertools import combinations_with_replacement
    from small_denominator_bound import echelon

    prime = 53

    def mod(g):
        i, j = sp.cancel(g).as_numer_denom()
        return int(i)*pow(int(j), -1, prime) % prime

    P0 = rpoly.clear_denoms(convert=True)[1].primitive()[1]
    irreducibility_prime = {19: 137, 22: 223}[P0.degree()]
    reduction = P0.set_modulus(irreducibility_prime)
    assert reduction.degree() == P0.degree() and reduction.is_irreducible
    assert P0.eval(den) % prime == 0 and P0.diff().eval(den) % prime
    subs = {k: a, b: h, p: num, d: den, z: num**3}
    assert mod(A.subs(subs)) == mod(B.subs(subs)) == 0
    assert mod(B.diff(z).subs(subs)) and mod(H.subs(subs))
    c0, k0, b0 = mod(a-h), mod(a), mod(sp.Integer(h))
    m0, h0 = mod(M.subs(subs)), mod(H.subs(subs))
    assert mod(L.subs(subs)) and c0 and num and den
    slots = [
        u**3+k0*pow(2, -1, prime)*(T**3+num*den*T*x**2),
        u*x*w+pow(2*c0*den, -1, prime)*(
            (k0*den+b0*num**3)*T**3+k0*num*den**3*T*x**2),
        w**3-b0*pow(2, -1, prime)*x**3,
        x**3+num**2*m0*pow(8*c0*h0, -1, prime)*T**2*x,
    ]
    coords = (u, T, x, w)

    def mons(j):
        return [tuple(m.count(i) for i in range(4))
                for m in combinations_with_replacement(range(4), j)]

    def multiple(f, m):
        return sp.Poly(f*prod(t**i for t, i in zip(coords, m)),
                       *coords, modulus=prime).as_dict()

    def block(j, jets=False):
        rows = mons(j)
        cols = [multiple(f, m) for f in slots for m in mons(j-3)]
        if jets:
            special = family.subs({k: k0, b: b0})
            for var in (v, y):
                derivative = special.diff(var).subs({v: num*T, y: den*x})
                cols.extend(multiple(derivative, m) for m in mons(1))
        return np.array([[col.get(m, 0) for col in cols] for m in rows], dtype=np.int64)

    def rk(matrix):
        return len(echelon(matrix, prime=prime)[1])

    assert rk(block(9)) == 220
    mat = block(6, True)
    assert rk(mat[:, :-8]) == 74 and rk(mat) == 81
    # The two character-preserving plane motions add only one column.
    assert rk(mat[:, [*range(80), 81, 86]]) == 75
    print("Degree", P0.degree(), "irreducible modulo", irreducibility_prime,
          "and ranks at 53 are 220, 74, 81, 75")


def dominance(rows, cols, labels, pairs, seed):
    rng = Random(seed)
    index = {m: i for i, m in enumerate(monomials(6, 0))}

    def sample(degree, grade):
        if degree <= 0:
            return {}
        return {m: rng.randrange(1, P) for m in monomials(degree, grade)}

    def minor(a, b, c, d):
        f = Counter()
        for sign, X, Y in ((1, a, d), (-1, b, c)):
            for i, z in X.items():
                for j, t in Y.items():
                    f[add(i, j)] += sign*z*t
        return f

    columns = []

    def append(slot, df):
        for m in slot:
            q = np.zeros(92, dtype=np.int64)
            for e, c in df.items():
                q[index[add(e, m)]] = c % P
            columns.append(q)

    l = [int(i) for i in labels]
    assert sum(l) % 6 == 0 and sum(rows)+sum(cols) == 6
    M = {(i, j): sample(r+c, l[i]+l[j+3]) for i, r in enumerate(rows)
         for j, c in enumerate(cols)}
    for (i, j), f in M.items():
        g = minor(*(M[a, b] for a in range(3) if a != i for b in range(3) if b != j))
        append(f, g)  # column signs immaterial
    for deg, weight in pairs:
        f, h = sample(deg, weight), sample(6-deg, -weight)
        append(f, h)
        append(h, f)
    assert rank(columns) == 92, (labels, pairs)
    print(labels, pairs, len(columns), "parameters, rank 92")


if __name__ == "__main__":
    check_splitting()
    cubics = ((3, 0), (3, 3))
    for lab in ("014520", "025410"):
        dominance((0, 2, 2), (-1, 1, 2), lab, cubics, 4431)
    for lab, h in (("045201", 0), ("045423", 3)):
        for pairs in (cubics, ((2, 0), (3, h))):
            dominance((0, 3, 3), (-2, 1, 1), lab, pairs, 9117)
