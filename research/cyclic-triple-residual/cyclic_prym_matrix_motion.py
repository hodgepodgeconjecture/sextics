"""Two motions of a cubic matrix factorization on the fixed sextic.

Python 3.10+ and SymPy. All calculations are over Q.
Prepared with OpenAI Codex assistance.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations

import sympy as sp

X = sp.symbols("u v T x y w")
u, v, T, x, y, w = X
Z = [t**3 for t in X]+[y*w*w, x*w*w, v*y*y, v*x*y, u*y*w, u*u*y]
F = 7*sum(t**6 for t in X)+5*((u**3+u*y*w+v*x*y)*T**3
                              +u**3*v*x*y+u*u*w*w*x*y+u*v*y**3*w)
M = sp.diag(*([14]*6+[0]*6))
for i, j, c in [(0, 2, 5), (0, 9, 5), (2, 9, 5), (2, 10, 5),
                (7, 11, 5), (8, 10, 5), (6, 9, 5), (7, 8, -5)]:
    M[i, j] = M[j, i] = c
N = M.inv()
E = tuple(range(4, 12))
L = [0]*4+[0, w, y, x, 0, 0, 0, 0]
Q = [0]*4+[y*y, 0, 0, 0, v*y, v*x, u*w, u*u]
lam = [855*N[i, 11] for i in range(12)]
mu = [N[i, 0] for i in range(12)]
a = [0]*12
a[0], a[11] = -T**2*y, T**2*u


def clean(b):
    return {I: g for I, h in b.items() if (g := sp.expand(h)) != 0}


def contract(c, b):
    d = defaultdict(int)
    for I, h in b.items():
        for i, j in enumerate(I):
            d[I[:i]+I[i+1:]] += (-1)**i*c[j]*h
    return clean(d)


@lru_cache(None)
def minor(I, J):
    return N.extract(I, J).det()


def square(b):
    k = len(next(iter(b)))
    # b is decomposable, so only the scalar part remains.
    return sp.expand((-1)**(k*(k-1)//2)*sum(
        f*g*minor(I, J) for I, f in b.items() for J, g in b.items())/2**k)


def vector(q):
    return {(i,): t for i, t in enumerate(q) if t != 0}


def metric(b):
    return list(N*sp.Matrix(b))


def exp(g):
    return sp.Poly(g, *X).monoms()[0]


def sub(s, t):
    return tuple(i-j for i, j in zip(s, t))


def add(s, t):
    return tuple(i+j for i, j in zip(s, t))


degrees = tuple(map(exp, Z))


def split(g):
    q = [0]*12
    for s, c in sp.Poly(g, *X).terms():
        for i, t in enumerate(degrees):
            r = sub(s, t)
            if min(r) >= 0:
                q[i] += c*sp.prod(z**j for z, j in zip(X, r))
                break
        else:
            raise AssertionError(s)
    assert sp.expand(sum(t*z for t, z in zip(q, Z))-g) == 0
    return q


def compute():
    assert sp.expand((sp.Matrix(Z).T*M*sp.Matrix(Z))[0]-2*F) == 0
    assert all(Z[i] == y*Q[i]+w*w*L[i] for i in E)
    assert lam[4:] == [0, 0, 45, 171, 70, 0, 171, 70]
    b = contract(lam, contract(Q, contract(L, {E: 1})))
    assert not contract(Z, vector(a)) and not contract(Z, b)
    split(-square(vector(a)))
    s = split(-square(b))
    c = {I: -T**2*t for I, t in contract(lam, contract(mu, contract(L, {E: 1}))).items()}
    assert contract(Z, c) == {I: -f for I, f in contract(metric(a), b).items()}
    print("Gram, two tangent equations and all three quadratic terms verified")

    # The ternary implicit function argument.
    assert all(any(min(sub(m, degrees[i])) >= 0 for i in (0, 2, 4, 11))
               for m in [(i, 0, j, 0, 6-i-j, 0) for i in range(7) for j in range(7-i)])
    H = (6, 7, 8, 9, 10, 11)
    A = u*v**2*x**2*w
    test = sum((-1)**i*a[h]*b.get(H[:i]+H[i+1:], 0) for i, h in enumerate(H))
    top = -70*sp.prod(t**2 for t in X)
    assert sp.expand(A*test-top) == 0
    print("One integrable direction, exterior pairing coefficient -70")
    return b, s


TEST = [(exp(v**2*x**2*y*w), (6, 7, 8, 10)),
        (exp(v**2*x*y**2*w), (6, 7, 9, 10))]


def functional(form):
    return sum(sp.Poly(form.get(I, 0), *X).coeff_monomial(m) for m, I in TEST)


def shuffle(I, J):
    return (-1)**sum(i > j for i in I for j in J)


@lru_cache(None)
def word(I, J, H):
    # Coefficient of H in the grade-four part of the anticommutator.
    n = (len(J)+1)//2
    t = 0
    for K in combinations(I, 5-n):
        if not set(K) <= set(H):
            continue
        U = tuple(i for i in H if i not in K)
        if not set(U) <= set(J):
            continue
        A = tuple(i for i in I if i not in K)
        B = tuple(i for i in J if i not in U)
        sign = shuffle(K, A)*shuffle(B, U)*shuffle(K, U)
        t += sign*minor(A, B)
    return t*(-1)**(n*(n-1)//2)*sp.Rational(2, 2**n)


@lru_cache(None)
def degree(I):
    return tuple(map(sum, zip(*(degrees[i] for i in I))))


def cubic(I, total):
    return sub(total, degree(I))


def image_test(b, k):
    # Form the row g |-> functional({b,g}_4) on cubic k-vectors,
    # partitioned by the multidegree in the Koszul complex.
    values = defaultdict(lambda: defaultdict(int))
    for m, H in TEST:
        for I, f in b.items():
            terms = [(sub(m, t), c) for t, c in sp.Poly(f, *X).terms()
                     if min(sub(m, t)) >= 0]
            if not terms:
                continue
            for J in combinations(range(12), k):
                a0 = word(I, J, H)
                if a0:
                    for t, c in terms:
                        values[add(t, degree(J))][J] += a0*c

    count = 0
    for total, row in values.items():
        if not any(row.values()):
            continue
        count += 1
        # The entire block of contraction by Z on this multidegree.
        basis = [J for J in combinations(range(12), k) if min(cubic(J, total)) >= 0]
        A = defaultdict(lambda: [0]*len(basis))
        for i, J in enumerate(basis):
            for j in range(k):
                A[J[:j]+J[j+1:]][i] = (-1)**j
        V = sp.polys.matrices.DomainMatrix.from_list_sympy(
            len(A), len(basis), list(A.values())).to_field()
        R = sp.polys.matrices.DomainMatrix.from_list_sympy(
            1, len(basis), [[row[J] for J in basis]]).to_field()
        assert V.rank() == V.vstack(R).rank()
    assert count == {1: 1, 5: 6, 9: 0}[k]
    print("Degree", k, "blocks checked", count)


def obstruction(b, s):
    # Only the grade-five part can contract to grade four.
    for J in combinations(range(12), 5):
        row = defaultdict(int)
        for m, H in TEST:
            if set(H) <= set(J):
                j = next(i for i in J if i not in H)
                c = sub(m, degrees[j])
                if min(c) >= 0:
                    row[c] += (-1)**J.index(j)
        assert not any(row.values())
    for k in (1, 5, 9):
        image_test(b, k)
    value = functional(contract(metric(s), b))
    print("Pure cubic obstruction", value)
    assert value == sp.Rational(63, 200)


if __name__ == "__main__":
    obstruction(*compute())
