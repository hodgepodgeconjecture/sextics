"""Reflection I with two irreducible quadratic factors.

Binary forms are arrays in ascending t-degree on s=1. Work modulo five
after the two marked equations have been divided by k=5/7. The coefficient
checks identify the member and the two test inputs over the rationals.
"""

import numpy as np
import sympy as sp

from small_denominator_bound import polynomial, source


V, T, BPLUS, Z, B, H = [
    np.array(f, dtype=np.int64) for f in (
        (1, 2, 3, 1), (2, 1, 1, 4), (1, 2, 3, 2),
        (4, 0, 3, 0, 3, 0, 3), (1, 0, 0, 0, 1), (1, 4, 3, 1, 4, 4, 2, 2))]
SEED = [V, T, BPLUS, Z, B, H]
DEG = [3, 3, 3, 6, 4, 7]
A = np.array([1, 0, -1])
ST = np.array([0, 1, 0])
D = np.array([0, 0, 1, 0, 1, 0, 0])


def record():
    u, v, t, b, z, w, r, a = sp.symbols('u v T b z w R a')
    x, y = (b+z)/2, (b-z)/2
    k = sp.Rational(5, 7)
    ell = t**3+v*(b*b-z*z)/4
    M = (v**6+t**6+(b**6+15*b**4*z**2+15*b**2*z**4+z**6)/32
         + k*((r**2+v*t**3)*(b*b-z*z)/4 + r*(v*(b**3+3*b*z**2)/4+t**3*b)))
    FI = u**6+w**6+k*ell*u**3+M.subs(r, u*w)
    extra = u*w*x*(v*x**2+t**3)
    xx, yy = sp.symbols('x y')
    target = (7*FI-5*extra).subs({b: xx+yy, z: xx-yy})
    assert sp.Poly(target, u, v, t, xx, yy, w).as_dict() == polynomial
    assert source == (3, 0, 0, 3, 0, 0)
    alpha = (3*b*b+z*z)/8
    assert sp.expand((x**3-y**3)/2-z*alpha) == 0
    assert sp.expand((extra-extra.subs(z, -z))/2-u*w*z*(v*alpha+t**3/2)) == 0

    # The two marked equations, the perturbation of the middle coefficient.
    s, t, L, N, J, C, U, P, Q, S = sp.symbols('s t L N J C U P Q S')
    det = s**2-t**2
    j1 = (s*L-t*N)/det
    j2 = (s*N-t*L)/det
    G = a-(s/t+t/s)*C-s*t*j1*j2
    split = ((U**2+s*j1*U+s*C/t)*(U**2+t*j2*U+t*C/s)+U**2*G)
    assert sp.cancel(split-(U**4+L*U**3+a*U**2+C*N*U+C**2)) == 0
    shift = (sp.diff(G, L)*P+sp.diff(G, N)*Q+S).subs({L: det*J, N: 0})
    assert sp.cancel(det*shift-(det*S+J*(2*(s*t)**2*P-s*t*(s*s+t*t)*Q))) == 0
    print('Protected record, two added terms, and transfer identities verified.')


def mul(*fs):
    answer = [1]
    for f in fs:
        answer = np.convolve(answer, f) % 5
    return np.asarray(answer)


def power(a, n):
    return mul(*([a]*n))


def echelon(mat):
    a = mat.copy() % 5
    piv = []
    for j in range(a.shape[1]):
        r = len(piv)
        k = np.flatnonzero(a[r:, j])
        if not len(k):
            continue
        i = r+k[0]
        a[[r, i]] = a[[i, r]]
        a[r] = a[r]*pow(int(a[r, j]), -1, 5) % 5
        co = a[:, j].copy()
        co[r] = 0
        a = (a-co[:, None]*a[r]) % 5
        piv.append(j)
    return a, piv


def rank(mat):
    return len(echelon(mat)[1])


def solve(mat):
    """Return a right inverse and a basis of the kernel of a surjection."""
    e, piv = echelon(mat)
    n = mat.shape[1]
    assert len(piv) == len(mat)
    aug, cols = echelon(np.c_[mat[:, piv], np.eye(len(mat), dtype=np.int64)])
    assert cols == list(range(len(mat)))
    x = np.zeros((n, len(piv)), dtype=np.int64)
    x[piv] = aug[:, len(mat):]
    free = [i for i in range(n) if i not in piv]
    k = np.zeros((n, len(free)), dtype=np.int64)
    k[free] = np.eye(len(free), dtype=np.int64)
    k[piv] = -e[:, free] % 5
    assert not np.any((mat@x-np.eye(len(mat), dtype=np.int64)) % 5)
    assert not np.any(mat@k % 5)
    return x, k


def jacobian(L, M, offset):
    def block(f, n):
        return np.array([np.pad(f, (i, n-i)) for i in range(n+1)]).T

    return np.vstack([np.hstack([block(f[:m-n+1], n+offset)
                                 for f, n in zip(row, DEG)])
                      for m, row in ((9, L), (18, M))]) % 5


def matrices(seed):
    v, t, b, z, big, _ = seed
    L = [4*(power(b, 2)-z), 3*power(t, 2), 3*mul(b, v), v, np.zeros(6, int), -A]
    M = [power(v, 5), power(t, 5), 3*power(b, 5), 4*power(z, 2),
         2*mul(D, big, big), np.zeros(12, int)]
    return jacobian(L, M, 0), jacobian(L, M, -1)


def verify_seed():
    v, t, b, z, big, h = SEED
    assert not np.any((power(t, 3)+4*mul(v, power(b, 2)-z)-mul(A, h)) % 5)
    assert not np.any((power(v, 6)+power(t, 6)+3*power(b, 6)
                       +3*power(z, 3)-mul(D, power(big, 3))) % 5)
    q = sp.Symbol('q')

    def pol(f):
        return sp.Poly(sum(int(u)*q**i for i, u in enumerate(f)), q, modulus=5)

    assert all(f[0] and f[-1] for f in (z, big, h))
    assert pol(big).is_sqf and pol(z).is_sqf
    assert pol(big).gcd(pol(z)*pol(h)).degree() == 0
    assert pol(v).gcd(pol(t)).gcd(pol(b)).degree() == 0 and v[-1]
    assert rank(np.array([v, t, b])) == 3
    j, jt = matrices(SEED)
    assert j.shape == (29, 32) and jt.shape == (27, 26)
    assert rank(j) == 29 and rank(jt) == 26
    alpha = (3*power(b, 2)+z)*2 % 5
    src = mul(ST, ST, h, alpha)
    extra = mul(A, ST, big, mul(v, alpha)+3*power(t, 3))
    for col in (src, extra):
        assert rank(np.c_[jt, np.r_[np.zeros(9, int), col]]) == 27
    print('Seed ranks 29, 26 and 27 for each of the two trace tests.')


if __name__ == '__main__':
    record()
    verify_seed()
