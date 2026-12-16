"""Equal sheet values at two double zeros. See Section 8 of the projection note."""
import numpy as np
import sympy as sp
from sympy.polys.rings import ring


R, Z, f, D, b, a = ring("Z,f,D,b,a", sp.GF(5))


def sheet():
    V, lam = 3, 1
    Q = Z**2+D
    L = lam*Z**2+a*Z+b
    W = 3*(-2*lam*V**2+2*4*V+V*(2-V)*f)
    M = 4*Z+W

    def poly(U):
        return V**2*Q*(U**3+3*(U+L)**3)+V*U*Q**3*(Q+M)-Q**5*M-M**5*(Q+M)

    U = Z**3+f*Z**2
    for i in (9, 8):
        # S/2=1 at V=3. Solve successively for g,c.
        U -= Z**(i-8)*poly(U).coeff_wrt(Z, i)
    P = poly(U)
    assert all(not P.coeff_wrt(Z, i) for i in range(8, 12))
    forms = [P.coeff_wrt(Z, i) for i in (7, 6, 5, 4)]
    # Differentiate before substituting the solved rows.
    S, u, q, l, m, v = ring("u,q,l,m,v", sp.GF(5))
    pol = v**2*q*(u**3+3*(u+l)**3)+v*u*q**3*(q+m)-q**5*m-m**5*(q+m)

    def evaluate(p):
        return sum(int(k)*U**i*Q**j*L**r*M**s*V**t
                   for (i, j, r, s, t), k in p.items())

    assert evaluate(pol) == P
    cols = [evaluate(pol.diff(x))*Z**k for x in S.gens for k in (0, 1)]
    assert all(p.degree(Z) <= 11 for p in cols)
    return forms, cols


def mons(w):
    return [(0, w-i*2-j*3-k*2, i, j, k)
            for i in range(w//2+1) for j in range((w-i*2)//3+1)
            for k in range((w-i*2-j*3)//2+1)]


def reduce_rows(M):
    assert M.dtype == np.uint8 and M.max() < 5
    j = 0
    piv = []
    for i in range(M.shape[1]):
        if j == M.shape[0]:
            break
        ids = M[j:, i].nonzero()[0]
        if not ids.size:
            continue
        h = j+ids[0]
        M[[j, h]] = M[[h, j]]
        M[j, i:] = (M[j, i:]*pow(int(M[j, i]), -1, 5)) % 5
        ix = M[:, i].nonzero()[0]
        ix = ix[ix != j]
        M[ix, i:] = (M[ix, i:]+(5-M[ix, i, None])*M[j, i:]) % 5
        piv.append(i)
        j += 1
    assert np.array_equal(M[:j, piv], np.eye(j, dtype=np.uint8))
    return piv


def matrices(forms):
    n = 17
    basis = [m for w in range(n, -1, -1) for m in mons(w)]
    lookup = {m: i for i, m in enumerate(basis)}
    rows = []
    for j, F in enumerate(forms):
        for w in range(n-4-j+1):
            for t in mons(w):
                row = np.zeros(len(basis), np.uint8)
                for m, c in F.items():
                    row[lookup[tuple(x+y for x, y in zip(m, t))]] = int(c) % 5
                rows.append(row)
    M = np.array(rows)
    assert M.shape == (903, 726)
    piv = reduce_rows(M)
    free = [i for i in range(len(basis)) if i not in piv]
    assert len(free) == 70 and free[-1] == len(basis)-1
    assert all(sum(i*j for i, j in zip((0, 1, 2, 3, 2), basis[k])) <= 14 for k in free)
    # Check surjectivity separately in the three highest graded pieces.
    for w in (15, 16, 17):
        homogeneous = [[int(F.get(tuple(x-y for x, y in zip(m, t)), 0)) % 5
                        for m in mons(w)]
                       for j, F in enumerate(forms) for t in mons(w-4-j)]
        assert len(reduce_rows(np.array(homogeneous, np.uint8))) == len(mons(w))
    C = np.zeros((len(basis), 70), int)
    C[free] = np.eye(70, dtype=int)
    C[piv] = -M[:len(piv), free].astype(int) % 5
    mats = [np.array([C[lookup[tuple(i+(k == j) for k, i in enumerate(basis[h]))]]
                      for h in free], dtype=np.int32) for j in range(1, 5)]
    return mats, [basis[h] for h in free]


def main():
    forms, cols = sheet()
    mats, basis = matrices(forms)
    I = np.eye(70, dtype=np.int32)
    cache = {(0, 0, 0, 0): I}
    assert all(not ((x @ y-y @ x) % 5).any() for x in mats for y in mats)

    def mono(m):
        if m not in cache:
            i = next(j for j, x in enumerate(m) if x)
            cache[m] = mono(tuple(x-(i == j) for j, x in enumerate(m))) @ mats[i] % 5
        return cache[m]

    def ev(p):
        return sum(((int(c) % 5)*mono(m[1:]) for m, c in p.items()), 0*I) % 5

    assert all(not ev(p).any() for p in forms)
    assert np.array_equal([mono(m[1:])[-1] for m in basis], I)
    K = [I[-1]]
    for _ in range(70):
        K.append(K[-1] @ mats[-1] % 5)
    assert len(reduce_rows(np.array(K[:70], dtype=np.uint8))) == 70
    # Independent check that a has 70 distinct geometric values.
    rel = np.column_stack(K).astype(np.uint8)
    assert reduce_rows(rel) == list(range(70))
    t = sp.Symbol("t")
    p = sp.Poly(t**70-sum(int(c)*t**i for i, c in enumerate(rel[:, 70])), t, modulus=5)
    assert p.gcd(p.diff()).degree() == 0
    print("At lambda=1 the sheet algebra has dimension 70 and a separates its points.")
    B = np.block([[ev(p.coeff_wrt(Z, k)) for p in cols] for k in range(2, 12)])
    assert B.shape == (700, 700)
    assert len(reduce_rows(B.astype(np.uint8))) == 700
    print("Odd coefficient matrix on the sheet algebra has rank 700.")


if __name__ == "__main__":
    main()
