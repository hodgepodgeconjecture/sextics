"""The ramified fiber in the ordinary scaling of cyclic-elliptic-triple.md."""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from cyclic_elliptic_triple_equal import mons
from cyclic_elliptic_triple_finite import eliminate


def terms(P):
    assert all(not z and not B for z, _, _, _, _, _, _, B in P)
    return [(int(c) % 5, ell, (0, x, y, z, a))
            for (_, _, y, z, x, ell, a, _), c in P.items()]


def equations():
    eq, v, B = eliminate(True, export=True)
    S = 2*v-v**2
    assert S.compose(v, v.ring(3)) == v.ring(2)
    out = []
    for F in eq:
        # F = S^6 times the desired polynomial. Keep this common unit
        # on the differential as well, including in the two comparison rows.
        F = F.compose(B, v-v**2)
        T = F.diff(v)*S-F*S.diff(v)
        f = F.compose(v, v.ring(3))
        dV = T.compose(v, v.ring(3))*3  # 1/S(3)=3
        derivatives = [f.diff(f.ring.gens[i]) for i in (4, 2, 3)]+[dV]
        out.append((terms(f), [terms(p) for p in derivatives]))
    return out


def shift(m, t):
    return tuple(x+y for x, y in zip(m, t))


def weight(t):
    return t[1]+2*t[2]+3*t[3]+2*t[4]


def pivots(M, n):
    # Eliminate the weight-w columns only. The right hand side gives
    # reductions in terms of lower weights, with polynomial coefficients.
    piv = []
    for i in range(n):
        d = len(piv)
        ids = M[d:, i].nonzero()[0]
        if not len(ids):
            continue
        j = d+ids[0]
        M[[d, j]] = M[[j, d]]
        M[d, i:] = (M[d, i:]*pow(int(M[d, i]), -1, 5)) % 5
        ix = M[:, i].nonzero()[0]
        ix = ix[ix != d]
        M[ix, i:] = (M[ix, i:]+(5-M[ix, i, None])*M[d, i:]) % 5
        piv.append(i)
    assert not M[len(piv):].any()
    return piv


def normal_basis(forms):
    basis, normal = [], {}
    for w in range(24):
        columns = mons(w)
        index = {m: i for i, m in enumerate(columns)}
        rows = []
        for j, (F, _) in enumerate(forms[:4]):
            if w < 4+j:
                continue
            for t in mons(w-4-j):
                row = np.zeros(len(columns)+70*(1+w), np.int32)
                rhs = row[len(columns):].reshape(-1, 70)
                for c, ell, m in F:
                    g = shift(m, t)
                    assert weight(g)+ell <= w
                    if weight(g) == w:
                        row[index[g]] += c
                    else:
                        p = normal[g]
                        rhs[ell:ell+len(p)] -= c*p
                rows.append(row)
        M = (np.array(rows) % 5).astype(np.uint8)
        piv = pivots(M, len(columns)) if rows else []
        free = [i for i in range(len(columns)) if i not in piv]
        for i in free:
            u = np.zeros((w+1, 70), np.int32)
            u[0, len(basis)] = 1
            basis.append(columns[i])
            normal[columns[i]] = u
        for k, i in enumerate(piv):
            r = M[k, len(columns):].reshape(-1, 70).astype(np.int32)
            for q in free:
                r -= int(M[k, q])*normal[columns[q]]
            normal[columns[i]] = r % 5
    assert len(basis) == 70 and weight(basis[-1]) == 14 and basis[0] == (0,)*5
    return basis, normal


def multiply(forms):
    basis, normal = normal_basis(forms)
    mat = np.zeros((420, 24, 4, 70), np.int32)
    for j, (_, derivs) in enumerate(forms):
        for i, t in enumerate(basis):
            for x, derivative in enumerate(derivs):
                for c, ell, m in derivative:
                    p = normal[shift(m, t)]
                    assert len(p)+ell <= 24
                    mat[70*j+i, ell:ell+len(p), x] += c*p
    return (mat % 5).astype(np.uint8)


def comparisons(forms):
    # Products of the common a and the two comparisons, as rows
    # in the same spanning set. Test separation for every lambda.
    basis, normal = normal_basis(forms)
    entries = [[(1, 0, (0, 0, 0, 0, 1))], forms[4][0], forms[5][0]]
    M = np.zeros((3, 24, 70, 70), np.int32)
    for j, entry in enumerate(entries):
        for i, m in enumerate(basis):
            for c, ell, t in entry:
                v = normal[shift(m, t)]
                assert ell+len(v) <= 24
                M[j, ell:ell+len(v), i] += c*v
    M %= 5
    one = np.zeros((1, 70), np.int32)
    one[0, 0] = 1
    powers = {(0, 0, 0): one}
    for n in range(1, 33):
        for i in range(n//2+1):
            for j in range((n-2*i)//8+1):
                k, rem = divmod(n-2*i-8*j, 9)
                if rem:
                    continue
                u = i, j, k
                idx = max(l for l in range(3) if u[l])
                parent = powers[tuple(x-(l == idx) for l, x in enumerate(u))]
                row = np.zeros((n+25, 70), np.int32)
                for r in range(24):
                    row[r:r+len(parent)] += parent @ M[idx, r]
                assert not (row[n+1:] % 5).any()
                powers[u] = row[:n+1] % 5
    assert len(powers) == 84
    out = np.zeros((84, 33, 70), np.uint8)
    for i, p in enumerate(powers.values()):
        out[i, :len(p)] = p
    return out


if __name__ == "__main__":
    forms = equations()
    data = multiply(forms)
    shared = comparisons(forms)
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"module"
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
        subprocess.run([str(exe)], input=data.tobytes()+shared.tobytes(), check=True)
