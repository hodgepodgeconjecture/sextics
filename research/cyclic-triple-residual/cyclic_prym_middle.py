"""Check the middle divided Frobenius at 37 for the fixed cyclic sextic.

Requires Python 3.10+, NumPy, SymPy, PyYAML, python-flint 0.9.0 and C++17.
Prepared with OpenAI Codex assistance.
"""
from hashlib import sha256
from pathlib import Path
import subprocess
import tempfile

from flint import fmpz_poly, nmod_mat, nmod_poly
import numpy as np
import sympy as sy
import yaml

from cyclic_prym_frobenius import vectors


P = 37
HERE = Path(__file__).resolve().parent
MIXED = ((3, 1, 0, 1, 1, 0), (3, 0, 3, 0, 0, 0),
         (2, 0, 0, 1, 1, 2), (1, 1, 0, 0, 3, 1),
         (1, 0, 3, 0, 1, 1), (0, 1, 3, 1, 1, 0))
TERMS = {m: 5 for m in MIXED}
TERMS.update({tuple(6*(i == j) for i in range(6)): 7 for j in range(6)})


def record():
    raw = Path("data/cyclic-triple-residual/instance.rec").read_bytes()
    assert sha256(raw).hexdigest() == "79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d"
    obj = yaml.safe_load(raw)
    variables = sy.symbols("X0 X1 X2 Y0 Y1 Y2")
    assert sy.Poly(7*sy.sympify(obj["F"]), *variables).as_dict() == TERMS


def labels(q, h):
    return [m for m in vectors(6, 6*q) if (m[0]+2*m[5]) % 3 == 0
            and m[2] % 3 == h and sum(m[3:]) % 2 == 1]


def modmat(M):
    return nmod_mat(M.tolist(), P)


def annihilator(q, lab):
    index = {m: i for i, m in enumerate(lab)}
    rows = []
    for j in range(6):
        for a in vectors(6, 6*q-5):
            row = {}
            for m, c in TERMS.items():
                if m[j]:
                    b = tuple(m[i]+a[i]-(i == j) for i in range(6))
                    if b not in index:
                        assert not row
                        break
                    row[index[b]] = c*m[j]
            else:
                v = np.zeros(len(lab), dtype=np.int64)
                for i, c in row.items():
                    v[i] = c
                rows.append(v)
    G = np.array(rows)
    H, r = modmat(G).rref()
    A = np.array(H.tolist(), dtype=np.int64)[:r]
    piv = [i.nonzero()[0][0] for i in A]
    free = [j for j in range(len(lab)) if j not in piv]
    N = np.zeros((len(free), len(lab)), dtype=np.int64)
    N[:, free] = np.eye(len(free), dtype=np.int64)
    N[:, piv] = -A[:, free].T % P
    assert not (N@G.T % P).any()
    return N, free


def degrees(f):
    return sorted(g.degree() for g, n in f.factor()[1] for _ in range(n))


def block(exe, h, inspect=None):
    lab1, lab2 = labels(1, h), labels(2, h)
    N1, f1 = annihilator(1, lab1)
    N2, f2 = annihilator(2, lab2)
    assert (len(lab1), len(lab2)) == [(45, 484), (28, 355)][h]
    assert (len(f1), len(f2)) == [(41, 119), (26, 119)][h]
    M = np.array([[TERMS.get(tuple(a[i]-b[i] for i in range(6)), 0)
                   for b in lab1] for a in lab2], dtype=np.int64)
    assert not (N2@M % P).any()

    # All array operations are integral. The matrices have at most 484 columns,
    # the initial entries are bounded by P**3 and all products fit in int64.
    vals = subprocess.check_output([exe, str(P), str(h)])
    C = np.fromstring(vals, dtype=np.int64, sep=" ").reshape(len(lab1)+len(lab2), len(lab2))
    assert np.all((C >= 0) & (C < P**3))
    S, T = C[:len(lab1)], C[len(lab1):]
    assert not (S % P).any()
    assert not ((T-2*M@S) % P**2).any()
    F = -S//P % P
    G = (T-2*M@S)//P**2 % P
    U, V = N1@F % P, N2@G % P
    A, B = (U@M % P)[:, f1], (V@M % P)[:, f1]
    assert not ((A@N1-U@M) % P).any()
    assert not ((B@N1-V@M) % P).any()
    first = modmat(A).charpoly()
    assert first[0] == [11, 1][h]
    assert degrees(first) == [[3, 7, 8, 23], [10, 16]][h]

    inverse = np.array(modmat(A).inv().tolist(), dtype=np.int64)
    W = (V-(B@inverse % P)@U) % P
    D = W[:, f2]
    assert not ((D@N2-W) % P).any()
    # A row subspace killed by B and closed under D must be zero.
    columns = B
    ranks = []
    expected = [[41, 82, 119], [26, 52, 78, 104, 119]][h]
    for step in range(len(expected)):
        if step:
            columns = np.column_stack((B, D@columns % P))
        ranks.append(modmat(columns).rank())
    assert ranks == expected
    print("sector", h, "middle to first ranks", ranks)
    middle = modmat(D).charpoly()
    assert middle[0] == 1 and middle[118] == [32, 31][h]
    assert degrees(middle) == [1, 1, 2, 4, 5, 8, 41, 57]
    print("sector", h, "first", degrees(first), "middle", degrees(middle))
    if inspect is not None:
        inspect(h, C, A, B, D)
    return middle


def replay(inspect=None):
    record()
    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory)/"middle"
        subprocess.run(["c++", "-std=c++17", "-O3", HERE/"cyclic_prym_middle.cpp",
                        "-o", exe], check=True)
        A, B = block(exe, 0, inspect), block(exe, 1, inspect)
    assert A == B.reverse()
    product = A*B
    for n in range(1, 1429):
        cyclo = fmpz_poly.cyclotomic(n)
        if cyclo.degree() <= 238:
            reduction = nmod_poly([int(c) for c in cyclo.coeffs()], P)
            assert product % reduction
    print("reciprocal middle blocks, no cyclotomic divisor of degree at most 238")


if __name__ == "__main__":
    replay()
