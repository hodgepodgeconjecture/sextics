"""Replay the two split tests and the rectangular inert test.

Run from the repository root with Python 3.10+, SymPy, PyYAML and a C++17 compiler.
Option --cross-check compares all entries with a second multinomial method.
Prepared with OpenAI Codex assistance.
"""
import argparse
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import sympy as sy
import yaml


def vectors(n, r):
    if n == 1:
        yield (r,)
    else:
        for i in range(r+1):
            for a in vectors(n-1, r-i):
                yield (i,) + a


def gradient_minor(P):
    basis = list(vectors(5, 21))
    assert len(basis) == 12650
    lookup = {a: i for i, a in enumerate(basis)}
    for a in basis:
        # The last eligible variable specifies the row x^(a-5e_k) P_k.
        k = max(i for i in range(5) if a[i] >= 5)
        row = {}
        for e, c in P.items():
            if e[k]:
                b = tuple(x+y-6*(k == j) for j, (x, y) in enumerate(zip(a, e)))
                row[lookup[b]] = e[k]*int(c)
        yield row


def determinant(rows, p):
    basis = {}
    used = 0
    det = 1
    for row in rows:
        q = {j: a % p for j, a in row.items() if a % p}
        while q:
            k = min(q)
            z = q.pop(k)
            if k not in basis:
                # Signs count inversions of the pivot permutation.
                if (used >> k).bit_count() % 2:
                    det = -det
                det = det*z % p
                used |= 1 << k
                v = pow(z, -1, p)
                basis[k] = {j: a*v % p for j, a in q.items()}
                break
            for j, c in basis[k].items():
                a = (q.get(j, 0)-c*z) % p
                if a:
                    q[j] = a
                else:
                    q.pop(j, None)
        else:
            return 0
    assert len(basis) == 12650
    return det


def record():
    path = Path("data/cyclic-triple-residual/instance.rec")
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == "79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d"
    obj = yaml.safe_load(raw)
    variables = u, v, t, x, y, w = sy.symbols("X0 X1 X2 Y0 Y1 Y2")
    R = 7*sy.sympify(obj["F"])
    assert sy.sympify(obj["A"]) == u**3*x**3 and obj["q"] == 1
    U, T, V = u**3, t**3, v*x*y
    G = 7*(U**2+T**2)+5*(U*T+U*V+T*V)
    rest = 7*(v**6+x**6+y**6+w**6)+5*(u**2*x*y*w**2+u*v*y**3*w+u*t**3*y*w)
    assert sy.expand(R-G-rest) == 0
    # 7F = 7t^6 + Lt^3 + M. Verify smoothness on the two branches.
    spatial = u, v, x, y, w
    M = R.subs(t, 0)
    L = sy.expand(R).coeff(t, 3)
    assert sy.expand(7*t**6+t**3*L+M-R) == 0
    for P, expected in ((M, (5, 9, 62)), (28*M-L**2, (2, 6, 26))):
        rows = list(gradient_minor(sy.Poly(P, *spatial, domain=sy.ZZ).as_dict()))
        dets = tuple(determinant(rows, p) for p in (11, 37, 67))
        assert dets == expected
        print("Smoothness minor modulo 11, 37, 67", dets)
    return [sy.Poly(R.diff(a)*b, *variables).as_dict()
            for a, b in product(variables, repeat=2)]


def basis(rows, h, p, gradients):
    # Use all degree-six polynomial multiples by a single coordinate.
    labels = [tuple(i-1 for i in row) for row in rows]
    assert labels == sorted(set(labels))
    for m in labels:
        assert min(m) >= 0 and sum(m) == 6 and m[2] % 3 == h
        assert (m[0]+2*m[5]) % 3 == 0 and sum(m[3:]) % 2 == 1
    box = [i for i, m in enumerate(labels) if max(m) <= 4]
    other = [i for i, m in enumerate(labels) if max(m) > 4]
    assert (len(box), len(other)) == ((41, 4), (26, 2))[h]
    active = [W for W in gradients if set(W).intersection(labels)]
    assert len(active) == len(other) and all(set(W) <= set(labels) for W in active)
    C = sy.Matrix([[W.get(m, 0) for m in labels] for W in active])
    # N has basis rows in the annihilator and identity in the box columns.
    N = sy.zeros(len(box), len(labels))
    for i, j in enumerate(box):
        N[i, j] = 1
    tail = -(C[:, other].inv_mod(p)*C[:, box]).T % p
    for i, j in enumerate(other):
        N[:, j] = tail[:, i]
    assert (N*C.T) % p == sy.zeros(len(box), len(other))
    return N, box


def block(exe, p, h, gradients, cross_check):
    k = (h+1)*p % 3-1
    n, m = (45, 28)[h], (45, 28)[k]
    data = subprocess.check_output([exe, str(p), str(h)], text=True)
    if cross_check:
        audit = subprocess.check_output([exe, str(p), str(h), "direct"], text=True)
        assert audit.split() == data.split()
        print("All entries agree, prime", p, "sector", h)
    rows = [tuple(map(int, row.split())) for row in data.splitlines()]
    assert len(rows) == n+m+n
    N, _ = basis(rows[:n], h, p, gradients)
    target, box = basis(rows[n:n+m], k, p, gradients)
    ambient = sy.Matrix(rows[n+m:])
    assert ambient.shape == (n, m)
    image = N*ambient % p
    result = image[:, box]
    assert result*target % p == image
    return result


def factor_degrees(matrix, p):
    z = sy.Symbol("z")
    Z = sy.Poly(z, z, modulus=p)
    P = sy.Poly(matrix.charpoly(z).as_expr(), z, modulus=p)
    assert P.eval(0) and sy.gcd(P, P.diff()).degree() == 0
    # gcd(P,z^(p^j)-z) contains precisely the factors of degree dividing j.
    degrees = []
    c = Z
    for j in range(1, P.degree()+1):
        b, q = c, p
        c = sy.Poly(1, z, modulus=p)
        while q:
            if q % 2:
                c = c*b % P
            b = b*b % P
            q //= 2
        n = sy.gcd(P, c-Z).degree()-sum(d for d in degrees if j % d == 0)
        assert n >= 0 and n % j == 0
        degrees.extend([j]*(n//j))
        if sum(degrees) == P.degree():
            break
    assert sum(degrees) == P.degree()
    return degrees


def check(exe, cross_check):
    gradients = record()
    sums = set(range(42))
    for p, expected in ((37, [3, 7, 8, 23]), (67, [2, 39])):
        M = block(exe, p, 0, gradients, cross_check)
        assert M.shape == (41, 41)
        degrees = factor_degrees(M, p)
        assert degrees == expected
        subsums = {0}
        for d in degrees:
            subsums |= {x+d for x in subsums}
        sums &= subsums
        print("Split prime", p, "degrees", degrees)
    assert sums == {0, 41}
    print("Common subset sums", sorted(sums))
    A = block(exe, 11, 1, gradients, cross_check)
    B = block(exe, 11, 0, gradients, cross_check)
    assert A.shape == (26, 41) and B.shape == (41, 26)
    M = A*B % 11
    assert M.det() % 11 == 6 and M.trace() % 11 == 1
    z = sy.Symbol("z")
    assert sy.Poly((B*A % 11).charpoly(z).as_expr()-z**15*M.charpoly(z).as_expr(),
                   z, modulus=11).is_zero
    print("Inert prime 11, composite on 26 has determinant 6 and trace 1")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cross-check", action="store_true")
    source = Path(__file__).with_suffix(".cpp")
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp)/"matrix"
        subprocess.run(["c++", "-std=c++17", "-O3", str(source), "-o", str(binary)],
                       check=True)
        check(binary, parser.parse_args().cross_check)
