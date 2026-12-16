"""Eliminate the two sheets over the algebraic closure in characteristic five.

Run from a checkout with g++, NumPy and SymPy. The two C++ calculations
return coefficients, not decisions about roots. All gcds are checked here.
See cyclic-elliptic-triple-projection.md.
"""
import io
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_finite import eliminate

os.environ.setdefault("OMP_NUM_THREADS", "6")


def usual():
    equations, v, B = eliminate(True, export=True)
    records = []
    for j, eq in enumerate(equations):
        # Undo these factors for the last two row comparisons.
        k = [4, 3, 2, 2, 1, 0][j]
        eq = eq.compose(B, v-v**2).exquo(v**8*(v-2)**k)
        data = []
        for (z, V, d, b, f, L, a, u), c in eq.items():
            assert not z and not u
            gap = 4+j-f-2*d-3*b-L-2*a
            assert gap >= 0
            if j < 4:
                assert V <= [2, 3, 4, 4][j]+2*gap
            data.append((int(c) % 5, V, L, a, f, d, b))
        records.append(data)
    return records


def exceptional(v):
    # No V or V-2 factors are stripped. At V=4 multiply P by S^6.
    if v == 4:
        forms, V, B = eliminate(True, export=True)
        return [[(int(k)*3**p % 5, t, L, a, f, D, b)
                 for (z, t, D, b, f, L, a, p), k in form.items()] for form in forms]
    assert v == 2
    R, Z, D, b, f, L, a, g, c = ring("Z,D,b,f,L,a,g,c", sp.GF(5))
    W = 3*(-2*L*v**2+2*3*v)
    M = 3*Z+W
    Q = Z**2+D
    U = Z**3+f*Z**2+g*Z+c
    T = U+L*Z**2+a*Z+b
    P = 2*v**2*Q*(U**3+3*T**3)+2*v*U*Q**3*(Q+M)-2*(Q**5*M+M**5*(Q+M))
    assert not P.coeff_wrt(Z, 10)
    for i, var, slope in [(9, D, 3), (8, b, 2)]:
        t = P.coeff_wrt(Z, i)
        assert t.diff(var) == R(slope)
        P = P.compose(var, var-pow(slope, -1, 5)*t)
    assert not P.coeff_wrt(Z, 8) and not P.coeff_wrt(Z, 9)
    forms = [P.coeff_wrt(Z, i) for i in range(7, 1, -1)]
    forms[-1] -= f*forms[-2]
    assert all(not t.degree(D) and not t.degree(b) for t in forms)
    return [[(int(k) % 5, 0, l, r, x, y, z)
             for (_, _, _, x, l, r, y, z), k in form.items()] for form in forms]


def text_input(forms):
    out = io.StringIO()
    for p in forms:
        print(len(p), file=out)
        for t in p:
            print(*t, file=out)
    return out.getvalue()


def compile_cpp(folder, name, *flags):
    src = Path(__file__).with_name("cyclic_elliptic_triple_"+name+".cpp")
    binary = Path(folder)/name
    subprocess.run(["g++", "-O3", "-std=c++17", "-fopenmp", *flags,
                    str(src), "-o", str(binary)], check=True)
    return str(binary)


def call(exe, args, data):
    return subprocess.run([exe, *args], input=data, stdout=subprocess.PIPE,
                          check=True, text=True).stdout


def matrices(exe, data, fixed, spec, adapt=False):
    result = call(exe, ["adapt" if adapt else "slice", str(spec)], data)
    rows = np.loadtxt(io.StringIO(result), dtype=int)
    values = []
    for k, count in enumerate([71] if fixed else [71, 67, 71, 72]):
        x, a, c = rows[rows[:, 0] == k, 1:].T
        tab = np.zeros((count, x.max()+1), int)
        tab[a, x] = c
        values.append(tab)
    return values


def field():
    # GF(625) with t^4=2. The same table also works for prime-field data.
    d = np.arange(625)[:, None]//(5**np.arange(4)) % 5
    plus = np.zeros((625, 625), int)
    times = np.zeros_like(plus)
    for i, x in enumerate(d.T):
        plus += 5**i*((x[:, None]+x) % 5)
        m = sum((2 if j > i else 1)*d[:, j, None]*d[:, (i-j) % 4]
                for j in range(4))
        times += 5**i*(m % 5)
    inverse = (times == 1).argmax(axis=1)
    assert inverse[1:].all()
    return plus, times, times[4], inverse


ADD, MUL, NEG, INV = field()


def trim(f):
    ids = f.nonzero()[0]
    return f[:ids[-1]+1] if ids.size else f[:0]


def gcd(p, q):
    x, y = trim(p).copy(), trim(q).copy()
    while len(y):
        if len(y) > len(x):
            x, y = y, x
            continue
        z = MUL[x[-1], NEG[INV[y[-1]]]]
        x[-len(y):] = ADD[x[-len(y):], MUL[z, y]]
        assert not x[-1]
        x = x[:-1]
        while len(x) and not x[-1]:
            x = x[:-1]
    return MUL[x, INV[x[-1]]] if len(x) else x


def divide(rows, divisor):
    # Exact division over F_5. Column indices are increasing powers.
    m = rows.shape[1]+1-len(divisor)
    assert m > 0 and divisor[-1] == 1 and divisor.max() < 5 and rows.max() < 5
    w = rows.copy()
    out = np.zeros((len(w), m), int)
    for j in reversed(range(m)):
        out[:, j] = w[:, j+len(divisor)-1] % 5
        w[:, j:j+len(divisor)] -= out[:, j, None]*divisor
    assert not (w % 5).any()
    return out


def compare(exe, mode, matrices):
    data = io.StringIO()
    for q in matrices:
        print(*q.shape, file=data)
        np.savetxt(data, q, fmt="%d")
    result = call(exe, [mode], data.getvalue())
    coeffs = np.loadtxt(io.StringIO(result), dtype=int)
    out = np.zeros((1 if mode == "lambda" else 3, 48828), dtype=int)
    out[coeffs[:, 0], coeffs[:, 1]] = coeffs[:, 2]
    return [trim(row) for row in out]


def no_common(exe, mode, matrices, degrees):
    assert matrices[0][70, 0] and matrices[4][70, 0]
    R, S, T = compare(exe, mode, matrices)
    assert [len(p)-1 for p in (R, S, T)] == degrees
    assert np.array_equal(gcd(R, S), [1])
    print(mode, "determinant degrees", degrees, "first two coprime", flush=True)


def edges(pair):
    # Vertices (a-exponent, lambda-exponent).
    vertices = [(0, 107), (12, 101), (27, 86), (70, 0)]
    for H in pair:
        assert all(H[i, j] for i, j in vertices)
    for (i, j), (r, s) in zip(vertices, vertices[1:]):
        m = np.gcd(r-i, j-s)
        x, y = (r-i)//m, (s-j)//m
        p, q = [np.array([H[i+t*x, j+t*y] for t in range(m+1)]) for H in pair]
        assert np.array_equal(gcd(p, q), [1])
    print("No common roots on the three outer edges.", flush=True)


def monomials(n):
    return [(w-2*d-3*b, d, b) for w in range(n+1) for d in range(w//2+1)
            for b in range((w-2*d)//3+1)]


def full_rank(forms, y, lam):
    # Specialize at a=0, s a root of y. Restrict scalars to F_5.
    k = len(y)-1
    X = np.eye(k, k, -1, dtype=int)
    X[:, -1] = -np.array(y[:-1])
    I = np.eye(k, dtype=int)
    V = (3*I+X) % 5
    powers = [I]
    for _ in range(20):
        powers.append(powers[-1] @ V % 5)
    columns = monomials(16)
    index = {m: i for i, m in enumerate(columns)}
    rows = []
    for j, terms in enumerate(forms[:4]):
        values = {}
        for c, v, l, a, f, d, b in terms:
            if not a:
                m = (f, d, b)
                values[m] = (values.get(m, 0)+(c*lam**l % 5)*powers[v]) % 5
        for t in monomials(16-4-j):
            row = np.zeros((k, k*len(columns)), np.uint8)
            for m, u in values.items():
                col = k*index[tuple(a+b for a, b in zip(t, m))]
                row[:, col:col+k] = u.T
            rows.append(row)
    mat = np.vstack(rows)[:, ::-1].copy()
    assert mat.shape == (305*k, 204*k)
    for i in range(mat.shape[1]):
        idx = np.flatnonzero(mat[i:, i])
        assert idx.size
        mat[[i, idx[0]+i]] = mat[[idx[0]+i, i]]
        mat[i, i:] = (mat[i, i:]*pow(int(mat[i, i]), -1, 5)) % 5
        ix = idx[1:]+i
        mat[ix, i:] = (mat[ix, i:]+(5-mat[ix, i, None])*mat[i, i:]) % 5


def product(factors):
    q = np.array([1])
    for f, n in factors:
        for _ in range(n):
            q = np.convolve(q, f) % 5
    return q


def fixed_lambda(exe, outer, forms, data):
    exceptional = [([-2, 0, 1], 2), ([-2, 2, 1], 2), ([2, 1, 1], 4),
                   ([-1, -2, 1], 4), ([2, 2, 1, 0, 1], 1), ([2, 0, 2, 0, 1, -2, 1], 2)]
    linear = [([2, 1], 10), ([0, 1], 44), ([-2, 1], 119), ([1, 1], 257)]
    content = product(linear+exceptional)
    assert len(content) == 471
    results = []
    for lam in (1, 2):
        H, = matrices(exe, data, True, lam)
        for y, _ in exceptional:
            full_rank(forms, y, lam)
        primitive = divide(H, content)
        assert primitive.shape == (71, 351)
        assert all(j+4*i <= 350 for i, j in zip(*primitive.nonzero()))
        if lam == 1:
            L = trim(H[-1])
            conjugate = L.copy()
            conjugate[1::2] = -conjugate[1::2] % 5
            expected = product([([2, 1], 10), ([-2, 1], 10), ([0, 1], 44),
                                ([-2, 0, 1], 2)])
            assert np.array_equal(gcd(L, conjugate), expected)
        r, = compare(outer, "lambda", [primitive])
        assert len(r) == 29331 and not r[1::2].any()
        results.append(r[::2])
    expected = product([([0, 1], 35), ([-2, 1], 1), ([-4, 1], 792)])
    assert np.array_equal(gcd(*results), expected)
    print("Both fixed-lambda resultants have degree 14665 in h. Gcd h^35 (h-2) (h-4)^792.")


def main():
    t = sp.Symbol("t")
    for g in (t**4-2, t**5-t+1, t**8-2):
        assert sp.Poly(g, t, modulus=5).is_irreducible
    forms = usual()
    data = text_input(forms)
    with TemporaryDirectory() as folder:
        outer = compile_cpp(folder, "compare")
        grid = compile_cpp(folder, "matrix", "-DDIM=4")
        pair = [matrices(grid, data, False, v) for v in (8, 23)]
        edges([p[0] for p in pair])
        no_common(outer, "test", pair[0]+pair[1], [8999, 9002, 9003])
        pair = [matrices(grid, data, False, v, True) for v in (28, 103)]
        no_common(outer, "h2", pair[0]+pair[1], [8984, 8984, 8988])
        pair = [matrices(grid, text_input(exceptional(v)), False, v, True) for v in (4, 2)]
        no_common(outer, "h1", pair[0]+pair[1], [8999, 9002, 9002])
        print(call(grid, ["support", "0"], data), end="", flush=True)
        grid = compile_cpp(folder, "matrix", "-DDIM=5")
        fixed_lambda(grid, outer, forms, data)


if __name__ == "__main__":
    main()
