"""Two weighted polynomial tests for cyclic-elliptic-triple-branch.md."""
import io
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import sympy as sp
from sympy.polys.rings import ring


R, y, c, b, a, m, s, d, r, f, g, h, i, j, p, w = ring(
    "y,c,b,a,m,s,d,r,f,g,h,i,j,p,w", sp.GF(5))
weights = (6, 5, 4, 4, 3, 2, 1, 2)
degrees = [7, 8, 9, 10, 11, 12, 13, 14, 15, 17]


def equations(full):
    # The full test uses lambda=1. The top equation has no lambda Q.
    U = y**6+f*y**4+g*y**3+h*y**2+i*y+j
    Q = y**4+r*y**3+d*y**2+s*y+m
    L = (Q if full else R.zero)+a*y**2+b*y+c
    M = 4*y**2+p*y+w
    P = 3**2*(U**3+3*(U+L)**3)+3*U*Q**3-Q**4*M
    if full:
        P = Q*P+3*U*Q**3*M-M**5*(Q+M)
    top = 22 if full else 18
    assert not P.coeff_wrt(y, top)
    rows = [P.coeff_wrt(y, top-k) for k in range(1, 18)]
    pivots = {}
    for x, slope in zip((p, w, g, h, i, j), (-1, -1, 1, 1, 1, 1)):
        F = rows.pop(0)
        assert F.diff(x) == R(slope)
        t = x-slope*F
        pivots[x] = t
        rows = [A.compose(x, t) for A in rows]
    if not full:
        rows[-1] += r*rows[-2]
    out = rows[:-2]+[rows[-1]]
    for A, degree in zip(out, degrees):
        for powers in A:
            assert not powers[0] and not any(powers[9:])
            delta = degree-sum(k*v for k, v in zip(powers[1:9], weights))
            assert delta >= 0 and delta % 2 == 0 and (full or delta == 0)
    return out, pivots, U, Q, M


def complete_top_test():
    rows, pivots, U, Q, M = equations(False)
    for R0 in (0, 1):
        # r=0, f=1 or r=1 after dilation. The C++ test kills c,b,a,s.
        params = [(x, 0) for x in (c, b, a, s)]+[(r, R0)]
        if not R0:
            params.append((f, 1))

        def sub(P):
            for x, v in params:
                P = P.compose(x, R(v))
            return P

        xs = [z.as_expr() for z in (d, m, f)][:2+R0]
        G = sp.groebner([sub(P).as_expr() for P in rows], *xs, modulus=5, order="grevlex")
        if R0:
            values, exps = [2, -2, -1], [4, 4, 3]
        else:
            values, exps = [-1, -1], [6, 6]
        for z, value, k in zip(xs, values, exps):
            assert not G.reduce((z-value)**k)[1]
        params.extend(zip((d, m, f), values))
        assert not any(sub(P) for P in rows)

        def evaluate(P):
            for x, v in pivots.items():
                P = P.compose(x, v)
            return sub(P)

        if R0:
            assert evaluate(U) == (y-2)**2*(y+1)**4
            assert evaluate(Q) == (y-2)*(y+1)**3
            assert evaluate(M) == -(y-2)*(y-1)
        else:
            assert evaluate(U) == (y**2+2)**3
            assert evaluate(Q) == (y**2+2)**2
    print("Both factorizations of the top system verified.", flush=True)


def encode(full):
    rows, *_ = equations(full)
    out = io.StringIO()
    print(int(full), file=out)
    for A in rows:
        print(len(A), file=out)
        for powers, value in A.items():
            print(int(value) % 5, *powers[1:9], file=out)
    return out.getvalue()


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"branch"
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(["g++", "-O3", "-std=c++17", "-march=native",
                        str(src), "-o", str(exe)], check=True)
        subprocess.run([str(exe)], text=True, input=encode(False), check=True)
        complete_top_test()
        subprocess.run([str(exe)], text=True, input=encode(True), check=True)
