"""All branch values in cyclic-elliptic-triple-values.md, over F_5."""
import io
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import sympy as sp
from sympy.polys.rings import ring


R, y, t, b, c, f, r, d, s, m, g, h, i, j, p, w = ring(
    "y,t,b,c,f,r,d,s,m,g,h,i,j,p,w", sp.GF(5))


def problem(special, chart):
    # chart = 0,1,2 respectively normalizes (r,f) to (0,0),(0,1),(1,f).
    r0, f0 = (1, f) if chart == 2 else (0, chart)
    U = y**6+f0*y**4+g*y**3+h*y**2+i*y+j
    Q = y**4+r0*y**3+d*y**2+s*y+m
    L = b*y+c
    if special:  # V=2
        alpha, gamma = 4, 2
        solve = (p, w, s, m, b, c)
        cols = [j, i, h, g, d]
        values = [[0]*5, [3, 0, 2, 0, 4], [4, 2, 4, 1, 2, 4]][chart]
        powers = [[3, 3, 5, 6, 9], [5, 5, 5, 5, 9], [9, 5, 10, 9, 10, 10]][chart]
    else:  # divide R by V(1+2V), put t=V/(1+2V)
        alpha, gamma = t, 1-2*t
        solve = (p, w, g, h, i, j)
        cols = [c, b, m, s, d]
        values = [[None, 0, 0, 0, 0], [None, 0, 4, 0, 4], [0, 0, 3, 0, 2, 4]][chart]
        powers = [[0, 4, 5, 6, 9], [0, 3, 9, 5, 9], [3, 3, 10, 10, 10, 10]][chart]

    M = (gamma-alpha)*y**2+p*y+w
    F = alpha*(U**3+3*(U+L)**3)+gamma*U*Q**3-Q**4*M
    assert not F.coeff_wrt(y, 18)
    rows = [F.coeff_wrt(y, k) for k in range(17, 0, -1)]
    pivots = {}
    for x in solve:
        A = rows.pop(0)
        slope = A.diff(x)
        assert A.degree(x) == 1 and slope in (R.one, -R.one)
        value = x-A*slope
        pivots[x] = value
        rows = [G.compose(x, value) for G in rows]
    rows[-1] += r0*rows[-2]
    rows = rows[:-2]+[rows[-1]]
    if not special:
        rows = [G.exquo(t) for G in rows]
    weights = [6, 5, 4, 3, 2]
    if chart == 2:
        cols.append(f)
        weights.append(2)
    assert len(cols) == len(values) == len(powers)
    want = [(k, v, power) for k, (v, power) in enumerate(zip(values, powers))
            if v is not None]

    def evaluate(A):
        for x, value in pivots.items():
            A = A.compose(x, value)
        for x, value in zip(cols, values):
            if value is not None:
                A = A.compose(x, R(value))
        return A

    if chart == 2:
        D = (y-2)*(y+1)
        assert evaluate(U) == (y-2)**2*(y+1)**4
        assert evaluate(Q) == (y-2)*(y+1)**3
        assert evaluate(M) == gamma*D-alpha*(y-2)**2
        assert not evaluate(L) and not evaluate(F)
    else:
        X = y**2+2*chart
        B = R.zero if special else c
        assert evaluate(Q) == X**2 and evaluate(M) == (gamma-alpha)*X
        assert evaluate(L) == B
        assert evaluate(U) == X**3+alpha*B
        # In F_5, t=V/(1+2V)=2V/(2-V).
        if special:
            assert not evaluate(F)
        else:
            assert evaluate(F).coeff_wrt(y, 6) == t*(3*t**2+9*(t+1)**2)*c**2

    if not special:
        cols.append(t)
        weights.append(1)
    out = io.StringIO()
    print(len(cols), len(rows), file=out)
    print(*weights, file=out)
    ids = [R.gens.index(x) for x in cols]
    for G in rows:
        print(len(G), file=out)
        for z, k in G.items():
            assert sum(z) == sum(z[a] for a in ids)
            print(int(k) % 5, *(z[a] for a in ids), file=out)
    print(len(want), file=out)
    for triplet in want:
        print(*triplet, file=out)
    return out.getvalue()


def primitive():
    X, V, B, W, G, C, A, D, v = sp.symbols("X V B W G C A D v")
    U = X**3+G*X+C
    Q = X**2+A*X+D
    P = sp.expand(v**2*Q*(U**3+3*(U+B)**3)+v*U*Q**4-Q**5*((V-V**2)*X+W))
    base = {W: 0, G: 0, C: (2*V-1)*B, A: 0, D: 0, v: V}

    def mod(H):
        return sp.Poly(sp.rem(sp.expand(H), V**2+V+1, V), X, B, V, modulus=5).as_expr()

    assert not mod(P.subs(base)-2*V*B**3*X**2)
    assert not mod((2*V-1)*(1+2*V)-V)
    rows = sp.Matrix([P.coeff(X, k) for k in range(10, 4, -1)])
    jac = rows.jacobian(list(base)).subs(base).applyfunc(mod)
    assert not mod(jac.det()-(V+2)*B**4)
    T = V/(1+2*V)
    E = 3*T**2+9*(T+1)**2
    assert sp.Poly(sp.cancel((1+2*V)**2*E)-4*(V**2+V+1), V, modulus=5).is_zero
    print("Primitive cubic and six derivatives verified.", flush=True)


if __name__ == "__main__":
    primitive()
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"values"
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(["g++", "-O3", "-std=c++17", "-march=native",
                        str(src), "-o", str(exe)], check=True)
        for special in [False, True]:
            for chart in range(3):
                print("V=2" if special else "t variable", "chart", chart, flush=True)
                subprocess.run([str(exe)], text=True, input=problem(special, chart), check=True)
