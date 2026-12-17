"""Coefficient functionals on the secant surface and a moving double cover.

Python 3.10+, python-flint, SymPy, NumPy, PyYAML and a C++17 compiler.
Prepared with OpenAI Codex assistance.
"""

from math import comb
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import nmod_mat
import sympy as sp

from cyclic_prym_wave_secants import labels, open_conditions, pairs
from cyclic_prym_wave_targets import polynomial


def nine(p):
    axes = U, V, T, X, Y, W = sp.symbols("u0 v0 T x0 y0 w0")
    f = sum(sp.Rational(q, 7)*sp.prod(t**j for t, j in zip(axes, e))
            for e, q in polynomial.items())
    l = U**3+Y*(U*W+V*X)
    g = sp.Poly(sp.cancel(T*(U*f.diff(U)-T*f.diff(T)+6*(T**6-l**2))/Y), *axes)
    assert len(g.terms()) == 9 and set(g.monoms()) <= set(labels)
    terms = [g.coeff_monomial(e) for e in labels]
    return [int(c.p)*pow(int(c.q), -1, p) % p for c in terms]


def check(p, sample, order, n, expected):
    key, velocities = next((k, r) for k, r in pairs(p, *sample[:2])
                           if k[1:7] == sample)
    open_conditions(key)
    data = "".join(" ".join(map(str, row))+"\n" for row in labels+[sample])
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"periods"
        run(["c++", "-std=c++17", "-O3", f"-DPC={p}",
             str(Path(__file__).with_suffix(".cpp")), "-o", str(exe)], check=True)
        raw = run([str(exe), str(order)], input=data, text=True,
                  stdout=-1, check=True).stdout
    rows = [list(map(int, line.split())) for line in raw.splitlines()]
    target = rows.pop(0)
    assert [r[0] for r in rows] == velocities
    entries = [r[1:] for r in rows]
    M = nmod_mat(entries, p)
    assert M.nrows() == 26 and M.ncols() == 1+order//3
    assert (nmod_mat([nine(p)], p)*M).tolist()[0] == target
    square = nmod_mat([r[:n] for r in entries[:n]], p)
    assert int(square.det()) == expected
    print(p, "central motion, parameter substitution and N9 through", order,
          "minor", n, expected, flush=True)
    if p == 13:
        weights = square.inv().tolist()[0]
        result = (nmod_mat([weights], p)*M).tolist()[0]
        assert result == [1]+[0]*26+[12, 2, 2, 2]
        assert nmod_mat([r[1:] for r in entries], p).rank() == 26
        print("Weights", *weights)
        print("Nonzero moments", [(3*i, int(c)) for i, c in enumerate(result) if c])


def model(p):
    for power in range(1, 4):
        m = p**power

        def coeff(i):
            if i % 3:
                return 0
            n = i//3
            return pow(-4, -n, m)*comb(2*n, n) % m

        c = coeff(m-1)
        assert c % p
        for j in range(1, 2*p+1):
            r = 2*comb(m-1+j, j)*coeff(m-1+j)*c
            assert j*r % m == 0
        print("Moving double cover", p, power, "initial mod p", 2*c*c % p)


if __name__ == "__main__":
    assert len(labels) == 26 and labels == sorted(labels)
    for prime in (13, 19):
        model(prime)
    check(13, (1, 9, 5, 6, 6, 9), 90, 26, 3)
    check(19, (1, 15, 7, 10, 9, 8), 24, 9, 14)
