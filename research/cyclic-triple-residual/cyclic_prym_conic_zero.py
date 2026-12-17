"""The conic U/y^2=0. Use Python 3.10+, SymPy and python-flint.

Prepared with OpenAI Codex assistance.
"""

import sympy as sp

from cyclic_prym_plane_covers import Z, a, data, k, plane, point, v, x, y

t = sp.Symbol("t")


def restriction():
    b, c, d, _, _ = data(Z, a)
    A = (k*t+b)/Z**2
    B = 3*(k+2*c*t)/Z
    U, W = plane()
    xyz = {x: t*B, v: -A**2, y: B}
    assert sp.cancel(U.subs(xyz)) == 0
    form = 27*((t*B)**6+A**12+B**6+d*t**2*A**4*B**4)-(A*B**2)**3
    assert sp.cancel(W.subs(xyz)-form) == 0
    return form


def check(form, modulus):
    def poly(g):
        f = sp.Poly(g.subs(point), t, domain=sp.QQ)
        if not modulus:
            return f
        den, f = f.clear_denoms(convert=True)
        return f.set_modulus(modulus).mul_ground(pow(int(den), -1, modulus))

    W, Wt, WZ, Wa = map(poly, (form, form.diff(t), form.diff(Z), form.diff(a)))
    assert W.degree() == 12 and W.gcd(Wt).degree() == 0
    rows = []
    for f, count in ((Wt, 5), (WZ, 3), (Wa, 3)):
        for i in range(count):
            r = (f*poly(t**i)).rem(W)
            rows.append([int(r.nth(j)) if modulus else r.nth(j) for j in range(12)])
    if modulus:
        from flint import nmod_mat
        M = nmod_mat(rows, modulus)
    else:
        M = sp.Matrix(rows)
    assert M.rank() == 11
    print("Characteristic", modulus, "degree 12, squarefree, root motion rank 11")


if __name__ == "__main__":
    form = restriction()
    check(form, 1009)
    check(form, 0)
