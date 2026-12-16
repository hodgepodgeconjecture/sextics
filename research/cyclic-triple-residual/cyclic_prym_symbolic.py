"""Exact matrix checks for symbolic-square interpolation.

Run with Python 3.10 or later and SymPy. Prepared with OpenAI Codex assistance.
"""

import sympy as sp


def check(m):
    # A two-parameter matrix with two rank losses at s=u=0. Let f select
    # coordinate 0. Use the middle coordinates for the original columns.
    s, u, t = sp.symbols("s u t")
    e = [sp.eye(m)[:, j] for j in range(m)]
    middle = range(1, m - 1)
    f = e[0].T
    alpha = sp.Matrix.hstack(*((s * e[i] + u * e[-1] if i == 1 else e[i]) for i in middle))
    d = s ** 2 + u ** 2
    q = s * e[-1].T - u * e[1].T + (s + 3) * f
    gamma = [s * (i + 2) if i == 1 else i + 2 for i in middle]
    eta = sp.Matrix([i + 2 for i in middle])
    last = s * e[-1] - u * e[1]
    k = last * f - e[0] * last.T
    for i, c in zip(middle, gamma):
        k += c * (e[i] * e[-1].T - e[-1] * e[i].T)
    assert k.T == -k
    cofactor = sp.Matrix.vstack(
        *((s * e[i].T + u * e[-1].T if i == 1 else d * e[i].T) for i in middle)
    ) + s * eta * f
    ident = sp.eye(m)
    assert (alpha * cofactor + (k * f.T) * q - d * ident - k * q.T * f).expand().is_zero_matrix

    # A change of the fifth (in general last) column and cofactor extension.
    a = sp.Matrix(m - 2, m, lambda i, j: (i + 2) ** (j + 1) % 13 - 4)
    ell = k + alpha * a
    beta = ell * f.T
    ext = (cofactor - (a * f.T) * q + (a * q.T) * f).expand()
    z = ell * q.T
    assert (alpha * ext + beta * q - d * ident - z * f).expand().is_zero_matrix
    assert (ext * alpha - d * sp.eye(m - 2)).expand().is_zero_matrix
    assert (ext * beta).expand().is_zero_matrix
    assert sp.expand((q * beta)[0] - d) == 0
    assert ext.subs({s: 0, u: 0}).is_zero_matrix
    assert (ell + ell.T - alpha * a - a.T * alpha.T).expand().is_zero_matrix

    # Check T_v on basis inputs, lifting the entries through the ideal (s,u).
    for v in e:
        target = ext * v
        coeff_s = (target.subs(u, 0) / s).applyfunc(sp.cancel)
        coeff_u = ((target - target.subs(u, 0)) / u).applyfunc(sp.cancel)
        assert all(w.is_polynomial(s, u) for w in coeff_s.col_join(coeff_u))
        lifts = e[-1] * coeff_s.T - e[1] * coeff_u.T
        assert (q * lifts - (ext * v).T).expand().is_zero_matrix
        tv = (alpha * lifts.T - v * beta.T + beta * v.T - (f * v)[0] * ell).expand()
        assert (tv * f.T).is_zero_matrix
        assert (tv * q.T).expand().is_zero_matrix
        assert tv[:, 1].subs(s, 0).is_zero_matrix
        assert (s * tv[:, -1] - u * tv[:, 1]).expand().is_zero_matrix

    # Lift off t=0 with no tangency condition on the original columns.
    # The last column satisfies f beta'=0 identically. Here F=t locally.
    g = sp.Matrix([[2 * i + 1 for i in middle]])
    lifted = alpha + t * e[0] * g
    last = k * f.T
    p = sp.Matrix([[sp.Matrix.hstack(v, lifted, last).det() for v in e]])
    normal = 5 + 3 * s
    ambient = d + t * normal
    row = ((p - ambient * f) / t).applyfunc(sp.cancel)
    corr = (row + g * cofactor).expand()
    assert all(w.is_polynomial(s, u) for w in corr)
    assert corr[:, 1:].is_zero_matrix
    assert corr[0].subs({s: 0, u: 0}) == -normal.subs(s, 0)
    print("m", m, "cofactor adjustment, row identities, normal coefficient", -corr[0].subs({s: 0, u: 0}))


if __name__ == "__main__":
    for size in (3, 5, 6, 7):
        check(size)
