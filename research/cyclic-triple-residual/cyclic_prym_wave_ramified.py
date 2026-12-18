"""Moving levels at the two vertical twist divisors.

Python 3.10+, python-flint 0.9, NumPy, SymPy. Prepared with OpenAI Codex assistance.
"""

import numpy as np
from sympy import Rational
from cyclic_prym_wave_nodal import X, arr, critical, mat, quotient, uni
from cyclic_prym_wave_series import level_free, plane
from cyclic_prym_wave_transport import fixed, u, x, p


def check(a, det, expected):
    (I, Iz, Ia), (J, Jz, Ja), (Q, _, _) = fixed(8, a)
    assert Q == 0
    common = I.resultant(J, 1)
    assert uni(common).degree() == 12 and common.gcd(common.derivative(2)) == 1
    assert I.gcd(J) == 1 and I[0, 1, 0] != 0

    # Twice the symmetric matrix of the homogenized quadratic in u,x,1.
    def quad(i, j):
        if i == 2 and j == 2:
            return 2 * int(I[0, 0, 0])
        m = (int(i == 0) + int(j == 0), int(i == 1) + int(j == 1))
        return (1 + (i == j)) * int(I[(0, *m)])

    assert mat(np.array([[quad(i, j) for j in range(3)] for i in range(3)])).det() != 0
    top = sum((int(c) * u**j * x**k for (_, j, k), c in I.terms() if j + k == 2), 0 * u)
    assert top.gcd(u**6 + x**6) == 1

    data = I, J, Iz, Jz, Ia, Ja
    L, _, ind = level_free(*data, det=det)
    M = arr(L)

    def row(i, n):
        return M[[ind[i, m] for m in plane(n)]]

    fa = np.vstack([row(3, 4), row(7, 3)])
    C0, D0 = mat(fa[:, :25]), mat(fa[:, 25:])
    H = -C0.inv() * D0
    assert C0 * H == -D0
    O = np.eye(31, dtype=np.int64)
    V = mat(np.vstack([arr(H), O]))
    # With f_a = 0, H gives f_z and B here gives the auxiliary C.
    B = arr(mat(row(10, 5)) * V)
    b = np.pad(arr(mat(row(9, 1)) * V), ((0, 7), (0, 0)))

    def motion(d):
        lam = (4 - d * d) % p
        T = mat(np.vstack([2 * lam * B - 2 * O[10:], 3 * d * d * (O[:10] + lam * b)]))
        h = arr(T.inv())
        return int(T.det()), np.hstack([h[:, :15], h[:, 21:]])

    s, A3 = motion(3)
    t, A4 = motion(4)
    minor = mat(np.hstack([A3, A4[:, :6]]))
    result = int(C0.det()), s, t, int(minor.det())
    print("a", a, "lift", det, "C0, two tangencies, joint", *result)
    assert result == expected

    if a == 0:
        return
    # On the critical locus retain 30 tangencies and the f_z node value.
    Hcrit, f = critical(I, J, common)
    U, ev, rep, lam, lz, _ = quotient(Hcrit, f, *data)
    n = f.degree()

    def mult(Y, w):
        return np.kron(Y, rep(w))

    direction = np.vstack([arr(H)[:15], np.zeros((6, 31), dtype=np.int64), arr(H)[15:]])
    equations = (
        mult(direction, lz)
        - 2 * mult(np.vstack([B, O[:10] * 0]), lam)
        + 2 * mult(np.vstack([O[10:], O[:10] * 0]), 1 + lam * 0)
    )
    equations -= 3 * mult(np.vstack([O[10:] * 0, O[:10]]), 4 - lam)
    equations -= 3 * mult(np.vstack([O[10:] * 0, b]), lam * (4 - lam))
    value = np.hstack(
        [rep(F * U**j * X**k) for F, h in [(ev(J), 4), (ev(I) ** 2, 3)] for _, j, k in plane(h)]
    )
    node = value @ np.kron(arr(H), np.eye(n, dtype=np.int64))
    A = mat(np.vstack([equations[n:], node]) % p)
    print("Nodal test", A.nrows(), int(A.det()))
    assert A.nrows() == 31 * 37 and A.det() == 256


if __name__ == "__main__":
    check(Rational(-1, 4), 196, (838, 808, 129, 521))
    check(0, 322, (179, 912, 607, 156))
