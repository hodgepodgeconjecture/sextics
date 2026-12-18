"""Two elliptic tails and trace over the other 119 lines.

Prepared with OpenAI Codex assistance.
"""

from itertools import combinations

import numpy as np
from flint import nmod_mat, nmod_poly

from cyclic_prym_conic_marks import det
from cyclic_prym_root_lines import all_directions, array, check_input, equation, mat, pair
from cyclic_prym_simultaneous import POINT, LINES

P = 13
K = 5*pow(7, -1, P) % P
PAIRS = [(0, 4), (1, 2), (1, 3)]


def poly(*a):
    return nmod_poly([int(x) for x in a], P)


s = poly(0, 1)


def gradient(h, z):
    u, v, x, y, w = h
    grad = [
        (3*u*u+y*w)*z + 3*u*u*v*x*y + 2*u*w*w*x*y + v*y**3*w,
        x*y*z + u**3*x*y + u*y**3*w,
        v*y*z + u**3*v*y + (u*w)**2*y,
        (u*w+v*x)*z + u**3*v*x + (u*w)**2*x + 3*u*v*y*y*w,
        u*y*z + 2*u*u*w*x*y + u*v*y**3,
    ]
    return [6*t**5+K*g for t, g in zip(h, grad)], 2*z+K*(u**3+u*y*w+v*x*y)


def tail():
    b = POINT
    d, c = LINES[1]
    e, h = LINES[3]
    assert mat([b, d, e], P).rank() == 3
    systems = []
    for i, (line, m, other) in enumerate(((d, c, e), (e, h, d))):
        spatial = [x+y*s for x, y in zip(b, line)]
        z = s+m*s**3
        assert equation(spatial, z, K).is_zero()
        grad, w = gradient(spatial, z)
        assert w.degree() == 3 and int(w[0]) == 6
        assert w.gcd(w.derivative()).degree() == w.gcd(z).degree() == 0
        # Coefficient of q in the pure powers, including the constant.
        change = sum(x*y for x, y in zip(other, grad)) + w
        jets = grad + [poly()]*(6*i) + [s*y for y in grad] + [s**3*w]
        jets += [poly()]*(6*(1-i)) + [change//s]
        systems.append(np.array([[int(f[k]) for f in jets] for k in range(7)]))
    assert np.array_equal(systems[0][0], systems[1][0])
    jac = np.vstack((systems[0], systems[1][1:]))
    fixed = [0, 2, 3, 17]
    rest = [i for i in range(18) if i not in fixed+[1]]
    a = mat(jac[:, rest], P)
    minors = int(a.det()), int(mat(jac[1:, 5:17], P).det())
    assert minors == (6, 2)
    r = np.zeros((18, 4), dtype=np.int64)
    r[fixed] = np.eye(4, dtype=np.int64)
    r[rest] = array(-a.inv()*mat(jac[:, fixed], P))
    assert not np.any((jac@r) % P)
    ends = [int(mat(np.vstack((np.array(u), r[i:i+5, :].T)), P).det())
            for i, u in ((5, d), (11, e))]
    assert ends == [9, 11]
    print("Minors", minors, "endpoints", ends)

    diff = np.array(d)-e
    proj = diff-diff[1]*np.array(b)
    db = proj[fixed[:3]]
    assert not np.any((r[:5, :3]@db-proj) % P)
    logs = [int((r[j, :3]@db*pow(t, -1, P)-6*diff[1]) % P)
            for j, t in ((10, c), (16, h))]
    assert logs == [1, 12]
    result = [[int((b[i]*diff[j]+b[j]*diff[i]-b[i]*b[j]*pow(3, -1, P)*u) % P)
               for u in logs] for i, j in PAIRS]
    assert result == [[11, 5], [7, 1], [5, 8]]
    print("Log derivatives", logs, "relative coefficients", result)

    # In the other line coordinate, spatial vector d+s*b+q*s^2*e.
    g = [poly(x, y) for x, y in zip(d, b)]
    w = 2*(s**2+c)+pair(g, K)[1]
    dg = [[poly(r[5+i, j], r[i, j], e[i]*(j == 3))
           for i in range(5)] for j in range(4)]
    volumes = []
    for i, j, l in combinations(range(4), 3):
        v = det([g, [t.derivative() for t in g], dg[i], dg[j], dg[l]])
        quot, rem = divmod(v, w)
        assert rem.is_zero() and quot.degree() <= 1
        volumes.append((int(quot[0]), int(quot[1])))
    assert volumes == [(9, 0), (4, 11), (10, 6), (8, 10)]
    mu = -pow(int(jac[0, 4]), -1, P)
    assert [x[1] for x in volumes[1:]] == [int((sgn*mu*db[i]) % P)
                                          for i, sgn in ((2, 1), (1, -1), (0, 1))]
    print("Constant and linear coefficients", volumes)


def solve(rows, f):
    """Six equations in the finite etale algebra. Check the answer by substitution."""
    a = [r[:] for r in rows]
    for j in range(6):
        i = next(i for i in range(j, 6) if not a[i][j].gcd(f).degree())
        a[j], a[i] = a[i], a[j]
        g, inv, _ = a[j][j].xgcd(f)
        assert g == 1
        a[j] = [(inv*x) % f for x in a[j]]
        for i in range(6):
            if i != j:
                a[i] = [(x-a[i][j]*v) % f for x, v in zip(a[i], a[j])]
    ans = [r[-1] for r in a]
    assert all((sum(x*y for x, y in zip(ans, r))-r[-1]) % f == 0 for r in rows)
    return ans


def trace():
    b = [12, 1, 8, 12, 1]
    f, d = all_directions(P, b)
    assert f.degree() == 120 and int(f[120]) == 1 and f[0]
    mean = [int(((v*f.derivative()) % f)[119])*pow(120, -1, P) % P for v in d]
    # Second trace calculation by multiplication on the power basis.
    for i, a in enumerate(d):
        o = a
        total = 0
        for j in range(120):
            total += int(o[j])
            o = (o*s) % f
        assert total % P == 120*mean[i] % P
    assert mean == [2, 8, 4, 5, 1]
    v = [a-i for a, i in zip(d, mean)]
    rows = []
    for j in range(7):
        h = [u+j*a for u, a in zip(b, d)]
        df, w = gradient(h, j+s*j**3)
        rhs = -sum(x*y for x, y in zip(v, df)) % f
        if j == 0:
            assert rhs.is_zero()
        else:
            rows.append([j*x % f for x in df]+[w*j**3 % f, rhs])
    g, inv, _ = s.xgcd(f)
    assert g == 1
    log = solve(rows, f)[-1]*inv % f
    test = []
    for i, j in PAIRS:
        value = v[i]*b[j]+v[j]*b[i]-log*(b[i]*b[j]*pow(3, -1, P))
        test.append([int(value[h]) for h in range(3)])
    assert test == [[4, 4, 0], [6, 5, 4], [2, 11, 4]]
    minor = nmod_mat(test, P).det()
    assert int(minor) == 9
    print("Mean", mean, "trace minor", minor)


if __name__ == "__main__":
    check_input()
    tail()
    trace()
