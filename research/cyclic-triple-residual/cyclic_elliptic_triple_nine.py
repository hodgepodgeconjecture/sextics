"""Nine equations, one compatibility test and a Jacobian over F_625.

See Section 3 of cyclic-elliptic-triple.md. The functions sheet and system
also accept symbolic inputs in a characteristic-five fraction field.
"""
import numpy as np

from cyclic_elliptic_drop import solve


def product(*rows):
    p = [1]
    for row in rows:
        out = [0]*(len(p)+len(row)-1)
        for i, v in enumerate(p):
            for j, u in enumerate(row):
                out[i+j] += v*u
        p = out
    return p


def sheet(V, L, a, B, f, D, b):
    """Return P_7 through P_4 and the normalized cubic and quadratic."""
    def coeffs(W, g, c):
        U, Q = [1, f, g, c], [1, 0, D]
        T, M = [1, f+L, g+a, c+b], [B, W]
        R = [1, B, D+W]
        left = product(Q, U, U, U)
        right = product(Q, T, T, T)
        middle = product(U, Q, Q, Q, R)
        pure = product([1, 0, 0, 0, 0, 0, 0, 0, 0, 0, D**5], M)
        low = [0]*4+product([B**5, 0, 0, 0, 0, W**5], R)
        return [2*V**2*(x+3*y)+2*V*z-2*(r+t)
                for x, y, z, r, t in zip(left, right, middle, pure, low)]

    W = 3*coeffs(0, 0, 0)[1]
    g = -coeffs(W, 0, 0)[2]/(V*(2-V))
    c = -coeffs(W, g, 0)[3]/(V*(2-V))
    P = coeffs(W, g, c)
    return P[4:8]+[P[8]/V**5, (P[9]-f*P[8])/V**5]


def system(y):
    """First nine entries are (3), last entry is (4)."""
    s, L, a, f, D, b, F, d, r = y
    B = 4*(s**2+1)
    left = sheet(3+s, L, a, B, f, D, b)
    right = sheet(3-s, L, a, B, F, d, r)
    return left[:4]+right[:4]+[left[i]-right[i] for i in (4, 5)]


# F_5[t]/(t^4-2), in the ordinary power basis for differentiation.
table = np.zeros((4, 4, 4), int)
for i in range(4):
    for j in range(4):
        table[i, j, (i+j) % 4] = 2 if i+j >= 4 else 1


class Jet:
    """Value and nine partials, all in the power basis."""
    def __init__(self, val):
        if isinstance(val, int):
            self.data = np.zeros((10, 4), int)
            self.data[0, 0] = val % 5
        else:
            self.data = val % 5

    def __neg__(self):
        return Jet(-self.data)

    def __add__(self, y):
        if isinstance(y, int):
            y = Jet(y)
        return Jet(self.data+y.data)

    __radd__ = __add__

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return y+(-self)

    def __mul__(self, y):
        if isinstance(y, int):
            return Jet(self.data*y)
        x, z = self.data, y.data
        out = x @ np.einsum("i,ijk->jk", z[0], table)
        out[1:] += z[1:] @ np.einsum("i,ijk->jk", x[0], table)
        return Jet(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        r, x = Jet(1), self
        while n:
            if n % 2:
                r = r*x
            x = x*x
            n //= 2
        return r

    def __truediv__(self, y):
        assert y.data[0].any()
        # Units of the dual algebra have exponent dividing 5*624.
        return self*y**3119


def point(s, L, a, f, D, b):
    def decode(x):
        j = Jet(0)
        j.data[0] = [x % 5, x//25 % 5, x//5 % 5, x//125]
        return j
    values = list(map(decode, (s, L, a, f, D, b)))
    values += [v**25 for v in values[3:]]
    for i, v in enumerate(values):
        v.data[1+i, 0] = 1
    eq = system(values)
    assert all(not e.data[0].any() for e in eq)
    M = np.array([e.data[1:] for e in eq[:9]])
    blocks = np.einsum("abi,ijk->akbj", M, table) % 5
    assert solve(blocks.reshape(36, 36))[0] == 36
    print("s code", s, "all ten equations vanish, Jacobian of (3) has rank nine.")


if __name__ == "__main__":
    point(325, 22, 23, 396, 463, 540)
    point(150, 7, 8, 506, 543, 310)
