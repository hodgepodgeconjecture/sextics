"""Order-24 calculation for the fifth-power graphs.

Requires Python 3.10+, python-flint 0.9 and NumPy. Use a single BLAS thread.
The optional --second run changes the prime and point and transposes the
elimination. All array contractions are integer operations within the exact
integer range of binary64. See cyclic-prym-wave-lift.md for bounds.
Prepared with OpenAI Codex assistance.
"""

import argparse
from functools import lru_cache
from math import comb
import numpy as np
from flint import nmod, nmod_mat, nmod_mpoly_ctx, nmod_poly


ORDER = 24


def matrix(x):
    return nmod_mat(x.astype(np.int64).tolist(), P)


def array(m):
    return np.array(m.tolist(), dtype=np.int64).astype(np.float64)


def pivots(mat):
    red, rank = matrix(mat).rref()
    return [next(j for j, x in enumerate(row) if x) for row in red.tolist()[:rank]]


def rem(x):
    """Centered reduction. The multiplier of P is integral."""
    return x-P*np.rint(x/P)


def inv(c):
    return pow(int(c), -1, P)


# Normalized Taylor coefficients in z-z0, a-a0, through total degree n.
def index(i, j):
    return (i+j)*(i+j+1)//2+i


def size(n):
    return (n+1)*(n+2)//2


@lru_cache(None)
def pairs(n):
    return [(i, d-i) for d in range(n+1) for i in range(d+1)]


@lru_cache(None)
def splits(i, j):
    # Reversing this index list gives the complementary multi-indices.
    return np.array([index(u, v) for u in range(i+1) for v in range(j+1)])


def times(s, t):
    """Cauchy product of a scalar series with an array-valued series."""
    assert len(s) == len(t)
    out = np.empty_like(t)
    v = t.reshape(len(t), -1)
    for i, j in pairs(ORDER+1)[:len(t)]:
        ii = splits(i, j)
        out[index(i, j)] = (s[ii] @ v[ii[::-1]]).reshape(t.shape[1:])
    return rem(out)


def reciprocal(s, n):
    t = np.zeros_like(s)
    t[0] = inv(s[0])
    for i, j in pairs(n)[1:]:
        ii = splits(i, j)
        val = s[ii[1:]] @ t[ii[:-1][::-1]]
        t[index(i, j)] = -int(val)*inv(s[0]) % P
    return rem(t)


def coeff(poly, n, shape=()):
    out = np.zeros((size(n),)+shape)
    for (i, j, u, v), c in poly.to_dict().items():
        if u+v <= n:
            assert shape or i == j == 0
            key = (index(u, v), i, j) if shape else index(u, v)
            out[key] = int(c)
    return rem(out)


def quotient(g, h, n):
    return times(reciprocal(coeff(h, n), n), coeff(g, n))


def derivative(s, n, in_z):
    di, dj = (1, 0) if in_z else (0, 1)
    return rem(np.array([((i if in_z else j)+1)*s[index(i+di, j+dj)]
                         for i, j in pairs(n)]))


def grid(i, j):
    return [(u, v) for u in range(i+1) for v in range(j+1)]


def graph(n, tau):
    """Build F after clearing D^12 (3z)^6, then divide as Taylor series."""
    l, r, dz, da = nmod_mpoly_ctx.get(("l", "r", "dz", "da"), P).gens()
    z, a = Z0+dz, A0+da
    w = z*z-4
    D = w-4*a*K*K
    # A, B, C here have been multiplied by D, and d by D^2.
    A = a*K*K*w
    B = 2*a*K*K*(w+2*K)
    C = K*K*(1+a*(w+4*K))
    d = K*K*D**2-A*B
    X = -2*A-K*D*(l+r)
    Y = -2*d*l*r
    R = 2*K*D+B*(l+r)
    m, t = -d*(l+r), d*(l-r)
    q = 1+tau*l**5
    J = ((3*m*t*t-m**3)*R**3*D**3*(3*z)**6
         + 27*z*z*((X**6+R**6)*D**6*(3*z)**6+Y**6+C*X**2*Y**2*R**2*D**3*(3*z)**4))
    F = q*J-2*(1-tau*l**5)*t**3*R**3*D**3*(3*z)**6
    fs = times(reciprocal(coeff(D**12*(3*z)**6, n+1), n+1),
               coeff(F, n+1, (12, 7)))
    bs = quotient(B, D, n+1)
    spatial = a**4*(1+4*a)**5*D**3
    log_z = quotient(spatial.derivative(2)*z-2*spatial, spatial*z, n)
    log_a = quotient(spatial.derivative(3), spatial, n)
    return fs, bs, log_z, log_a


def geometry(F, B, tau):
    """Check the open conditions for each constant separately."""
    t = nmod_poly([0, 1], P)
    B = nmod(int(B), P)
    assert B
    a, z, k = (nmod(i, P) for i in (A0, Z0, K))
    D = z*z-4-4*a*k*k
    d = k*k-a*k*k*(z*z-4)*B/D
    assert a and 1+4*a and z and D and d
    rows = [nmod_poly(F[:, j].astype(int).tolist(), P) for j in range(7)]
    product, disc = t**0, 0*t
    for i in range(P):
        f = nmod_poly([int(g(i)) for g in rows], P)
        if f.degree() < 6:
            continue
        value = -f.resultant(f.derivative())/f[6]
        disc += product*((value-disc(i))/product(i))
        product *= t-i
        if product.degree() == 111:
            break
    q = tau*t**5+1
    h, remainder = divmod(disc, q**4)
    assert product.degree() == 111 and disc.degree() == 110 and disc[0]
    assert not remainder and h.gcd(h.derivative()) == h.gcd(q) == t**0
    assert q.gcd(2*t+2*k/B) == t**0
    for r in (t, -t-2*k/B):
        assert q.gcd(sum(r**j*rows[j].derivative() for j in range(7))) == t**0
        assert not sum(r**j*rows[j] for j in range(7)) % q
    assert q.gcd(((2*k*t+B*t*t)/(3*z))**6+1) == t**0
    return int(disc[110])


def make_frame(n, tau):
    """Solve vF=KF and return the matrices N,C',L for P=[I,0]."""
    fs, bs, log_z, log_a = graph(n, tau)
    s = size(n)
    F, B = fs[:s], bs[:s]
    leading = geometry(F[0], B[0], tau)
    Fz, Fa = derivative(fs, n, True), derivative(fs, n, False)
    Bz, Ba = derivative(bs, n, True), derivative(bs, n, False)
    ib = reciprocal(B, n)

    def times_q(g):
        # Axes after the Taylor index are lambda, rho, optional column.
        y = np.zeros((s, g.shape[1]+5)+g.shape[2:])
        y[:, :-5] = g
        y[:, 5:] += tau*g
        return rem(y)

    def times_T(g):
        y = np.zeros((s, g.shape[1]+2, g.shape[2]+2)+g.shape[3:])
        gb = times(B, g)
        y[:, 1:-1, :-2] += 2*K*g
        y[:, :-2, 1:-1] -= 2*K*g
        y[:, 2:, :-2] += gb
        y[:, :-2, 2:] -= gb
        return rem(y)

    def insert(out, col, box, g):
        assert g.shape[1]+box[0] <= out.shape[1] and g.shape[2]+box[1] <= out.shape[2]
        for i, j in grid(*box):
            out[:, i:i+g.shape[1], j:j+g.shape[2], col] = g
            col += 1
        return col

    # Column groups are K, v_z, v_a, v_rho, W in the order of (3).
    M = np.zeros((s, 26, 12, 325))
    col = insert(M, 0, (14, 5), -F)
    Fr = rem(F[:, :, 1:]*np.arange(1, 7)[None, None, :])
    for H, box1, box2 in [(Fz, (9, 4), (4, 0)), (Fa, (9, 4), (4, 0)),
                           (Fr, (9, 6), (4, 2))]:
        col = insert(M, col, box1, times_q(H))
        col = insert(M, col, box2, times_T(times_T(H)))
    W = times_q(F*np.arange(12)[None, :, None])
    col = insert(M, col, (4, 4), times_q(W))
    col = insert(M, col, (4, 2), times_T(W))
    assert col == 325
    M = M.reshape((s, 312, 325))
    assert matrix(M[0]).rank() == 261
    eye = np.eye(325)
    left = np.concatenate((eye[90:145], M[0]))
    rows = pivots(left.T)
    assert len(rows) == 316 and rows[:55] == list(range(55))
    other = sorted(set(range(325))-set(pivots(left)))
    base = np.concatenate((left[rows], eye[other]))
    inverse = rem(array(matrix(base).inv()))
    controls = pivots(inverse[145:200, 316:])
    assert len(controls) == 5
    X = np.zeros((s, 325, 60))
    X[0] = np.hstack((inverse[:, :55], inverse[:, np.array(controls)+316]))
    restricted = np.ascontiguousarray(M[:, [i-55 for i in rows[55:]]])
    del M
    for i, j in pairs(n)[1:]:
        ii = splits(i, j)
        y = (restricted[ii[1:]] @ X[ii[:-1][::-1]]).sum(axis=0)
        X[index(i, j)] = rem(-inverse[:, 55:316] @ rem(y))
    del restricted
    assert not np.any(X[1:, 90:145]) and np.array_equal(X[0, 90:145], eye[:55, :60])

    # Odd coefficients of w_0(y-K/B,-y-K/B).
    L = np.zeros((s, 4, 60))
    powers = np.zeros((s, 9))
    powers[0, 0] = 1
    for i in range(1, 9):
        powers[:, i] = rem(-K*times(ib, powers[:, i-1]))
    for col, (i, j) in enumerate(grid(4, 4)):
        for row, b in enumerate((1, 3, 5, 7)):
            if b > i+j:
                continue
            scalar = sum(comb(i, u)*comb(j, b-u)*(-1)**(b-u)
                         for u in range(max(0, b-j), min(b, i)+1))
            L[:, row] += scalar*times(powers[:, i+j-b], X[:, 285+col])
    L = rem(L)
    assert matrix(L[0, :, 55:]).rank() == 4
    assert matrix(X[0, 145:200]).rank() == 55

    def block(start, stop, box):
        return X[:, start:stop].reshape(s, box[0]+1, box[1]+1, 60)

    # Six times the defect, holding the coordinates of v_z and v_a fixed.
    Y = -6*block(0, 90, (14, 5))
    for start, bi, log_deriv in [(90, Bz, log_z), (145, Ba, log_a)]:
        h = block(start+50, start+55, (4, 0))
        g = times_q(block(start, start+50, (9, 4)))
        g[:, :9] += times_T(times_T(h))
        Y[:, :, :5] -= times(log_deriv, g)
        # Derivative of T^2, including the motion of the second ruling.
        h1 = 12*times(bi, times_T(h))
        Y[:, 2:9, :3] += h1
        Y[:, :7, 2:5] -= h1
    vr = times_q(block(200, 270, (9, 6)))
    vr[:, :9] += times_T(times_T(block(270, 285, (4, 2))))
    Y += 6*vr[:, :, 1:]*np.arange(1, 7)[None, None, :, None]
    w = times_q(block(285, 310, (4, 4)))
    w[:, :7] += times_T(block(310, 325, (4, 2)))
    dw = 6*w*np.arange(10)[None, :, None, None]
    Y[:, :10, :5] += w+dw
    Y[:, 5:, :5] += tau*(11*w+dw)
    Y = rem(Y*inv(6))
    assert not np.any(Y[:, :, 5])
    Y = np.ascontiguousarray(Y[:, :, :5])

    # Recover the T^2 coefficient by taking rho^4 modulo q, then divide by q.
    mod_q = Y[:, :5, 4]-Y[:, 5:10, 4]*inv(tau)+Y[:, 10:15, 4]*(inv(tau)**2 % P)
    h = times(ib, times(ib, rem(mod_q)))
    Y[:, :9] -= times_T(times_T(h[:, :, None, :]))
    u = rem(Y[:, :10])
    u[:, 5:] -= tau*u[:, :5]
    u = rem(u)
    assert not np.any(rem(Y-times_q(u)))
    C = np.concatenate((u.reshape(s, 50, 60), h), axis=1)
    return np.ascontiguousarray(X[:, 145:200]), C, L, leading


def forward(n, N, C, L):
    """Substitute for the z derivatives of w in the five remaining rows."""
    naux = 55*(n+2)
    ntotal = naux+4*size(n)
    w = np.zeros((size(n+1), 55, ntotal))
    equations = np.zeros((size(n), 5, ntotal))
    for j in range(n+2):
        w[index(0, j), :, 55*j:55*(j+1)] = np.eye(55)
    a = np.ascontiguousarray(-N.transpose(0, 2, 1))
    c = np.ascontiguousarray(C.transpose(0, 2, 1))
    e = np.ascontiguousarray(L.transpose(0, 2, 1))

    def block(g):
        return g.transpose(1, 0, 2).reshape((60, -1))

    for i, j in pairs(n):
        # Coefficient of z^i a^j in centered variables. All w entries on the
        # right are known by total degree, then increasing z degree.
        total = np.zeros((60, ntotal))
        ii = splits(i, j)
        ij = grid(i, j)
        iw = np.array([index(u, v+1) for u, v in ij])
        iv = np.array([v+1 for u, v in ij])
        rr = ii[::-1]
        for start in range(0, len(ii), 12):
            step = slice(start, start+12)
            terms = rr[step]
            total += block(c[terms]) @ w[ii[step]].reshape((-1, ntotal))
            total += block(a[terms]*iv[step, None, None]) @ w[iw[step]].reshape((-1, ntotal))
        total[:, naux:].reshape(60, -1, 4)[:, ii, :] += e[rr].transpose(1, 0, 2)
        w[index(i+1, j)] = rem(rem(total[:55])*inv(i+1))
        equations[index(i, j)] = rem(total[55:])
    m = equations.reshape((-1, ntotal))
    return m[:, :naux].T, m[:, naux:].T


def transpose(n, N, C, L):
    """Start at the five residual rows and cancel all positive z orders."""
    count = 5*size(n)
    V = np.zeros((size(n), 60, count))
    V[:, 55:] = np.eye(count).reshape((size(n), 5, count))
    w = np.zeros((n+2, 55, count))
    h = np.zeros((size(n), 4, count))

    def conv(mat, i, j):
        # Transpose of multiplication on the truncated Taylor ring.
        bound = n-i-j
        value = np.zeros((mat.shape[1], count))
        if bound < 0:
            return value
        indices = np.array([index(i+x, j+y) for x, y in pairs(bound)])
        for start in range(0, size(bound), 14):
            stop = min(size(bound), start+14)
            left = mat[start:stop].transpose(1, 0, 2).reshape(mat.shape[1], -1)
            value += left @ V[indices[start:stop]].reshape(-1, count)
        return value

    for i in range(n+1, -1, -1):
        for j in range(n+2-i):
            row = conv(C, i, j)
            if j:
                row -= j*conv(N, i, j-1)
            if i:
                V[index(i-1, j), :55] = rem(rem(row)*inv(i))
            else:
                w[j] = rem(row)
            if i+j <= n:
                h[index(i, j)] = rem(conv(L, i, j))
    return w.reshape((-1, count)), h.reshape((-1, count))


def constraints(tau, second):
    N, C, L, lead = make_frame(ORDER, tau)
    small = 5
    inputs = [m[:size(small)] for m in (N, C, L)]
    assert all(np.array_equal(a, b) for a, b in zip(forward(small, *inputs),
                                                    transpose(small, *inputs)))
    eliminate = transpose if second else forward
    w, h = eliminate(ORDER, N, C, L)
    assert w.shape == (1430, 1625) and h.shape == (1300, 1625)
    ker, d = matrix(w).nullspace()
    assert d == 300
    relations = rem(h @ array(ker)[:, :d]).T
    assert matrix(relations).rank() == 300
    print("tau, leading discriminant, auxiliary nullity, input rank",
          tau, lead, w.shape[0]-w.shape[1]+d, d, flush=True)
    return relations


def main():
    global P, K, Z0, A0
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--second", action="store_true")
    second = parser.parse_args().second
    P, Z0, A0 = (1013, 13, 7) if second else (1009, 8, 1)
    K = 5*inv(7) % P
    print("Prime and center", P, Z0, A0, flush=True)
    stack = np.vstack([constraints(tau, second) for tau in range(1, 6)])
    assert stack.shape == (1500, 1300)
    rank = matrix(stack).rank()
    assert rank == 1300
    print("Combined rank at order", ORDER, "is", rank)


if __name__ == "__main__":
    main()
