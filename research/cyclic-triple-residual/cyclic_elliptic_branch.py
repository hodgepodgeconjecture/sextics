"""Exact replay of cyclic-elliptic-branch.md.

The matrix entries are the six section coordinates of the divided system.
All finite differences below take a step equal to the desired modulus
and evaluate to twice the requested number of digits.
"""
import numpy as np
import sympy as sp

from cyclic_elliptic_drop import solve
from small_denominator_bound import polynomial, source


POINTS = (
    ((2, 1, 1, 4, 4, 2, 2, 3),
     [[7360,4721,370,15275,2240,7920],
      [14896,10600,13750,1665,7740,4405],
      [12355,1338,1303,14292,3308,11807],
      [14630,15401,11045,2120,95,65],
      [4250,11314,83,12,3,2],
      [5625,12500,9375,12500,0,3125]],
     [3,3,3,4,5]),
    ((3, 3, 1, 2, 1, 2, 3, 3),
     [[1860,4936,14160,8250,11150,6095],
      [76,2025,125,12025,7125,4255],
      [865,6433,13253,7631,4268,12942],
      [5913,3371,7860,7505,115,11320],
      [11617,23,122,19,7,3],
      [625,6250,9375,3125,9375,9375]],
     [3,3,4,4,4]),
)
ROOTS = (0, 1, -1)
R = np.array([0, -1, 0, 1], dtype=object)


def value(f, x):
    return sum(int(c)*x**i for i, c in enumerate(f))


def constraints(params):
    m, b0, b1, b2, *h = params
    b = [b0, b1, b2, 1]
    f = np.convolve(h, np.convolve(b, b))
    return np.array([value(f, i)-(i**4+m)**2 for i in ROOTS]+
                    [f[5], f[6]+f[8]-2, f[7]+f[9]], dtype=int) % 5


def surface(params):
    assert not constraints(params).any()
    # Each individual parameter has degree <= 2.
    deriv = np.array([3*(constraints(params+d)-constraints(params-d)) % 5
                      for d in np.eye(8, dtype=int)]).T
    assert solve(deriv)[0] == 6
    x = sp.Symbol("x")
    m, b0, b1, b2, *h = params
    assert m % 5 not in (0, 4)
    H = sp.Poly(sum(int(c)*x**i for i,c in enumerate(h)), x, modulus=5)
    assert H.degree() == 3 and H.gcd(H.diff()).degree() == 0
    ys = [(i**4+int(m))*pow(value([b0,b1,b2,1],i), -1, 5) % 5 for i in ROOTS]
    assert all(y and (y*y-value(h,i)) % 5 == 0 for i,y in zip(ROOTS,ys))
    return ys


def root(n, y, modulus):
    """Lift a simple square root with a fixed reduction."""
    while (y*y-n) % modulus:
        y = (y-(y*y-n)*pow(2*y, -1, modulus)) % modulus
    return y


def basis(h, ys, modulus):
    # Multiply all meromorphic sections by the same r = x^3-x.
    V = np.zeros((6,5,2), dtype=object)
    V[0,:4,0] = R
    V[1,1:,0] = R
    V[2,:4,1] = R
    for j, (i, y) in enumerate(zip(ROOTS,ys)):
        yp = root(value(h,i), y, modulus)
        g = np.convolve(*[[-k,1] for k in ROOTS if k != i]).astype(object)
        V[j+3,:3,0] = g*yp % modulus
        V[j+3,:3,1] = g
    return V.reshape(6,10) % modulus


def check_rows(rows, params, ys):
    m, b0, b1, b2, *h = params
    b = [b0,b1,b2,1]
    S = basis(h, ys, 5)
    assert solve(np.asarray(S, dtype=int))[0] == 6
    u, q, v, A, B, C = (rows@S % 5).reshape(6,5,2)
    assert np.array_equal(u.flatten(), S[1])
    assert np.array_equal(q.flatten(), S[0])
    assert not C.any() and np.array_equal(2*v % 5, np.array([[m,0,0,0,1], b+[0]]).T % 5)
    E = np.convolve(np.convolve(b,b), h)
    E[0] += m*m
    E[8] -= 1
    E[6] += 4
    E[4] -= 4
    assert not A[:,1].any() and not ((8*A[:,0]-E[5:]) % 5).any()
    assert not ((8*B[:,0]-E[:5]) % 5).any()
    assert not ((4*B[:,1]-np.array(b+[0])*m) % 5).any()


def multiply(a,b,modulus):
    result = np.zeros((len(a)+len(b)-1, a.shape[1]+b.shape[1]-1), dtype=object)
    for j in range(a.shape[1]):
        for i in range(b.shape[1]):
            result[:,i+j] += np.convolve(a[:,j],b[:,i])
    return result % modulus


def error(w, ys, precision):
    modulus = 5*precision
    u, q, v, A, B, C = w[:36].reshape(6,6)
    h = w[36:]
    j = root(-1,2,modulus)
    rows = np.array([u,v,q-5*B,j*(u+5*A),j*q,-j*(v+5*C)], dtype=object)
    coords = (rows@basis(h,ys,modulus) % modulus).reshape(6,5,2)
    F = np.zeros((28,7), dtype=object)
    for powers,k in polynomial.items():
        term = np.array([[int(k)]], dtype=object)
        for row,n in zip(coords,powers):
            for _ in range(n):
                term = multiply(term,row,modulus)
        F[:25] += term
    for i in range(6,1,-1):
        prod = np.convolve(F[:,i] % modulus, h)
        assert not (prod[28:] % modulus).any()
        F[:,i-2] += prod[:28]
    assert not (F[26:,1] % modulus).any()
    out = np.r_[F[:,0],F[:26,1]] % modulus
    assert not (out % 5).any()
    return out//5


def jacobian(w,ys,p):
    base = error(w,ys,p*p)
    cols = []
    for e in np.eye(40, dtype=object):
        diff = (error(w+p*e,ys,p*p)-base) % (p*p)
        assert not (diff % p).any()
        cols.append(diff//p)
    return np.array(cols, dtype=np.int64).T


def valuations(M, digits):
    mat = M.copy() % (5**digits)
    values = []
    for j in range(digits):
        n = 5**(digits-j)
        while True:
            k = len(values)
            r,c = np.nonzero(mat[k:,k:] % 5)
            if not len(r):
                break
            a, b = k+r[0], k+c[0]
            mat[[k,a]] = mat[[a,k]]
            mat[:,[k,b]] = mat[:,[b,k]]
            mat[k] = mat[k]*pow(int(mat[k,k]), -1, n) % n
            mat[k+1:] = (mat[k+1:]-mat[k+1:,k,None]*mat[k]) % n
            values.append(j)
        mat[len(values):] //= 5
    return values


def jets():
    z, e, k, a, d, b, l, c = sp.symbols("z e k a d b l c")
    # Normalize v=1. The finite-jet variables are the intercept
    # coefficient k, slope correction l, and the value and derivative of A.
    # Only the terms displayed in the note can reach the indicated degrees.
    for i in ROOTS:
        q = e*z
        u = i*q+e**2*(k+l*z+c*z**2)
        A = e*(a+d*z)
        p = u+e*A
        T = q-e*b
        G = u**3*T**3-u**3*p*q+u*q*(u*p-q**2)-e*T**3*q*A
        out = sp.expand(G)
        c3 = out.coeff(e,5).coeff(z,3)
        assert sp.expand(c3-((3*i*i-1)*k+i*i*a)) == 0
        # The pure q term contributes 105 e^3 q^2 b^4, with e=5.
        c2 = out.coeff(e,6).coeff(z,2)+21*b**4
        rem = c2.subs(k,-i*i*a/2)-(-i*a**2/4-3*a*b**2+d*b**3+21*b**4)
        assert sp.expand(rem) == 0


def test(point):
    params, rows, expected = point
    params = np.array(params, dtype=int)
    rows = np.array(rows, dtype=int)
    ys = surface(params)
    check_rows(rows, params, ys)
    w = np.array([int(x) for x in np.r_[rows.flatten(),params[-4:]]], dtype=object)
    assert not error(w,ys,5**6).any()
    mat = jacobian(w,ys,5**6)
    assert solve(mat[:,:30])[0] == 24
    assert solve(mat)[0] == 30
    # At P_i use A/v and center q/v at zero, so the variation of
    # the value of A/v has the row dA - (A/q)(P_i) dq up to a unit.
    D = np.array([rows[3,0]+i*rows[3,1] for i in ROOTS]) % 5
    vals = np.zeros((3,40), dtype=int)
    for j in range(3):
        vals[j,21+j] = 1
        vals[j,9+j] = -D[j]
    assert solve(np.vstack([mat,vals]))[0] == 33
    b = 3*params[0] % 5
    roots = []
    for j,i in enumerate(ROOTS):
        allowed = [a for a in range(5)
                   if (-4*i*a*a-3*a*b*b+D[j]*b**3+b**4) % 5 == 0]
        a = int(vals[j]@w)//5
        a = a*pow(int(rows[2,3+j]),-1,5) % 5
        assert a in allowed
        roots.append(a)
    assert valuations(mat,6) == [0]*30+expected
    print("Surface rank 6, frame ranks 24 and 30, marked rank 33.")
    print("Three local values", roots, "and zero residual modulo 78125 for the exact sextic.")
    print("After 30 unit pivots, Jacobian valuations", expected)


if __name__ == "__main__":
    assert source == (3, 0, 0, 3, 0, 0)
    jets()
    for point in POINTS:
        test(point)
