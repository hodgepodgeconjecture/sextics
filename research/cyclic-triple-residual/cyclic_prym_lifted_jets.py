"""Two-parameter jets of moving plane cubics on a transverse family.

Use Python 3.10 or later with NumPy and python-flint 0.9.
Exact coefficients through degree five, then certified real balls.
Prepared with OpenAI Codex assistance.
"""

from itertools import product, combinations_with_replacement
from flint import arb, arb_mat, ctx, fmpq as q, fmpq_mat as mat
import numpy as np


class Jets:
    def __init__(self, n, d):
        self.terms = [e for e in product(range(d+1), repeat=n) if sum(e) <= d]
        self.terms.sort(key=sum)
        self.size = len(self.terms)
        self.n = n
        self.d = d
        self.deg = np.array([sum(e) for e in self.terms])
        self.pairs = [[(j, self.terms.index(tuple(a-b for a, b in zip(e, f))))
                       for j, f in enumerate(self.terms) if all(a >= b for a, b in zip(e, f))]
                      for e in self.terms]
        self.ap, self.bp = np.array(sum(self.pairs, [])).T
        self.split = np.cumsum([0]+list(map(len, self.pairs[:-1])))
        self.units = [self.terms.index(tuple(int(i == j) for j in range(n)))
                      for i in range(n)]

    def mul(self, f, g):
        return np.add.reduceat(f[self.ap]*g[self.bp], self.split, axis=0)

    def binary(self, f, g):
        # Axis zero for the exponent of the second binary variable.
        out = np.zeros((len(f)+len(g)-1, *f.shape[1:]), dtype=object)
        for i, a in enumerate(f):
            for j, b in enumerate(g):
                out[i+j] += self.mul(a, b)
        return out

    def const(self, cs):
        out = np.zeros((len(cs), self.size), dtype=object)
        out[:, 0] = cs
        return out

    def power(self, f, d):
        out = self.const([q(1)])
        for _ in range(d):
            out = self.binary(out, f)
        return out

    def inverse(self, a):
        u = np.zeros_like(a)
        u[0] = q(1)/a[0]
        for h in range(1, self.d+1):
            b = self.mul(a, u)
            u[self.deg == h] = -u[0]*b[self.deg == h]
        return u


def chart(j):
    # Order u,v,x,y,w. Slopes of u,x,w are coordinates.
    coeff = [q(7, 12), q(4, 9), q(-1, 24), q(16, 3), q(1, 72)]
    free = [0, 2, 4]
    h = [j.const(f) for f in [[1,1],[1,0],[1,-1],[0,1],[1,3]]]
    c = j.const([1,2,3,4])
    for i, t in zip(free, j.units):
        h[i][1, t] = 1
    def delta():
        return sum((u*j.power(f, 6) for u, f in zip(coeff, h))) - j.binary(c, c)
    def columns():
        g = [6*coeff[i]*j.power(h[i], 5) for i in free]
        return np.stack(g + [-2*np.pad(c, ((i, 2-i), (0, 0)), constant_values=q(0)) for i in range(3)], axis=2)
    A = np.zeros((7,7), dtype=object)
    A[:6,:6] = columns()[:,0,:]
    A[3:,6] = -2*c[:,0]
    assert mat(A.tolist()).det() == q(-44800, 3)*(-8)
    B = np.array(mat(A.tolist()).inv().tolist(), dtype=object)
    for d in range(1, j.d+1):
        idx = j.deg == d
        z = -B@delta()[:,idx]
        for i, v in zip(free, z[:3]):
            h[i][0, idx] += v
        c[:,idx] += z[3:]
    assert not np.any(delta())
    return h, c, columns(), [15*coeff[i]*j.power(h[i],4) for i in free]


def mons(d, a=0):
    return [m for m in combinations_with_replacement(range(5), d)
            if sum([2, 0, 3, 3, 1][i] for i in m)%6 == a]


def forms(j, data):
    h, c, A, half = data
    r = mons(5)
    r.remove((1,)*5)
    def ev(m):
        f = j.const([q(1)])
        for i in m:
            f = j.binary(f, h[i])
        return f
    def block(b):
        return np.stack([ev(m) for m in b], axis=2)
    b = block(r)
    inv = np.array(mat(A[:,0,:].tolist()).inv().tolist(), dtype=object)
    z = np.zeros_like(b)
    for a, pairs in enumerate(j.pairs):
        v = b[:,a,:].copy()
        for i, t in pairs:
            if i:
                v += A[:,i,:] @ z[:,t,:]
        z[:,a,:] = -inv @ v
    for a, pairs in enumerate(j.pairs):
        assert not np.any(b[:, a, :] + sum(A[:, i, :] @ z[:, t, :] for i, t in pairs))
    # Summands [D''/2 z^2 + dR z - U^2]
    m = len(r)
    iq, jq = np.triu_indices(m)
    ans = np.zeros((5, j.size, len(iq)), dtype=object)
    for i, t in enumerate([0,2,4]):
        v = np.zeros((5, j.size, m), dtype=object)
        for a, mon in enumerate(r):
            if t in mon:
                k = mon.index(t)
                v[:,:,a] = mon.count(t)*ev(mon[:k]+mon[k+1:])
        for a in range(5):
            u = v[a] + j.mul(half[i][a,:,None], z[i])
            ans[a] += j.mul(u[:,iq], z[i][:,jq])
            ans[a] += j.mul(u[:,jq], z[i][:,iq])
    for i in range(3):
        for t in range(3):
            ans[i+t] -= 2*j.mul(z[i+3][:,iq], z[t+3][:,jq])
    # The off-diagonal coefficients include both cross terms.
    ans[:,:,iq==jq] = ans[:,:,iq==jq]*q(1,2)
    P = np.concatenate([ans, block(mons(4)), block(mons(4,3))], axis=2)
    lead = j.inverse(c[3])
    for i in (1,0):
        f = j.mul(lead[:,None], P[i+3])
        for t in range(4):
            P[i+t] -= j.mul(c[t,:,None], f)
        assert not np.any(P[i+3])
    return P[:3]


START = """
1.932713164 0.3117691453 1.002918823 5.064484871 0.6047300149
-0.8927037243 0.07991718443 -0.1556923549 0.9058663822 0.01069195879
1.913462325 0.03969887269 -0.2600666811 2.120805966 3.815512116
0.1383631512 0.5993722087 1.224893112 7.535753401 -0.4197919152
10.93569033 -0.2256686632
2.300579028 -0.5505396617 -1.795749895 0.4500477828 -0.1547265563
-0.6403132332 -2.325614271 -2.492545855 -0.3902605446 -1.806034839
-8.236746888 -20.48144605 0.1187769916 -16.06436952 0.2780173959
0.246936476 0.06226969227 -0.1748093541 -0.2237349756 -0.09226243296
-2.339816164 -7.649344227 -1.674734255 0.811384375 5.80566933
-78.29341564 -47.92481071 -22.13451722 -7.413087742
"""
ACTIVE = list(range(33)) + list(range(34, 46))


def monomials(x):
    # Values, followed by derivatives in R,Q.
    m = arb_mat(268, 38)
    for t, (i, j) in enumerate(combinations_with_replacement(range(22), 2)):
        m[t, 0] = x[i]*x[j]
        m[t, 1+i] = x[j]
        m[t, 1+j] += x[i]
    for i in range(15):
        m[253+i, 0] = x[22+i]
        m[253+i, 23+i] = 1
    return m


def substitute(j, x):
    # Set the increment of the first slope equal to the graph.
    b = Jets(2, j.d)
    graph = np.array([0] + x[37:] + [0]*(b.size-15), dtype=object)
    v = [np.array([1]+[0]*(b.size-1), dtype=object)]
    for _ in range(j.d):
        v.append(b.mul(v[-1], graph))
    f, g = arb_mat(b.size, j.size), arb_mat(b.size, j.size)
    for a, (d, s, t) in enumerate(j.terms):
        for k, (i, l) in enumerate(b.terms):
            if i+l+s+t <= j.d:
                r = b.terms.index((s+i, t+l))
                f[r, a] = v[d][k]
                if d:
                    g[r, a] = d*v[d-1][k]
    return b, f, g


def system(j, h, x):
    m = monomials(x)
    b, f, g = substitute(j, x)
    vals, derivs, slopes, last = [], [], [], []
    for a in h:
        c = a*m
        p = f*c
        n = g*arb_mat(j.size, 1, [c[i, 0] for i in range(j.size)])
        slopes.append(n[0, 0])
        last.append([p[l, 0] for l in range(15, 21)])
        for r in range(15):
            vec = [p[r, l] for l in range(1, 38)] + [0]*14
            for u, w in b.pairs[r]:
                if w:
                    vec[36+w] = n[u, 0]
            derivs.append([vec[i] for i in ACTIVE])
            vals.append(p[r, 0])
    return arb_mat(45, 1, vals), arb_mat(derivs), slopes, last


def row_norm(a):
    return max(sum(t.abs_upper() for t in row).abs_upper() for row in a.tolist())


def verify():
    ctx.prec = 320
    j = Jets(3, 5)
    p = forms(j, chart(j))
    assert mat(p[:, 0, 268:].tolist()).rank() == 3
    h = [arb_mat(mat(v[:, :268].tolist())) for v in p]
    x = [arb(t).mid() for t in START.split()]
    for _ in range(6):
        f, a, _, _ = system(j, h, x)
        dx = a.solve(f)
        for r, t in enumerate(ACTIVE):
            x[t] = (x[t]-dx[r, 0]).mid()
    f, a, _, _ = system(j, h, x)
    b = a.inv().mid()
    eps = arb(2)**-100
    box = [v+arb(0, eps) if i in ACTIVE else v for i,v in enumerate(x)]
    _, jac, s, last = system(j, h, box)
    eye = arb_mat([[int(i == t) for i in range(45)] for t in range(45)])
    assert row_norm(b*f) < eps/4
    assert row_norm(eye-b*jac) < arb(1)/4
    assert 1 < box[0] < 2
    assert arb(3)/100 < s[0] < arb(4)/100
    quintics = [[s[0]*last[i][l]-s[i]*last[0][l] for l in range(6)] for i in (1, 2)]
    assert 2 < quintics[0][0] < 3
    sylvester = arb_mat([[0]*i + w + [0]*(4-i) for w in quintics for i in range(5)])
    assert 26582 < sylvester.det() < 26583
    print("Quartic trace rank 3")
    print("Quintic resultant in (26582, 26583)")
    print("Contraction on 45 coordinates with derivative norm below 1/4")
    print("Normal derivative in (3/100, 4/100), fifth-order minor in (2, 3)")


if __name__ == '__main__':
    verify()
