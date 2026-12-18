"""Symbolic logarithmic lifts and an exact rational rank certificate.

Python 3.10+, SymPy. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations_with_replacement

import sympy as s


I, J, p = variables = s.symbols("I J p")
e, f, d, r = s.symbols("e f d r")


def check(value):
    assert s.cancel(value) == 0


def frame(reciprocal):
    if not reciprocal:
        Q = 1+p+I*p**2+J*p**3
        weight = 2
        fc = (e+I*d/J)/3
        A, B = e*(1-2*I)-fc+3*d, (I-3*J)*e-2*I*fc+2*d
        P = p*(e+fc*p+d*p**2)
        scale = e*p+3*d*p**2
        parameters = [e, d]
        output = [(4*fc-5*e-11*p*d)/6, -5*d/6]
    else:
        Q = p**3+p**2+I*p+J
        weight = 1
        ec = (1-2*I)*f+(3*I-1-3*J)*d
        u, v = 3*ec-f+(1-2*I)*d, 3*f-d
        A, B = (u-ec)*I+v*J, u*J
        P = p*(ec+f*p+d*p**2)
        scale = u+v*p+3*d*p**2
        parameters = [f, d]
        output = [(-10*f+(5-10*p)*d)/6, -2*d/3]
    check(A*Q.diff(I)+B*Q.diff(J)+P*Q.diff(p)-scale*Q)
    log = (weight*P/p+5*scale)/6
    div = log.subs(p, r)
    dot = P.subs(p, r)
    ans = (div+P.diff(p)-log)/(p-r)-(P-dot)/(p-r)**2
    check(ans-output[0].subs(p, r)-p*output[1])

    if reciprocal:
        output = [-output[1], -output[0]]
    M = s.Matrix([A, B]).jacobian(parameters)
    N = s.Matrix(output).jacobian(parameters)
    assert s.cancel(M.det()) and s.cancel(N.det())
    psi = (s.Matrix([P]).jacobian(parameters)*M.inv()).applyfunc(s.cancel)
    T = (N*M.inv()).applyfunc(s.cancel)
    K = psi[1].diff(I)+psi[0]*psi[1].diff(p)-psi[0].diff(J)-psi[1]*psi[0].diff(p)
    K = s.factor(s.cancel(K))
    assert K != 0
    print("Reciprocal" if reciprocal else "Direct", "curvature", K)
    return Q, weight, psi, T, K


def derivative_columns(data):
    """Return exact derivatives of the coefficients in the formula for d(lambda hat)."""
    Q, weight, psi, T, K = data
    log = [(weight*int(x == p)/p+5*Q.diff(x)/Q)/6 for x in variables]
    b = [log[i]+psi[i]*log[2] for i in range(2)]
    # H/Y = sum h[a, m] * partial^m w[a], m empty or a singleton
    h = {}
    for a in range(2):
        g = []
        for i in range(2):
            t = T[a, 1-i]
            g.append(t.diff(variables[i])+psi[i]*t.diff(p)+b[i]*t)
        h[a, ()] = s.cancel((g[0]-g[1])/K)
        h[a, (0,)] = s.cancel(T[a, 1]/K)
        h[a, (1,)] = s.cancel(-T[a, 0]/K)
        h[a, (2,)] = s.cancel((psi[0]*T[a, 1]-psi[1]*T[a, 0])/K)
    dh = {(a, m): [t.diff(x) for x in variables] for (a, m), t in h.items()}
    return psi, T, log, b, h, dh


def rows(data, position):
    psi, T, log, b, h, dh = data
    values = {I: s.Integer(2), J: s.Integer(3), p: s.Integer(position)}

    def at(t):
        return t.xreplace(values)

    # Evaluate on the monomial (I-2, J-3, z)^m at the center.
    # On the graph z = p-position the z derivative is the p derivative.
    def jet(m, derivatives):
        if m != tuple(sorted(derivatives)):
            return 0
        return 2 if len(m) == 2 and m[0] == m[1] else 1

    def column(a, m):
        H = 0
        dH = [0, 0, 0]
        for n in [(), (0,), (1,), (2,)]:
            coeff = at(h[a, n])
            H += coeff*jet(m, n)
            for j in range(3):
                dH[j] += at(dh[a, n][j])*jet(m, n)+coeff*jet(m, n+(j,))
        ans = []
        for i in range(2):
            t = T[a, i]
            val = at(t.diff(p)+t*log[2])*jet(m, ())+at(t)*jet(m, (2,))
            val -= dH[i]+at(psi[i])*dH[2]+at(b[i]+psi[i].diff(p))*H
            assert val.is_Rational
            ans.append(val)
        return ans

    words = [w for d0 in range(3) for w in combinations_with_replacement(range(3), d0)]
    return s.Matrix([column(a, w) for a in range(2) for w in words]).T


if __name__ == "__main__":
    blocks = []
    for reciprocal in (False, True):
        data = derivative_columns(frame(reciprocal))
        for position in range(1, 6-int(reciprocal)):
            blocks.append(rows(data, position))
    matrix = s.Matrix.vstack(*blocks)
    assert matrix.shape == (18, 20)
    minor = matrix.extract([i for i in range(18) if i != 9],
                           [i for i in range(20) if i not in (14, 15, 17)])
    delta = minor.det(method="domain-ge")
    assert delta != 0
    print("Minor of size 17", delta)
    for prime in [1009, 1013]:
        print(prime, (int(delta.p)*pow(int(delta.q), -1, prime)) % prime)
