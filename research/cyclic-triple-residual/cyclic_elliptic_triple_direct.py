"""Check the last obstruction directly in the ramified integer ring.

Keep 5 = pi^7 and D^2 = 3, and reduce only after evaluating 2 Psi.
This tests local inputs, with no assertion that they extend globally.
"""
from collections import defaultdict

import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_infinity import original, A, B, C, e, j, k, q, u, v


R, Z, pi, D = ring("Z,pi,D", sp.ZZ)


def lift(residue, polynomial):
    # 5^8 = pi^56, enough even before taking the quotient.
    for n in range(1, 8):
        candidates = [residue + i*5**n for i in range(5)]
        residue, = [x for x in candidates if polynomial(x) % 5**(n+1) == 0]
    return residue


J0 = lift(2, lambda x: x*x+1)
K3 = lift(3, lambda x: 7*x*x+5*x+7)
F = sp.Poly(original().subs({j: J0, k: K3}), e, u, q, v, A, B, C).terms()


def digits(P):
    # pi^52 suffices for the order-three test starting at 48.
    result = defaultdict(int)
    for (i, n, d), c in P.terms():
        if n < 52:
            result[i, n, d % 2] += int(c)*3**(d//2)
    for n in range(52):
        for i in range(P.degree(Z)+1):
            for d in (0, 1):
                carry, result[i, n, d] = divmod(result[i, n, d], 5)
                if n+7 < 52 and carry:
                    result[i, n+7, d] += carry
    return R.from_dict({a: c for a, c in result.items() if c})


def test(V, sign):
    # kappa = K*pi, s = pi^3. Thus t/pi = 1/(V*K^2) and
    # P_0/pi^2 = V*K = -(t/pi)^2 on reduction for K = -V.
    K = -V
    z = pi**3*Z
    d = pi*D*V*sign+pi**2*(V+1)
    norm = 2*V**2*K**3

    def evaluate(values):
        m, r, g, h, w, a, b, l = values
        Q = Z**3+d*Z+b
        U = Z**4+r*Z**3+g*Z**2+h*Z+w
        L = Z**2+a*Z+l
        Q0 = pi**9*Q
        args = (pi**7, K*pi**13*U+z**5, Q0, V+(V+1)*z,
                K*pi**6*L+(V-1)*z**3,
                -V**2*K**3*pi**3*m+V*K*pi*(1+pi*sign)*z+V*z**2,
                pi**35*Q0*(1+pi*z**2))
        total = R.zero
        for powers, coefficient in F:
            term = R(int(coefficient))
            for x, power in zip(args, powers):
                if power:
                    term *= x**power
            total += term
        # Q is monic for lex order with Z first. The quotient retains
        # the pi^9 factor from q. No preselected mixed terms are used.
        P, rem = digits(total).div(Q)
        assert rem.degree(Z) < 3
        return digits(P)

    def at(P, n, i, d=0):
        return int(P.get((i, 48+n, d), 0))

    base = list(map(R, [1, 0, 3, 0, 1, 0, 0, 3]))
    start = evaluate(base)
    idx = range(5, 13)
    columns = []
    for col in range(8):
        vals = base.copy()
        vals[col] += pi
        G = evaluate(vals)
        columns.append([at(G, 1, i)-at(start, 1, i) for i in idx])
        assert all(at(G, 1, i, 1) == at(start, 1, i, 1) for i in idx)
    inv = sp.Matrix(columns).T.inv_mod(5)
    G = start
    for n in range(1, 4):
        for d_power in (0, 1):
            correction = inv*sp.Matrix([at(G, n, i, d_power) for i in idx])
            for i, c in enumerate(correction):
                base[i] -= int(c % 5)*pi**n*D**d_power
        G = evaluate(base)
        assert all(not at(G, n, i, b) for i in idx for b in (0, 1))
    assert all(n >= 51 for (i, n, _) in G if 2 <= i <= 12)
    t = pow(V*K**2, -1, 5)
    value = at(G, 3, 3)*pow(norm, -1, 5) % 5
    assert not at(G, 3, 3, 1) and value == -t**3 % 5 != 0
    return value


if __name__ == "__main__":
    for V in range(1, 5):
        results = [test(V, sign) for sign in (-1, 1)]
        print(f"V={V}, residual coefficients {results}")
    print("All eight ramified integer checks verified.")
