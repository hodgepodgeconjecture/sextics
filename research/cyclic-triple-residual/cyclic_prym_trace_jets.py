"""Finite checks for the trace and four-form arguments. Prepared with OpenAI Codex assistance."""

from math import comb
import sympy as sp


def bounds():
    # (d - 6) h a <= 4 and a >= 2 imply d <= 8, h <= 2, a <= 4 for d >= 7.
    options = [(h, d, a) for h in (1, 2) for d in (7, 8) for a in (2, 3, 4)
               if (d - 6)*h*a <= 4]
    assert options == [(1, 7, 2), (1, 7, 3), (1, 7, 4), (1, 8, 2), (2, 7, 2)]
    assert all((d*a) % (6*h*h) for h, d, a in options)
    assert comb(6 - 1, 3) == 10
    # Maximize the costs subject to the tail counts at each order.
    for s in range(13):
        best = {0: 0}
        for j in range(s, 2, -1):
            updated = {}
            for used, total in best.items():
                for rows in range(s+2-j-used):
                    n = rows + used
                    cost = total + rows*comb(j-1, 2)
                    updated[n] = max(updated.get(n, 0), cost)
            best = updated
        assert max(best.values()) == comb(s, 3)
    assert comb(8, 3) == 56 < 67 < comb(9, 3)
    print("Degree cases", len(options), "order-eight cost", comb(8, 3))


def model(r, q, l):
    # A cyclic cover lambda^r = R of the parameter plane, branched on a
    # smooth curve of degree qr. R denotes its polynomial on the affine chart.
    # Over the ray the r groups are z^l = t + t^q lambda_i.
    z, t, R = sp.symbols("z t R")
    P = z**l - t
    L = sp.Poly(P**r - R*t**(q*r), z)
    m = r*l
    pg = sum(comb(j*q - 1, 2) for j in range(1, r))
    assert L.degree() == m and pg >= 67

    # Full-algebra Newton sums against independent sums over the r groups.
    coeff = L.all_coeffs()
    power = [sp.Integer(m)]
    for k in range(1, 2*m):
        val = sum(coeff[i]*power[k-i] for i in range(1, min(k, m+1)))
        if k <= m:
            val += k*coeff[k]
        power.append(-sp.expand(val))

    # The form with coefficient lambda^(-j) may be multiplied by a base
    # polynomial of degree <= jq-3. Its moment can start no earlier than jq.
    for j in range(1, r):
        if q*j < 3:
            continue
        f = sp.Poly(P**(r-j), z)
        denominator = R*t**(q*(r-j))
        moments = []
        for k in range(m):
            actual = sum(c*power[k+i] for (i,), c in f.terms())
            expected = 0
            if k % l == 0 and k//l >= j:
                expected = m*comb(k//l, j)*t**(k//l-j+q*j)
            assert sp.expand(actual-expected*denominator) == 0
            moments.append(expected)
        assert min(k for k, b in enumerate(moments) if b != 0) == l*j

        # Lagrange interpolation simultaneously at all conjugate roots.
        s = sp.Symbol("s")
        quotient = sp.div(L.as_expr()-L.as_expr().subs(z, s), z-s, z)[0]
        lhs = sum(c*moments[k] for (k,), c in sp.Poly(quotient, z).terms())
        rhs = f.as_expr().subs(z, s)*L.diff().as_expr().subs(z, s)
        rem = sp.rem(lhs*denominator-rhs, L.as_expr().subs(z, s), s)
        assert sp.expand(rem) == 0

    disc = sp.Poly(L.discriminant(), t)
    order = min(d[0] for (d, c) in disc.terms() if c != 0)
    assert order == m*q*(r-1) + r*(l-1) and order >= 9*m
    assert pg <= comb(order//m, 3)
    if q == l == 1:
        assert pg == comb(order//m, 3)
    print("Cover", (r, q, l), "geometric genus", pg, "discriminant order", order)


if __name__ == "__main__":
    bounds()
    for data in ((2, 14, 3), (6, 2, 2), (7, 2, 1), (10, 1, 1)):
        model(*data)
