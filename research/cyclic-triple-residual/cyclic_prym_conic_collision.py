"""Exact collision on two framed lines. Prepared with OpenAI Codex assistance."""

from cyclic_prym_conic_marks import P, det, equations, matrix, poly, s


def main():
    p = (1, 9, 5, 8, 10)
    d = (8, 1, 2, 1, 6)
    e = (3, 3, 8, 8, 7)
    c = 2
    assert P == 11 and matrix([p, d, e]).rank() == 3
    z = 1 + (s+c)**3
    assert int(z[0]) == 9
    systems, rows = [], []
    for j, direction in enumerate((d, e)):
        h = [poly([i, k]) for i, k in zip(p, direction)]
        f, C, grad = equations(h, z)
        assert f.is_zero() and C.degree() == 3 and int(C[0]) == 10
        assert C.gcd(z).degree() == C.gcd(C.derivative()).degree() == 0
        systems.append((h, C, grad))
        slope = [s*n for n in grad]
        zeros = [poly([])]*5
        jets = grad + (zeros + slope if j else slope + zeros) + [z.derivative()*C]
        if j:
            assert [v[0] for v in jets] == rows[0]
        rows += [[v[i] for v in jets] for i in range(j, 7)]

    minor = matrix([r[2:15] for r in rows])
    assert int(minor.det()) == 6
    changes = -minor.inv()*matrix([r[:2]+r[15:] for r in rows])
    dp = [[int(i == j) for i in range(2)] +
          [int(changes[i, j]) for i in range(3)] for j in range(3)]
    endpoint = matrix([p] + dp + [[i+k for i, k in zip(d, e)]]).det()
    assert int(endpoint) == 8
    print("Minor and endpoint", minor.det(), endpoint)

    # Compute the full volume identity on each component at fixed r.
    # Cross-check the middle coefficient by the sum over the three roots.
    values = []
    for j, (h, C, grad) in enumerate(systems):
        tangent = []
        for k in range(3):
            h_k = [poly([dp[k][i] - (k == 2)*int(h[i][1]),
                         int(changes[3+5*j+i, k])]) for i in range(5)]
            assert sum(u*v for u, v in zip(h_k, grad)).is_zero()
            tangent.append(h_k)
        volume = det([h, [v.derivative() for v in h]] + tangent)
        scale = volume[0] / C[0]
        assert volume == C*scale and int(scale) == (1, 7)[j]
        _, inv, _ = z.derivative().xgcd(z)
        result = []
        for a, b in ((0, 4), (1, 2), (1, 3)):
            q = h[a]*h[b]
            middle = q(-c+1)-q(-c)-q[2]
            w = (q*inv**2) % z
            trace = sum(((w*s**k) % z)[k] for k in range(3))
            assert middle == -3*trace
            result.append(int(scale*middle))
        values.append(result)
        print("Volume and row", scale, result)
    both = [(a+b) % P for a, b in zip(*values)]
    assert values == [[4, 4, 2], [1, 3, 0]] and both == [5, 7, 2]
    print("Sum", both)


if __name__ == "__main__":
    main()
