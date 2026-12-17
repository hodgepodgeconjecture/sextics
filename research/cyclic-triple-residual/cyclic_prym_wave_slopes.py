"""Individual plane residues and the two leading coefficients.

Python 3.10+ with python-flint 0.9 and the dependencies of the wave replays.
Prepared with OpenAI Codex assistance.
"""
from flint import nmod_mat, nmod_poly

from cyclic_prym_wave_evolution import n, test
from cyclic_prym_wave_targets import d, jet, labels, u as t, x as X


def leading():
    nonzero = {}
    for e in labels:
        f = jet(e)
        assert all(i <= 2 and 2*i+j+k <= 5 and l == 0
                   for (k, _, _, i, j, l) in f)
        h = f.ring.from_dict({v: c for v, c in f.items()
                              if v[3] == 1 and v[0]+v[4] == 3})
        if h:
            nonzero[e] = h.coeff_wrt(f.ring.gens[3], 1)
    assert nonzero == {(1, 3, 1, 0, 0, 1): d*t**3,
                       (1, 1, 1, 2, 0, 1): d*t*X**2}
    print("Two coefficients on the 26 labels OK", flush=True)


def check(p):
    H, P, I, J, grad_i, grad_j, lifts, special = test(p, 1234)
    u, x, _, _ = H.context().gens()

    def poly(c):
        return nmod_poly(c, p)

    v = poly([0, 1])
    one, zero = poly([1]), poly([])
    slope = v**6+1

    def inv(a, mod=slope):
        g, h, _ = a.xgcd(mod)
        assert g == 1
        return h % mod

    def chart(g, degree):
        # s^degree g(v/s,1/s) as a polynomial in s with coefficients in v.
        r = [zero]*(degree+1)
        for (i, j, e, f), c in g.terms():
            assert e == f == 0 and i+j <= degree
            r[degree-i-j] += v**i*int(c)
        return r

    assert chart(I, 2)[0].gcd(slope) == 1
    j0, j1 = chart(J, 6)[:2]
    assert j0 == 27*8**2*slope
    # At the cusps I=0 gives u=-a(x)/b(x).
    def univar(h):
        assert all(i == e == f == 0 for i, _, e, f in h.to_dict())
        return poly([int(h[0, j, 0, 0]) for j in range(h.degrees()[1]+1)])

    a = univar(I.subs({"u": 0}))
    b = univar(I.derivative(0))
    result = univar(I.resultant(J, 0))
    assert result.degree() == 12 and result.gcd(result.derivative()) == 1
    c = -a*inv(b, result) % result

    # Restrict septics to the 12 cusps and to both slope jets with t=0.
    rows = []
    ds = -j1*inv(j0.derivative()) % slope
    for degree in range(8):
        for i in range(degree+1):
            j = degree-i
            cusp = c**i*v**j % result
            r, s = chart(u**i*x**j, 7)[:2]
            jet1 = (s+r.derivative()*ds) % slope
            rows.append([int(g[j]) for g, length in ((cusp, 12), (r % slope, 6),
                                                      (jet1, 6)) for j in range(length)])
    assert len(rows) == 36 and nmod_mat(rows, p).rank() == 23

    # Solve H=0 through s^6 over the full six-dimensional slope algebra.
    length = 7

    def mul(a, b):
        return [sum((a[j]*b[i-j] for j in range(i+1)), zero) % slope
                for i in range(length)]

    def powers(root):
        r = [[one]+[zero]*(length-1)]
        for _ in range(n+8):
            r.append(mul(r[-1], root))
        return r

    def expand(g, degree, tab):
        r = [zero]*length
        for (i, j, e, f), c in g.terms():
            shift = degree-i-j
            assert shift >= 0 and e == f == 0
            for h in range(length-shift):
                r[h+shift] += int(c)*tab[i][h]
        return [h % slope for h in r]

    root = [v]+[zero]*(length-1)
    hu = chart(H, n)[0].derivative() % slope
    inv_hu = inv(hu)
    for i in range(1, length):
        root[i] = -inv_hu*expand(H, n, powers(root))[i] % slope
    tab = powers(root)
    assert not any(expand(H, n, tab))
    pp = expand(P, 12, tab)
    assert not any(pp[:6])
    scale = -8*inv(3*hu*pp[6]) % slope

    def residue(field):
        vi = sum(a*b for a, b in zip(field, grad_i))
        vj = sum(a*b for a, b in zip(field, grad_j))
        numerator = expand(2*I*vj-3*J*vi, n+8, tab)
        assert not any(numerator[:5])
        return scale*numerator[5] % slope

    assert len(lifts) == 31
    for j, field in enumerate(lifts):
        a3 = v**(j-6) if 6 <= j <= 9 else zero
        assert residue(field) == a3*inv(162*8*v**5) % slope
    m = residue(special)
    assert m == inv(54*v**2)
    # Trace in the slope algebra uses six times the constant coefficient.
    assert [int((v**j*m % slope)[0])*6 % p for j in range(3)] == [
        0, 0, pow(9, -1, p)]
    print(p, "septic rank 23, all 31 pairs, six slopes, Ru^3 value", m, flush=True)


if __name__ == "__main__":
    leading()
    for prime in (1009, 1013):
        check(prime)
