"""A moving weighted line, elliptic projection and residue check.

Run from a clean checkout with Python 3.10+, python-flint, SymPy,
NumPy and PyYAML. Prepared with OpenAI Codex assistance.
"""

from flint import nmod_mat, nmod_poly

from cyclic_prym_wave_targets import labels, jet

# p, z, a, s, c, r, b, det, c_s, derivative of r_2, S
SEEDS = [
    (13, 3, 1, 9, 5, [7, 0, 4], [11, 12, 7], 10, 9, 7, 8),
    (19, 3, 1, 1, 8, [13, 17, 11], [15, 6, 12], 9, 16, 3, 12),
]


def disc(l, m, n, o):
    return m*m*n*n-4*l*n**3-4*m**3*o+18*l*m*n*o-27*l*l*o*o


def check(seed):
    p, z, a, s, c, rr, bb, det, cs, dr, result = seed

    def inv(i):
        return pow(int(i), -1, p)

    def poly(row):
        return nmod_poly(row, p)

    t, r, b = poly([0, 1]), poly(rr), poly(bb)
    x = s*t+c
    k = 5*inv(7) % p
    w = z*z-4
    D = (w-4*a*k*k) % p
    assert (D*w*(w+k*k)*z*a*(1+4*a)) % p
    l = poly([-z])
    m = k*x+a*k*k*w*inv(D)
    n = (k+2*a*k*k*(w+2*k)*inv(D)*x)*t
    o = t**6+x**6+1+k*k*(1+a*(w+4*k))*inv(D)*x*x*t*t
    q = ((l*r+m)*r+n)*r+o
    assert q == b**3
    d = (3*l*r+2*m)*r+n
    dx = (k*r*r+2*a*k*k*(w+2*k)*inv(D)*r*t
          + 6*x**5+2*k*k*(1+a*(w+4*k))*inv(D)*x*t*t)
    matrix = [dx]+[f*t**i for f in (d, -3*b*b) for i in range(3)]
    jac = nmod_mat([[f[i] for i in range(7)] for f in matrix], p)
    assert int(jac.det()) == det != 0
    inverse = jac.inv()

    def implicit(v):
        assert v.degree() <= 6
        return -nmod_mat([[v[i] for i in range(7)]], p)*inverse

    assert int(implicit(dx*t)[0, 0]) == cs
    L = t+cs
    delta = disc(l, m, n, o)
    dd = delta.derivative()
    assert delta.degree() == 12 and delta.gcd(dd) == 1
    _, idd, _ = dd.xgcd(delta)
    assert idd*dd % delta == 1
    assert b.degree() == 2 and b.gcd(delta) == 1
    _, invd, _ = d.xgcd(b*b)
    assert invd*d % (b*b) == 1

    h = d*d-3*(3*l*r+m)*q
    j = 2*d*h-3*q*(d*(3*l*r+m)-9*l*q)
    assert j*j == 4*h**3-27*delta*q**2
    assert h.gcd(delta) == 1
    # The leading terms at the constant point R = infinity.
    i0 = m*m-3*l*n
    j0 = -(2*m**3-9*l*m*n+27*l*l*o)
    assert j0*j0 == 4*i0**3-27*delta*l*l

    def differential(B, H, J):
        g, rem = divmod(B*delta*H.derivative()-2*B.derivative()*H*delta
                        - B*H*dd*inv(3), J)
        assert not rem and g.degree() <= 8
        return g

    g = differential(b, h, j)
    # Constant nonzero factor from the chosen cube root omitted.
    g0 = differential(poly([1]), i0, j0)

    def trace(f):
        return sum(int(((f % delta)*t**i % delta)[i]) for i in range(12)) % p

    def velocity(e):
        # Use the independently checked deformation of the original sextic.
        qdot = [poly([]) for _ in range(3)]
        for (ix, iz, ia, ir, it, last), mult in jet(e).items():
            assert last == 0 and ix+it+2*ir <= 5
            h0 = (int(mult.numerator)*inv(mult.denominator)*inv(D)
                  * z**iz*a**ia) % p
            qdot[ir] += h0*x**ix*t**it
        return qdot

    for e in labels:
        do, dn, dm = velocity(e)
        v = do+dn*r+dm*r*r
        # Interpolate the degree-at-most-four discriminant in epsilon.
        dot = poly([])
        for i in (1, 2):
            diff = disc(l, m+i*dm, n+i*dn, o+i*do)-disc(l, m-i*dm, n-i*dn, o-i*do)
            dot += diff*(8 if i == 1 else -1)*inv(12)
        assert dot.degree() <= 11
        value = trace(L*g*dot*idd**2)
        assert trace(L*g0*dot*idd**2) == 0
        # Sum of the residues at b = 0, including a multiple root.
        rem = (L*v*invd) % (b*b)
        assert value == int(rem[3]*inv(3*bb[2]**2))
        last = int(implicit(v)[0, 3])
        assert value == (-last*inv(3*bb[2]**2)) % p
        if e == (0, 4, 1, 1, 0, 0):
            assert v == x*t**4
            assert last == dr and value == result != 0
    assert len(labels) == 26 and (0, 4, 1, 1, 0, 0) in labels
    print(f"p={p} det={det} c_s={cs} dot_r2={dr} S={result}, all 26 residues OK")


if __name__ == "__main__":
    for seed in SEEDS:
        check(seed)
