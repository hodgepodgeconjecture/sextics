"""Check critical points on the weighted-line families.

Uses polynomial interpolation on straight lines in the coefficient space
and a separate implicit solve for the 26 variations.
Prepared with OpenAI Codex assistance.
"""

from flint import nmod_mat, nmod_poly

from cyclic_prym_wave_lines import disc
from cyclic_prym_wave_targets import jet, labels


# p, z, a, s, c, r, b, det, c_s, r_2,a, Hessian entries, r_2 variation
SEEDS = [
    (23, 11, 0, 17, 19, [2, 4, 2], [13, 20, 15], 17, 3, 18, (16, 8, 0), 21),
    (29, 3, 7, 25, 1, [24, 18, 19], [25, 13, 27], 25, 19, 1, (8, 23, 25), 22),
]


def check(seed):
    p, z, a, s, c, rr, bb, det, cs, ra, hess, dr = seed

    def inv(i):
        return pow(int(i), -1, p)

    def poly(v):
        return nmod_poly(v, p)

    def mat(v):
        return nmod_mat(v, p)

    def row(f):
        assert f.degree() <= 6
        return [int(f[i]) for i in range(7)]

    def ints(v):
        return [int(i) for i in v.entries()]

    k = 5*inv(7) % p
    w = (z*z-4) % p
    D = (w-4*a*k*k) % p
    n0 = (1+s**6) % p
    r2 = rr[2]
    assert z*w*(w+k*k)*D*n0*r2*bb[2]*(a*k*k+1) % p
    assert a == 0 or (4*a+1) % p == 0
    t = poly([0, 1])
    r, b = poly(rr), poly(bb)
    x = c+s*t
    l = poly([-z])
    m = k*x+a*k*k*w*inv(D)
    n = (k+2*a*k*k*(w+2*k)*inv(D)*x)*t
    o = t**6+x**6+1+k*k*(1+a*(w+4*k))*inv(D)*x*x*t*t
    q = ((l*r+m)*r+n)*r+o
    assert q == b**3
    d = (3*l*r+2*m)*r+n
    delta = disc(l, m, n, o)
    h = d*d-3*(3*l*r+m)*q
    assert delta.degree() == 12 and delta.gcd(delta.derivative()) == 1
    assert b.gcd(d) == b.gcd(delta) == h.gcd(delta) == 1
    f = (k*r*r+2*a*k*k*(w+2*k)*inv(D)*r*t+6*x**5
         + 2*k*k*(1+a*(w+4*k))*inv(D)*x*t*t)
    jac = mat([row(g) for g in [f]+[g*t**i for g in (d, -3*b*b)
                                     for i in range(3)]])
    assert int(jac.det()) == det
    ji = jac.inv()

    # A second description with polynomial equations, including the
    # constant-level test for p_0 cubed. Degrees on affine lines are <= 8.
    level = z*r2**3*inv(n0) % p
    origin = [s, z, a, c]+rr+bb

    def equations(pt):
        S, Z, A, C = pt[:4]
        X, R, B = C+S*t, poly(pt[4:7]), poly(pt[7:])
        W = Z*Z-4
        L = W-4*A*k*k
        e = t**6+X**6+1-Z*R**3+k*X*R**2+k*t*R-B**3
        g = e*L+k*k*((X*t)**2+A*(W*(R+X*t)**2+4*k*X*t*(R+X*t)))
        return row(g)+[(Z*pt[6]**3-level*(1+S**6)) % p]

    assert equations(origin) == [0]*8
    vand = mat([[pow(i, j, p) for j in range(9)] for i in range(9)]).inv()

    def interpolate(vec):
        def at(i):
            return [(u+i*v) % p for u, v in zip(origin, vec)]
        co = vand*mat([equations(at(i)) for i in range(9)])
        assert mat([[pow(10, j, p) for j in range(9)]])*co == mat([equations(at(10))])
        return co.tolist()

    grad = mat([interpolate([int(i == j) for j in range(10)])[1]
                for i in range(10)])
    assert mat([u[:7] for u in grad.tolist()[3:]]) == D*jac

    def directional(v):
        v1 = v+ints(-mat([v])*mat([u[:7] for u in grad.tolist()[:3]])*ji*inv(D))
        co = interpolate(v1)
        assert not any(co[1][:7])
        v2 = [0]*3+ints(-mat([co[2][:7]])*ji*inv(D))
        second = mat([v2])*grad+mat([co[2]])
        assert not any(second.tolist()[0][:7])
        scale = inv(3*z*r2*r2)
        return v1, int(co[1][7])*scale % p, 2*int(second[0, 7])*scale % p

    vs, fs, hss = directional([1, 0, 0])
    vz, fz, hzz = directional([0, 1, 0])
    va, fa, _ = directional([0, 0, 1])
    _, _, hsum = directional([1, 1, 0])
    hsz = (hsum-hss-hzz)*inv(2) % p
    assert (fs, fz, fa) == (0, 0, ra)
    assert (hss, hsz, hzz) == hess
    dh = (hss*hzz-hsz**2) % p
    assert dh*ra % p
    assert vs[3] == cs and (3*z*vz[6]+r2) % p == 0 and va[6] == ra

    def implicit(v):
        return ints(-mat([row(v)])*ji)

    assert implicit(t*f) == vs[3:]
    assert implicit(x*t**4)[3] == dr != 0
    # Direct polynomial perturbations of all labels using the protected jet.
    out = {}
    for label in labels:
        vel = poly([])
        for (ix, iz, ia, ir, it, last), mult in jet(label).items():
            assert last == 0
            g = int(mult.numerator)*inv(mult.denominator)*inv(D)*z**iz*a**ia
            vel += (g % p)*x**ix*t**it*r**ir
        out[label] = implicit(vel)[3]
    assert len(out) == 26 and out[0, 4, 1, 1, 0, 0] == dr
    dot = (-3*z*vz[6]-6*(a+inv(k*k))*va[6]-r2) % p
    assert dot == (-6*(a+inv(k*k))*ra) % p != 0
    # The nine coefficients obtained directly from the sextic identity.
    weights = {
        (1, 0, 4, 0, 0, 1): -2*k, (0, 1, 4, 1, 0, 0): -3*k,
        (3, 1, 1, 1, 0, 0): 3*k-12, (2, 0, 1, 1, 0, 2): 2*k,
        (1, 1, 1, 0, 2, 1): k, (4, 0, 1, 0, 0, 1): -12,
        (2, 0, 1, 0, 1, 2): -6, (1, 1, 1, 1, 1, 1): -12,
        (0, 2, 1, 2, 1, 0): -6,
    }
    assert sum(g*out[e] for e, g in weights.items()) % p == dot
    print(p, "det", det, "Hessian det", dh, "r_2,a", ra, "N9", dot, "xt^4", dr)


if __name__ == "__main__":
    for seed in SEEDS:
        check(seed)
