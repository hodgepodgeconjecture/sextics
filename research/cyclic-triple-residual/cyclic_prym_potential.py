"""Moving endpoints in the triangle calculation. Prepared with OpenAI Codex assistance."""
from sympy import Matrix, Rational, cancel, diff, expand, factor, symbols

from cyclic_prym_triangle import elimination, gradients


def sheets():
    # The roots are z and b. Velocities along the weight keep t fixed.
    z, b, t, k, u, v, s, a, w = symbols("z b t k u v s a w")
    tr, ts, te = symbols("tr ts te")
    dr, ds, de = (Matrix.eye(3)[:, i] for i in range(3))
    dt = Matrix([tr, ts, te])
    dm = de+t*ds
    ell = -z-b
    y = u+ell*v/2
    total = 0
    for root, other in [(z, b), (b, z)]:
        dz = -(root*dr+dm)/(root-other)
        # i_delta Omega = 3 h^2 sigma. Terms proportional to dt drop out.
        delta = (-u*dz+v*dm/2).cross(dt).applyfunc(cancel)
        assert cancel(delta.dot(dt)) == 0
        j = cancel(dz.dot(delta)/root)
        g = w-other
        dg = delta[0]+root*j+j*w
        lin = k*w+a+t+s-(a+t)/(a**2*t**2)
        dl = k*j*w+delta[1]
        total += (j*g+dg)*lin-g*dl
    c = tr+k*ts/2+(ell-k*t)*te/2
    assert cancel(total-(-y*tr+(y*te-v*c)*w)) == 0

    # Closure of the two weights before pulling back the endpoint.
    ul, um, vl = symbols("ul um vl")
    coeff = (ul-z*um+(z-b)*vl/2+v/3)/(z-b)
    assert cancel(coeff.subs({um: vl, ul: -ell*vl/2-v/3})) == 0
    print("Both polynomial coefficients and the two closed weights")


def endpoint():
    # Total derivatives in r,e of the endpoint values.
    v, y, vl, vm, yt, vt, r, ell, k = symbols("v y vl vm yt vt r ell k")
    tr, ts, te, trr, trs, tre = symbols("tr ts te trr trs tre")
    ct = tr+k*ts/2+r*te/2
    crt = trr+k*trs/2+r*tre/2
    # A=-y R t, B=y D t-v C t
    da = -(vl+ell*vm/2+yt*te)*tr-y*tre
    rb = (v/6+yt*tr)*te+y*tre-(vl+vt*tr)*ct-v*(crt+te/2)
    boundary = v*(crt+te/3)+vl*ct+(vl+ell*vm/2)*tr+vt*tr*ct
    assert expand(da+rb+boundary) == 0
    # At pole one the jet columns only change by nonzero scalars.
    rank = elimination(gradients(3) + [
        simple_jet(word)
        for word in ("", "D", "S", "R", "DD", "SD", "SS", "RD")])[0]
    assert rank == 36
    print("Endpoint identity and simple-pole rank", rank)


def simple_jet(word):
    from cyclic_prym_triangle import F, a, mons, values, w
    from sympy import Poly
    power = 2-len(word)
    f = Poly((a**2*F.subs(values))**power, a, w)
    return [f.coeff_monomial((i-1-word.count("S")+2*power, j-word.count("R")))
            if min(i-1-word.count("S")+2*power, j-word.count("R")) >= 0 else 0
            for i, j in mons(3)]


def coupled():
    h, t, s, r, k = symbols("h t s r k")
    p = -(s+k*h**3)/(1-h**-4)
    e = -r*h**3-h**6+h**2+h**-2-p**2/h**4
    g = t**2-p*t+h**2
    f = t**4+(s+k*h**3)*t**3+(e+h**6+r*h**3)*t**2+1
    assert cancel(f-g*(t**2+p*t/h**4+h**-2)) == 0
    # Treat the two positions as t and h^2/t.
    assert diff(t, t)/t + diff(h**2/t, t)/(h**2/t) == 0
    assert cancel(diff(h**2/t, h)/(h**2/t)-2/h) == 0
    point = {k: Rational(5, 7), r: 2, s: 3, h: 2}
    slope = diff(e, h).subs(point)
    assert slope and (p**2-4*h**2).subs(point)
    value = (2*h/(3*diff(e, h))).subs(point)
    assert value != 0
    print("Two coupled positions, scalar at sample", factor(value))


if __name__ == "__main__":
    sheets()
    endpoint()
    coupled()
