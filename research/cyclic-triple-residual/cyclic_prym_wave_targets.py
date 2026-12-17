"""Deform the proper surfaces and realize all 26 compact wave targets.

Python 3.10+, SymPy, NumPy, PyYAML and python-flint.
Prepared with OpenAI Codex assistance.
"""
import sympy as s
from sympy.polys.rings import ring

from cyclic_prym_wave_descent import cubic, disc, prime
from cyclic_prym_wave_system import exact, columns
from small_denominator_bound import monomials, polynomial, weight


S, x, z, a, R, u, t = ring("x z a R u t", s.QQ)
k = s.QQ(5, 7)
w = z*z-4
d = w-4*k*k*a
b = k*(R*w+u*x*(w+2*k))
labels = [e for e in monomials(6) if weight(e) == (1, 0, 1) and max(e) <= 4]


def weight_bound(f, bound):
    return all(2*i+j <= bound and l == 0 for (_, _, _, i, j, l) in f)


def split(e):
    p, q, f, g, _, i = e
    m = R**min(p, i)*u**q*x**g*t**(f//3)
    assert p-i in (0, 3, -3) and f in (1, 4)
    return tuple(m if p-i == c else S.zero for c in (0, 3, -3))


def jet(e):
    """The first variation of Q in the y = 1 chart."""
    p, q, f, g, _, i = e
    m = R**min(p, i)*u**q*x**g
    if p == i:
        return d*m if f == 1 else 2*a*b*m
    assert f == 1
    return k*m*(2 if p == i+3 else -z)*(u*x+2*a*k*(R+u*x))


def family():
    # Verify the universal bounds, including arbitrary cross terms.
    assert len(labels) == 26
    for e in labels:
        m, l, v = split(e)
        assert weight_bound(m.coeff_wrt(t, 0), 5)
        assert m.degree(t) <= 1 and weight_bound(m.coeff_wrt(t, 1), 2)
        assert weight_bound(l, 2) and weight_bound(v, 2)
        dot = w*m+k*(t+u*x)*(2*l-z*v)
        assert dot.degree(t) <= 1
        assert (d*dot.coeff_wrt(t, 0)+2*a*b*dot.coeff_wrt(t, 1)) == w*jet(e)
        for f in labels:
            _, ll, vv = split(f)
            assert weight_bound(l*ll-z*l*vv+v*vv, 4)
    assert all(max(2*i+j for _, _, _, i, j, _ in jet(e)) <= 5 for e in labels)
    print("All 26 velocities and 676 ordered quadratic terms OK")


def scaling():
    axes = U, V, T, X, Y, W = s.symbols("u0 v0 T x0 y0 w0")
    f = sum(s.Rational(q, 7)*s.prod(t0**j for t0, j in zip(axes, e))
            for e, q in polynomial.items())
    l = U**3+Y*(U*W+V*X)
    nine = s.Poly(s.cancel(T*(U*f.diff(U)-T*f.diff(T)+6*(T**6-l**2))/Y), *axes)
    assert len(nine.terms()) == 9 and set(nine.monoms()) <= set(labels)
    dot = sum(s.QQ.convert(c)*jet(e) for e, c in nine.terms())
    q = (d*(u**6+x**6+1-z*R**3+k*x*R**2+k*u*R)
         + k*k*((u*x)**2+a*(w*(R+u*x)**2+4*k*u*x*(R+u*x))))

    def velocity(g):
        return -3*z*g.diff(z)-6*(a+s.QQ(49, 25))*g.diff(a)

    assert dot == velocity(q)+R*q.diff(R)+6*q
    h = a**4*(1+4*a)**5
    assert (30*h+velocity(h))*25*a*(1+4*a) == -6*(400*a*a+1739*a+196)*h
    print("Nine-label lift and covariant divergence in the y = 1 chart OK")


def relative_rank():
    # Upper bound on the coefficient span, with scalars in the base field.
    exps = set()
    for e in labels:
        delta = jet(e)
        exps.update((i, j) for _, _, _, i, j, _ in delta)
        for j in (1, 3):
            g = delta.coeff_wrt(R, 0).coeff_wrt(u, j)
            f = delta.coeff_wrt(R, 1).coeff_wrt(u, j-1)
            assert 2*a*k*g == (1+2*a*k)*x*f
    assert exps == {(0, j) for j in range(5)} | {(1, j) for j in range(4)} | {(2, 0)}

    # Directly differentiate the discriminant by degree-four interpolation.
    _, v, alpha = ring("v alpha", s.GF(prime))
    p, denom, q = cubic(v, alpha, 1, 3, 5*pow(7, -1, prime))
    p = p.evaluate(1, 1)
    q = [f.evaluate(1, 1) for f in q]
    denom = int(denom.evaluate(1, 1).LC)
    v, = p.ring.gens
    assert p.degree() == 12 and p.gcd(p.diff(0)) == 1

    def image(delta):
        vals = [p.ring.zero]*4
        for (_, h, _, i, j, t0), c in delta.items():
            assert not t0
            coef = int(c.numerator)*pow(int(c.denominator), -1, prime) % prime
            vals[i] += v**j*coef*3**h

        def at(r):
            return disc(*(g+r*l for g, l in zip(q, vals)))

        return (8*(at(1)-at(-1))-(at(2)-at(-2)))*pow(12*denom, -1, prime)

    first = exact(p, 1)
    second = first+[image(jet(e)) for e in labels]
    third = second+[image(d*R*u**4)]
    ranks = [columns(col, 1).rank() for col in (first, second, third)]
    assert ranks == [3, 11, 12]
    print("Relative ranks including the exact columns modulo", prime, ranks)


if __name__ == "__main__":
    family()
    scaling()
    relative_rank()
