"""Check the hypotheses and the branch cancellation identities for cyclic denominator descent."""
import sympy as sp

from octic_source_lift import A, F, axes, algebra


def verify():
    x0, _, x, *_ = axes
    assert int(algebra.record['q']) == 1
    assert A == axes[0]**3 * axes[3]**3
    assert all(m[2] % 3 == 0 for m, _ in sp.Poly(F, *axes).terms())
    assert F.subs(x, 0) != 0 and F.diff(x).subs(x, 0) == 0
    # The reduction at five is a smooth diagonal sextic in the five branch coordinates.
    branch = sp.Poly(7*F.subs(x, 0), *axes, modulus=5)
    assert branch == sp.Poly(7*sum(z**6 for z in axes if z != x), *axes, modulus=5)
    assert len(branch.terms()) == 5
    for z in axes:
        if z != x:
            assert branch.diff(z) == sp.Poly(42*z**5, *axes, modulus=5)

    # A separate known-source control on the actual sextic. The initial denominator
    # has branch restriction divisible by F(0), and its normal numerator has a
    # nonzero constant modulo x in the character-two case.
    source = x0*F.diff(x0) - F
    for weight in (1, 2):
        denominator = x**weight * (x0**(2-weight)*F + x**3*x0**(5-weight))
        changed = x**(weight+3)*x0**(5-weight)
        normal = F * (x*x*x0 if weight == 1 else x0**3)
        ns = [x0*denominator, 0, normal, 0, 0, 0]

        def remainder(d, fields):
            derivative = sum(v*F.diff(z) for v, z in zip(fields, axes, strict=True))
            divergence = sum(sp.diff(v, z) for v, z in zip(fields, axes, strict=True))
            transport = sum(v*d.diff(z) for v, z in zip(fields, axes, strict=True))
            cleared = source*d**2 - d*derivative + F*(d*divergence-transport)
            return sp.rem(cleared, F**2, x, expand=True)

        assert sp.expand(remainder(denominator, ns)) == 0
        assert sp.expand(remainder(changed, ns)) == 0
        if weight == 2:
            assert sp.expand(normal.subs(x, 0) - F.subs(x, 0)*x0**3) == 0
            ns[2] -= F*x0**3
        reduced = [sp.cancel(v/x**weight) for v in ns]
        assert all(not sp.denom(v).free_symbols for v in reduced)
        assert sp.expand(remainder(sp.cancel(changed/x**weight), reduced)) == 0
    print('Pinned target and smooth branch checked. Both cyclic cancellations pass the known-source controls.')


if __name__ == '__main__':
    verify()
