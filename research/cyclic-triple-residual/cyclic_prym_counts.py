"""Independent finite-field evidence for the character and twist in cyclic-prym.md."""

from itertools import product

# Pairs in Z[zeta] with zeta^2 = zeta - 1.
POWERS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


def plus(u, v):
    return u[0]+v[0], u[1]+v[1]


def disc(p, n):
    return p**2-4*p**3-4*n+18*n*p-27*n**2


def check(q):
    gen = next(a for a in range(2, q) if len({pow(a, i, q) for i in range(q-1)}) == q-1)
    log = {pow(gen, i, q): i for i in range(q-1)}

    def value(x, power):
        return (0, 0) if not x % q else POWERS[power*log[x % q] % 6]

    squares = {i*i % q: i for i in range(q)}
    inv2 = pow(2, -1, q)
    twist = (-27*inv2**2) % q
    count = nonzero = 0
    # ell and -ell give isomorphic curves by T -> -T.
    for ell, m, n in product(range(1, (q+1)//2), range(q), range(1, q)):
        b = (m-(ell*inv2)**2) % q
        if not disc(b, n)*disc(m, n)*(27*n-1) % q:
            continue
        # At infinity use local parameter s/z on the elliptic quotient
        # and 1/p on the p-line. At m the primitive sum is zero.
        sc = value(-pow(n, -1, q), 2)
        sy = value((-4)**5, -1)
        for s in range(q):
            rad = ((s*ell)**2-4*(1+s+m*s**2+n*s**3)) % q
            if rad in squares:
                for rt in {squares[rad], -squares[rad]}:
                    sc = plus(sc, value((rt-ell*s)*inv2, 2))
            sy = plus(sy, value((s-b)*(s-m)**2*disc(s, n)**5, -1))
        a, b0 = value(twist, -1)
        assert sy == (a*sc[0]-b0*sc[1], a*sc[1]+b0*(sc[0]+sc[1]))
        count += 1
        nonzero += sc != (0, 0)
    return count, nonzero


if __name__ == "__main__":
    for prime in (7, 13, 19, 31, 37):
        print(prime, "smooth triples up to sign, nonzero sums:", check(prime))
