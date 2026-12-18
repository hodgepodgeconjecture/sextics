"""Ten moving points in the proper rank-ten system.

Python 3.10+, python-flint 0.9. Prepared with OpenAI Codex assistance.
"""
from flint import fmpq, fmpq_mat, fmpq_poly


def determinant():
    a, b, c = map(fmpq, (1, 2, 3))
    v = fmpq_poly([0, 1])
    i = a*a + 3*b*v
    j = 2*a**3 + 9*a*b*v + 27*(v**6 + c*v**2 + 1)
    p = (4*i**3 - j**2)/27
    q = p.derivative()
    assert p.degree() == 12 and p.gcd(q) == 1
    changes = [(12*i**2*di - 2*j*dj)/27 for di, dj in (
        (2*a, 6*a*a + 9*b*v), (3*v, 9*a*v), (0, 27*v*v))]
    h = v**10 + a*v**3 + b*v**2 + c

    def inverse(g):
        unit, u, _ = g.xgcd(h)
        assert unit == 1
        return u % h

    dh_inv = inverse(h.derivative())
    p_inv = inverse(p)
    zero = [0]*13
    rows = []
    for exact in (-q, 6*p-v*q, 12*v*p-v**2*q):
        assert exact.degree() <= 12
        x = [exact[r] for r in range(13)]
        rows.extend((x+zero+zero, zero+x+zero, zero+zero+x))

    # In the residue algebra interpret the same variable as the mark t.
    def moving(f, dh):
        speed = (-dh * dh_inv) % h
        logarithm = ((f + q*speed) * p_inv) % h
        quotient = [v*0 for _ in range(13)]
        for r in range(12, 0, -1):
            numerator = p[r]*logarithm - f[r] - q[r]*speed
            quotient[r-1] = (numerator + v*quotient[r]) % h
        assert not ((p[0]*logarithm - f[0] - q[0]*speed + v*quotient[0]) % h)
        return [[g[k] for g in quotient] for k in range(10)]

    def negative(x):
        return [-entry for entry in x]

    for x, y, z in zip(*(moving(f, dh)
                         for f, dh in zip(changes, (v**3, v**2, v**0)))):
        rows.extend((zero+z+negative(y), negative(z)+zero+x, y+negative(x)+zero))
    return fmpq_mat(rows).det()


if __name__ == "__main__":
    det = determinant()
    assert det
    for prime, expected in ((1009, 51), (1013, 301)):
        value = int(det.numerator)*pow(int(det.denominator), -1, prime) % prime
        assert value == expected
        print("Rank 39, determinant modulo", prime, value)
