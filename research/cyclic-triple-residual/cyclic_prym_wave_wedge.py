"""Moving points generating the full adjoint images in both wave tests.

Python 3.10+, SymPy, NumPy, PyYAML and python-flint.
Prepared with OpenAI Codex assistance.
"""
from itertools import combinations_with_replacement

from flint import nmod_mat, nmod_poly

import cyclic_prym_wave as nine
import cyclic_prym_wave_seven as seven

prime = 1009
v = nmod_poly([0, 1], prime)


def at_nine(g):
    h = nine.at(g)
    return nmod_poly([int(h.get((j,), 0)) for j in range(h.degree()+1)], prime)


def rows(polys):
    assert all(g.degree() <= 24 for g in polys)
    return nmod_mat([[int(g[j]) for j in range(25)] for g in polys], prime)


def connection(rank):
    if rank == 7:
        w, at = seven, seven.at
        slots, other = w.slots, w.elliptic()
    else:
        w, at = nine, at_nine
        slots = [t for n in range(3)
                 for t in combinations_with_replacement(range(3), n)
                 if t != (1, 1)]
        other = [at(w.H)]
    assert len(slots) == rank
    p = at(w.p)
    assert p.degree() == 12 and p.gcd(p.derivative()) == 1
    derivs = [at(w.p.diff(i)) for i in w.base]
    basis = [6*(v**i).derivative()*p-7*v**i*p.derivative() for i in range(15)]
    basis += [at(w.jet(t))*p**(2-len(t))/6**len(t) for t in slots]
    basis += [p*h for h in other]
    inverse = rows(basis).inv()

    def one(t, velocity):
        # Coefficients after removing Y_t. No roots are needed.
        assert p(t)
        polys = []
        for dp, dt in zip(derivs, velocity):
            total = dp+p.derivative()*dt
            h, rem = divmod(p*total(t)/p(t)-total, v-t)
            assert not rem and h.degree() <= 11
            polys.append(h*p/6)
        coords = rows(polys)*inverse
        return [[int(coords[j, i]) for i in range(15, 15+rank)]
                for j in range(3)]

    return one


def test(rank, values, expected):
    one = connection(rank)
    points = []
    for i in range(rank):
        velocity = (1, i+1, (i+1)**2)
        t = i+sum(x*y for x, y in zip(velocity, values))
        points.append(one(t, velocity))
    A, B, C = [nmod_mat([[m[j][i] for m in points] for i in range(rank)], prime)
               for j in range(3)]
    U, V = A.inv()*B, A.inv()*C
    zero = A-A
    # Columns are grouped by the coordinate of the input one-forms.
    blocks = [[zero, -C, B], [C, zero, -A], [-B, A, zero]]
    wedge = nmod_mat([sum((list(row) for row in triple), [])
                      for block in blocks for triple in zip(*(h.tolist() for h in block))],
                     prime)
    checks = tuple(int(m.det()) for m in (A, B, C, U*V-V*U, wedge))
    assert checks == expected and all(checks)
    assert wedge.nrows() == 3*rank and checks[4] == checks[0]**3*checks[3] % prime
    print("Rank", rank, "three directions, commutator and wedge", checks)


if __name__ == "__main__":
    test(9, (1, 2, 3), (705, 625, 119, 477, 406))
    test(7, (8, 5, 3), (365, 880, 350, 151, 66))
