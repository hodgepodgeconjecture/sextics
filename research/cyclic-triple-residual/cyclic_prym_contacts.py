"""Three contact orbits for the parity action on the protected sextic.

Python 3.10+, python-flint, NumPy, SymPy and PyYAML.
Prepared with OpenAI Codex assistance.
"""
from functools import lru_cache
from itertools import permutations
from math import comb, prod

from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly

from small_denominator_bound import monomials, polynomial

p = 1009
R = nmod_mpoly_ctx.get(("u", "v", "T", "b"), p, "deglex")
U, V, T, D = R.gens()
zero = R.constant(0)


def parts():
    G = zero
    for (i, j, r, x, y, w), c in polynomial.items():
        assert (x+y+w) % 2 == 0
        G += (c*(U+5)**i*(V+6)**j*(T+46)**r*2**y*3**w*(1+D)**((x+y+w)//2))
    F = [R.from_dict({e: int(c) for e, c in G.terms() if sum(e) == n}) for n in range(7)]
    assert sum(F, zero) == G and not F[0] and F[1]
    return F


@lru_cache(None)
def mon(n):
    return list(monomials(n, 4)) if n >= 0 else []


def add(a, b):
    return tuple(i+j for i, j in zip(a, b))


def unit(i, n):
    return nmod_mat([[int(l == i) for l in range(n)]], p)


def multiplication(fs, check_only=False):
    # Eliminate each degree against the preceding standard monomials.
    ds = [f.total_degree() for f in fs]
    N = prod(ds)
    red, basis = {}, []
    for h in range(sum(ds)-2):
        ids = {m: i for i, m in enumerate(mon(h))}
        entries = [(f, v) for f, d in zip(fs, ds) for v in mon(h-d)]
        if not entries:
            for m in ids:
                red[m] = unit(len(basis), N)
                basis.append(m)
            continue
        M = nmod_mat(len(entries), len(ids)+(0 if check_only else N), p)
        for i, (f, v) in enumerate(entries):
            lower = nmod_mat(1, N, p)
            for e, c in f.terms():
                w = add(e, v)
                if w in ids:
                    M[i, ids[w]] = c
                elif not check_only:
                    lower += red[w]*int(c)
            if not check_only:
                for j, c in enumerate(lower.entries()):
                    M[i, len(ids)+j] = c
        out, rank = M.rref()
        data = out.tolist()[:rank]
        piv = {next(j for j, c in enumerate(r) if c): i for i, r in enumerate(data)}
        assert all(j < len(ids) for j in piv)
        new = []
        for m, j in ids.items():
            if j not in piv:
                red[m] = unit(len(basis), N)
                basis.append(m)
                new.append(j)
        if not check_only:
            for m, j in ids.items():
                if j in piv:
                    row = data[piv[j]]
                    vals = row[len(ids):]
                    for l, z in enumerate(new):
                        vals[len(basis)-len(new)+l] = row[z]
                    red[m] = -nmod_mat([vals], p)
        if not new:
            break
    assert not new and len(basis) == N
    if not check_only:
        return [nmod_mat([red[add(e, f)].entries() for e in basis], p) for f in mon(1)[::-1]]


def separated(fs, origin, count):
    # Primitive element D on the residual set. Construct all coordinates
    # as polynomials of D and check the equations and Jacobian independently.
    X = multiplication(fs)
    N = X[3].nrows()
    assert N == origin+count
    h = X[3].charpoly()
    assert all(not h[j] for j in range(origin))
    g = h.right_shift(origin)
    assert g[0] and g.degree() == count and g.gcd(g.derivative()).degree() == 0
    start = unit(0, N)*(X[3]**origin)
    rows, power = [], start
    for i in range(count):
        rows.append(power.entries())
        power = power*X[3]
    B = nmod_mat(rows, p)
    coord = [start*Y for Y in X]
    eq = nmod_mat([row+[W[0, i] for W in coord]
                   for i, row in enumerate(B.transpose().tolist())], p)
    rref, rank = eq.rref()
    assert B.rank() == rank == count
    values = [nmod_poly([int(rref[i, j]) for i in range(count)], p)
              for j in range(count, count+4)]
    assert values[3] == nmod_poly([0, 1], p)

    @lru_cache(None)
    def monomial(e):
        P = nmod_poly([1], p)
        for y, i in zip(values, e):
            P = (P*y**i) % g
        return P

    def evaluate(f):
        return sum((monomial(e)*int(c) for e, c in f.terms()), nmod_poly([], p))

    assert all(not evaluate(f) for f in fs)
    jac = [[evaluate(f.derivative(i)) for i in range(4)] for f in fs]
    det = nmod_poly([], p)
    for perm in permutations(range(4)):
        invs = sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4))
        det += (-1)**invs*prod(row[i] for row, i in zip(jac, perm))
    assert det.gcd(g).degree() == 0
    return lambda f: evaluate(f).gcd(g).degree() == 0


def check(F, m, n, l, count):
    polars = [sum((comb(6-i, j)*F[i] for i in range(m, 7-j)), zero) for j in range(n)]
    fs = F[1:m]+polars
    if l == 2:
        fs += [F[2]**2-6*F[1]*F[2]-15*F[1]**2-4*F[1]*F[3]]
    good = separated(fs, 60 if l == 2 else 24, count)
    A = F[6]
    B = -3*F[1]-F[2] if l == 2 else (-1)**n*F[m]
    a = 2 if l == 2 else 1
    for f in (A, B, a*A+B, a*A-D*B, 1+D, D, 6*U-5*V):
        assert good(f)
    print(f"orders {m},{n},{l} directions {count}, simple with distinct valid marks")


def triangle(m, d):
    a, b, c = [i*i*j for i, j in zip(m, d)]
    discriminant = 4*a*b-(c-a-b)**2
    assert discriminant > 0
    print("squared lengths", (a, b, c), "discriminant", discriminant)


if __name__ == "__main__":
    pieces = parts()
    multiplication(pieces[1:5], True)
    multiplication(pieces[1:4]+[pieces[5]**2-4*pieces[4]*pieces[6]], True)
    for inputs in [(4, 1, 1, 12), (1, 4, 1, 336), (3, 2, 1, 36),
                   (2, 3, 1, 96), (1, 3, 2, 420)]:
        check(pieces, *inputs)
    triangle((4, 1, 1), (12, 336, 336))
    triangle((3, 2, 1), (36, 96, 420))
