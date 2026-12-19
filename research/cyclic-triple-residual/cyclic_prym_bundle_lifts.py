"""Check a normal cubic lift and the projected tangent forms over Q.

Python 3.10+, python-flint 0.9. Prepared with OpenAI Codex assistance.
"""

from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product

from flint import fmpq as Q, fmpq_mat as Matrix

variables = "uvxyw"
indices = range(10)
tail = tuple(range(5, 10))
Z = [a * 3 for a in variables] + ["uwx", "uwy", "vvy", "vxy", "vyy"]


def mon(*words):
    return "".join(sorted("".join(words)))


def basis(d):
    return [mon(*w) for w in combinations_with_replacement(variables, d)]


def add(row, key, value):
    a = row.get(key, 0) + value
    if a:
        row[key] = a
    else:
        row.pop(key, None)


A = Matrix(10, 10)
for i in range(5):
    A[i, i] = 35
for i, j, k in [
    (0, 8, 25),
    (5, 6, 25),
    (6, 9, 25),
    (1, 3, 70),
    (7, 9, -70),
    (3, 7, 3),
    (9, 9, -3),
    (5, 9, 2),
    (6, 8, -2),
]:
    A[i, j] = A[j, i] = Q(k, 1 if i == j else 2)
N = A.inv()
ell = {5: "x", 6: "y"}
m = {7: "v", 8: "x", 9: "y"}
b = {
    (tuple(i for i in tail if i not in (r, s)), mon(x, y)): (-1) ** (r + s - 1)
    for r, x in ell.items()
    for s, y in m.items()
}
d = Matrix([[Q(25, 2) if i in (0, 6, 8) else 0] for i in indices])


@cache
def minor(I, J):
    return Matrix([[N[i, j] for j in J] for i in I]).det()


def contract(I):
    for k, i in enumerate(I):
        yield I[:k] + I[k + 1 :], i, (-1) ** k


def check_jet():
    M = {}
    for i, j in product(indices, repeat=2):
        add(M, mon(Z[i], Z[j]), A[i, j])
    assert M == {
        **{x * 6: 35 for x in variables},
        **{mon(t): 25 for t in ("uuuvxy", "uuxyww", "uvyyyw")},
    }
    assert {mon(Z[i]): d[i, 0] for i in indices if d[i, 0]} == {
        mon(t): Q(25, 2) for t in ("uuu", "uwy", "vxy")
    }
    delta = {}
    deg4 = {}
    n = {}
    for (I, w), r in b.items():
        for J, i, f in contract(I):
            add(delta, (J, mon(w, Z[i])), r * f)
            add(deg4, (J, w), r * f * (N * d)[i, 0])
        for (J, v), s in b.items():
            add(n, mon(w, v), r * s * minor(I, J))
    assert not delta
    assert n == {"vvxy": Q(-2800, 390513)}
    assert mon("x", Z[7]) == "vvxy"
    assert all(not N[i, 7] for i in (0, *tail))
    assert deg4 and (d.transpose() * N * d)[0, 0] == Q(-3962375, 390513)
    print("Norm", n["vvxy"], "fourth coefficient terms", len(deg4))
    return n["vvxy"]


def reduce_row(pivots, row):
    # Use later variables first, so restrictions on dZ appear separately.
    v = dict(row)
    while v:
        i = max(v)
        if i not in pivots:
            pivots[i] = {k: Q(c) / v[i] for k, c in v.items()}
            return
        a = v[i]
        for k, c in pivots[i].items():
            add(v, k, -a * c)


def tangent_ranks(pivots):
    free = [i for i in range(350) if i not in pivots]
    n = len(free)
    images = []
    for i in range(350):
        if i not in pivots:
            images.append({free.index(i): Q(1)})
        else:
            v = {}
            for j, a in pivots[i].items():
                if j == i:
                    continue
                for k, h in images[j].items():
                    add(v, k, -a * h)
            images.append(v)

    def evaluate(linear):
        values = defaultdict(dict)
        for i, t in linear.items():
            for (j, u), index in dz.items():
                if A[i, j]:
                    for k, c in images[index].items():
                        add(values[mon(t, u)], k, c * A[i, j])
        return values

    C, D = evaluate(ell), evaluate(m)
    top = mon(variables * 2)
    ranks = []
    for h in ("uw", "vx", "vy"):
        P = Matrix(n, n)
        for u, V in C.items():
            for v, W in D.items():
                if mon(h, u, v) == top:
                    for i, r in V.items():
                        for j, s in W.items():
                            P[i, j] += r * s
        ranks.append((P - P.transpose()).rank())
    return n, ranks


dz = {(j, t): index for index, (j, t) in enumerate(product(indices, basis(3)))}
db = {
    (J, u): index
    for index, (J, u) in enumerate(product(combinations(indices, 3), basis(2)), len(dz))
}
dc = {
    (j, t): index for index, (j, t) in enumerate(product(indices, variables), len(dz) + len(db))
}


def run():
    c = check_jet()  # 8c has component c*x at index 7
    R0, R1, R2 = (defaultdict(dict) for _ in range(3))
    for (j, t), k in dz.items():
        for i in indices:
            add(R0[mon(t, Z[i])], k, A[i, j])
        for (I, w), r in b.items():
            for J, i, s in contract(I):
                if i == j:
                    add(R1[J, mon(t, w)], k, s * r)
        if j == 7:
            add(R2[mon(t, "x")], k, c)
    for (J, u), k in db.items():
        for I, i, s in contract(J):
            add(R1[I, mon(u, Z[i])], k, s)
        for (I, w), r in b.items():
            add(R2[mon(u, w)], k, -2 * r * minor(I, J))
    for (j, t), k in dc.items():
        add(R2[mon(t, Z[j])], k, Q(1))
    pivots = {}
    for e, R in enumerate([R0, R1, R2]):
        for row in R.values():
            reduce_row(pivots, row)
        print(e, len(pivots), tangent_ranks(pivots))


if __name__ == "__main__":
    run()
