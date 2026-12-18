"""Fourth-order motions with seven independent ambient coefficients.

Python 3.10+, python-flint 0.9 and NumPy. The last two tests use complex
ball arithmetic. Prepared with OpenAI Codex assistance.
"""

from itertools import combinations_with_replacement

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq_mat, nmod_mat

from cyclic_prym_cone import FIRST, SECOND


# Approximate input only. The order is H, G, then coefficients of B
# multiplying v, x, y in increasing motion degree and increasing s2 degree.
SEED = [
    (-2.32708257186919, -0.903973772802804),
    (-2.02178882896347, -4.3729216748612),
    (2.10968303807506, -1.55823091250042),
    (2.39221467707092, 2.2074720633818),
    (3.43715410519829, 6.61470191314865),
    (1.4565936939561, -1.83378555112312),
    (2.86288726747676, 1.05912562751249),
    (0.706978128066499, 2.36936133987325),
    (-2.67611123399936, 6.47745230113809),
    (-4.8254338657914, -1.86807457990041),
    (0.910564233561343, 0.452719298701408),
    (-6.45645956238924, -0.828172856642337),
    (0.274684603774269, 0.076474484876281),
    (0.0588284523410635, 0.0893438715040704),
    (0.770782276537589, 0.0983579621447639),
    (-0.23283478524714, 0.201095999732856),
    (0.996963580570102, -1.41000107846485),
    (-1.09119093166041, 0.0492960176593301),
    (-0.190316730188378, -1.11589934395239),
    (-2.24626579796929, -0.394413571327254),
    (-0.391215197452345, -0.308215790906213),
    (-3.1398097579249, -3.05641335310686),
    (-0.885563004802092, 0.527432800887576),
    (1.29136550116465, -0.427723850055686),
    (0.654959372603243, -0.26090102503843),
    (0.36607129005889, -0.15520194890979),
    (0.0317320430350129, 0.00148421073773396),
    (0.0140312826793825, -0.0700414518403639),
    (-0.05898044130015, -0.0665691452501258),
    (0.0871867367921379, -0.117386224533493),
    (-0.0605033464401271, 0.0190587820213687),
    (-0.00565689479277284, -0.0183985632644311),
    (-0.315133429679804, 0.104048172556842),
    (-0.180084391395693, 0.0966311009139877),
    (-0.970617054768329, 0.122324441923671),
    (-0.0681135356256882, 0.050309236619296),
    (-0.657017981201058, 0.198515140710819),
    (1, 0),
    (1, 0),
    (0.135223894547043, -0.857926973428096),
    (0.975354286970356, -0.0948408121420129),
    (-0.524900040460792, -0.509665586665476),
    (-0.586247060960771, -1.01223616211877),
    (0.750675574182981, -0.849409477667417),
    (-0.888085075868937, -0.556321246646499),
    (-1.37048254760818, -0.0786571689586661),
    (-0.837179542483982, 2.89650289951997),
    (1.60858437911075, 5.47456223379335),
    (1.71237564093973, 0.564147167391403),
    (2.13167787868966, 1.04152246307038),
    (2.20272677328757, 2.46773405520252),
    (0.2512125895817, 0.278676813552769),
    (0.470820557748988, -0.37067764953958),
    (0.105452704841583, 0.0212615967288054),
    (2.50124288819743, -0.790680820200327),
    (0.842746807477847, 4.06724129470609),
    (1.73031533698803, 3.79115434750906),
    (0.349787295458837, -1.48606550602538),
    (-4.36682364133361, 0.832088818653036),
]


def monomials(d, n=3):
    return [tuple(m.count(i) for i in range(n))
            for m in combinations_with_replacement(range(n), d)]


MOTIONS = [m for d in range(5) for m in monomials(d, 2)]
ZERO = (0,)*6
ONE = {ZERO: 1}


# Keys are exponents of t, s1, s2, v, x, y. All computations are
# modulo t^3 and modulo (s1,s2)^5.
def term(v, x, y):
    return {(0, 0, 0, v, x, y): 1}


def plus(*polys):
    out = {}
    for f in polys:
        for m, c in f.items():
            out[m] = out.get(m, 0)+c
    return {m: c for m, c in out.items() if not (c == 0)}


def scale(t, f):
    return {m: c*t for m, c in f.items()}


def mul(f, g):
    h = {}
    for (t, a, b, i, j, k), c in f.items():
        for (u, l, m, r, s, w), d in g.items():
            if t+u < 3 and a+b+l+m < 5:
                e = t+u, a+l, b+m, i+r, j+s, k+w
                h[e] = h.get(e, 0)+c*d
    return h


def powers(f):
    z = [ONE]
    for _ in range(4):
        z.append(mul(z[-1], f))
    return z


def pivots(M):
    R, r = nmod_mat(M, 1009).rref()
    return [next(i for i, u in enumerate(row) if u) for row in R.tolist()[:r]]


def difference(r, m):
    return tuple(a-b for a, b in zip(r, m, strict=True))


class System:
    def __init__(self):
        # Slot numbers 0 through 4 mean V, B, D, f, g. Slots 5 through
        # 41 are individual ambient coefficients, common to the whole jet.
        v, x = term(1, 0, 0), term(0, 1, 0)
        D = plus(term(3, 0, 0), scale(6, term(1, 2, 0)), scale(-2, term(1, 0, 2)))
        f = plus(term(0, 3, 0), scale(3, term(0, 1, 2)), scale(6, term(2, 1, 0)))
        g = plus(term(0, 0, 3), scale(3, term(0, 2, 1)), scale(-2, term(2, 0, 1)))
        self.base = [v, x, D, f, g]
        self.constant = plus(term(6, 0, 0), term(0, 6, 0), scale(15, term(0, 4, 2)),
                             scale(15, term(0, 2, 4)), term(0, 0, 6))
        self.fixed = [(0, (0, 1, 0, 0, 1, 0)), (0, (0, 0, 1, 0, 0, 1))]
        plane = [(1, (0, a, b, *m)) for i, m in enumerate(monomials(1))
                 for a, b in MOTIONS if (a+b) % 2 == (i == 0) and a+b > 0]
        self.inputs = [(5+i, ZERO) for i in range(37)]+plane
        self.slots, self.rows, self.tables = [], [], []

        P, Z = self.evaluate({}, True, central=True)
        assert not P
        for e in range(3):
            # Linear corrections at a given t-degree and motion monomial.
            columns = []
            if e == 0:
                columns.append((0, (1, 0, 0)))
            if e == 1:
                columns.extend([(i, (0, 0, 0)) for i in (0, 1)])
            columns.extend((i, m) for i in range(2, 5) for m in monomials(3-e))
            targets = monomials(6-e)
            M = [[Z[i].get((0, 0, 0, *difference(m, n)), 0) for i, n in columns]
                 for m in targets]
            ic = pivots(M)
            ir = pivots([[r[i] for r in M] for i in ic])
            assert len(ic) == [28, 20, 9][e]
            left = fmpq_mat([[M[j][i] for i in ic] for j in ir]).inv().tolist()
            table = []
            for a, b in MOTIONS:
                if (e, a, b) == (0, 0, 0):
                    continue
                rows = [(e, a, b, *m) for m in targets]
                self.rows.extend(z for z in rows if (sum(z[4:])+a+b) % 2 == 0)
                for k, h in enumerate(ic):
                    i, m = columns[h]
                    if (sum(m[1:])+a+b+(i in (1, 3, 4))) % 2:
                        continue
                    key = i, (e, a, b, *m)
                    self.slots.append(key)
                    eq = [(rows[l], -c) for l, c in zip(ir, left[k]) if c]
                    assert all(z in self.rows for z, c in eq)
                    table.append((a+b, key, eq))
            self.tables.append(table)
        assert (len(self.slots), len(self.rows), len(self.inputs)) == (416, 470, 59)

    def evaluate(self, values, jac=False, central=False):
        """Return the residual and, if requested, its slot derivatives."""
        forms = [p.copy() for p in self.base]
        if not central:
            for i, m in self.fixed:
                forms[i][m] = 1
        for (i, m), c in values.items():
            if i < 5:
                forms[i][m] = c
        V, B, D, f, g = forms
        U, W = powers(V), powers(B)
        P = [self.constant, scale(48, mul(U[4], W[2])), scale(48, mul(U[2], W[4])),
             *[scale(-1, mul(z, z)) for z in (D, f, g)]]
        Jv = [scale(192, mul(U[3], W[2])), scale(96, mul(U[1], W[4]))]
        Jb = [scale(96, mul(U[4], W[1])), scale(192, mul(U[2], W[3]))]
        Z = [None, None, *[scale(-2, z) for z in (D, f, g)]]
        if not central:
            for i, (v, u, r, x, y) in enumerate([*FIRST, *SECOND], 5):
                e = 1 if i < 27 else 2
                c = values[i, ZERO]
                M = {(e, 0, 0, v, x, y): 1}
                q = mul(M, mul(U[u], W[r]))
                P.append(scale(c, q))
                if jac:
                    Z.append(q)
                    if u:
                        Jv.append(scale(u*c, mul(M, mul(U[u-1], W[r]))))
                    if r:
                        Jb.append(scale(r*c, mul(M, mul(U[u], W[r-1]))))
        Z[0], Z[1] = plus(*Jv), plus(*Jb)
        return plus(*P), Z

    def trace(self):
        for d in (3, 4):
            M = [[f.get((0, 0, 0, *difference(m, n)), 0) for f in self.base[2:]
                  for n in monomials(d)] for m in monomials(d+3)]
            if d == 4:
                assert nmod_mat(M, 1009).rank() == 36
            else:
                assert nmod_mat(M, 1009).rank() == 27
                evens = iter([160, -8, 56, 6, 14, 70, -99, 21, -35, 245])
                L = [next(evens) if all(i % 2 == 0 for i in m) else 0 for m in monomials(6)]
                assert all(sum(a*b for a, b in zip(L, row)) == 0 for row in zip(*M))
                for row, m in zip(M, monomials(6), strict=True):
                    row.append(int(m == (4, 2, 0))-int(m == (4, 1, 1)))
                assert nmod_mat(M, 1009).rank() == 28
        print("Regularity rank 36, trace ranks 27 and 28")

    def scalar(self):
        squares = [mul(f, f) for f in self.base[2:]]
        C = plus(*squares)
        grad = [{m[:i]+(m[i]-1,)+m[i+1:]: c*m[i] for m, c in C.items() if m[i]}
                for i in range(3, 6)]
        for d in (12, 13):
            M = [[f.get((0, 0, 0, *difference(m, n)), 0) for f in grad for n in monomials(d-5)]
                 for m in monomials(d)]
            if d == 12:
                assert nmod_mat(M, 1009).rank() == 90
                for row, m in zip(M, monomials(d), strict=True):
                    row.extend(f.get((0, 0, 0, *difference(m, n)), 0)
                               for f in squares for n in monomials(6))
            assert nmod_mat(M, 1009).rank() == len(M)
        print("Scalar recurrence ranks 90, 91, 105")

    def fill(self):
        """Back substitute to turn the short starting list into a full point."""
        values = dict(zip(self.inputs, (acb(a, b) for a, b in SEED), strict=True))
        for table in self.tables:
            for h in range(5):
                P = self.evaluate(values)[0]
                for d, key, eq in table:
                    if d == h:
                        values[key] = sum(c*P.get(z, 0) for z, c in eq)
        return {i: acb(v).mid() for i, v in values.items()}

    def jacobian(self, values, extra):
        P, Z = self.evaluate(values, True)
        assert set(P) <= set(self.rows)
        if extra:
            # Allow the two central B coefficients, remove one rotation
            # by freezing [y^3]f. Keep seven specified entries of H free.
            center = [(0, (0, 0, 0, 1, 0, 0)), (1, (0, 0, 0, 0, 1, 0)),
                      (1, (0, 0, 0, 0, 0, 1))]
            center.extend((i, (0, 0, 0, *m)) for i in (2, 3, 4) for m in monomials(3)
                          if (sum(m[1:])+(i in (3, 4))) % 2 == 0)
            center.remove((3, (0, 0, 0, 0, 0, 3)))
            rows = [(0, 0, 0, *m) for m in monomials(6) if sum(m[1:]) % 2 == 0]+self.rows
            keep = (0, 1, 4, 8, 9, 11, 19)
        else:
            center = []
            rows = self.rows
            keep = (4, 37, 38, 55, 56)
        cols = center+self.slots+[m for i, m in enumerate(self.inputs) if i not in keep]
        assert len(set(cols)) == len(cols) == len(set(rows)) == len(rows)
        return cols, [[Z[i].get(difference(r, m), 0) for i, m in cols] for r in rows]


def precondition(J):
    # These approximate inverses are only candidates.
    A = np.array([[complex(t) for t in row] for row in J])
    return acb_mat([[acb(z) for z in row] for row in np.linalg.inv(A)])


def verify():
    ctx.prec = 360
    system = System()
    system.trace()
    system.scalar()
    vals = system.fill()
    cols, J = system.jacobian(vals, False)
    W = precondition(J)
    for _ in range(12):
        P = system.evaluate(vals)[0]
        assert set(P) <= set(system.rows)
        r = acb_mat([[P.get(q, 0)] for q in system.rows])
        if all(abs(t) < arb(2)**-215 for t in r.entries()):
            break
        for z, y in zip(cols, (W*r).entries(), strict=True):
            vals[z] = (vals[z]-y).mid()
    else:
        raise ArithmeticError("Residual bound failed")
    assert all(abs(v) < 256 for v in vals.values())
    assert vals[system.inputs[37]] == vals[system.inputs[38]] == 1
    assert abs(vals[system.inputs[4]]) > 1
    print("Residual below 2^-215, coordinates below 256")
    for extra in (False, True):
        ctx.prec = 360
        _, J = system.jacobian(vals, extra)
        W = precondition(J)
        n = len(J)
        assert n == (486 if extra else 470)
        ctx.prec = 100
        assert all(abs(v) < 2**18 for v in W.entries())
        product = W*acb_mat(J)
        assert all(abs(v-int(i % (n+1) == 0)) < arb(2)**-11
                   for i, v in enumerate(product.entries()))
        print(n, "preconditioner below 2^18, entry errors below 2^-11")


if __name__ == "__main__":
    verify()
