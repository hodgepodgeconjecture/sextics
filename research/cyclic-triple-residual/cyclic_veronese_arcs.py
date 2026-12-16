"""Exact local obstruction tests for the fixed direction and the simplicity plane.

Generic nonvanishings are witnessed at (2,3) after separation of the
sixth-root characters. Absences of terms use weights, never specialization.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

from cyclic_two_parameter_simplicity import MIXED, SECOND
from cyclic_veronese import M, blocks, character, p, plus, q, residue, restrict, scale
from cyclic_veronese_jets import Incidence, assignments, digits, transport, word
from small_denominator_bound import add


def total(weights):
    return residue(tuple(map(sum, zip(*weights))))


def words(s):
    return tuple(map(digits, s.split()))


INC = Incidence({p: 2, q: 3})
COK = set(INC.cok)
K = tuple(sorted(k for k in INC.kernels if any(k)))
PAIRS = [tuple(k for k in K if k[i] == 0) for i in range(3)]
CYCLES = (words('015 150 501'), words('051 105 510'))


def coefficient(x, y, mixed=False, correction=None, inc=INC):
    """Extract X^3, X^2 Y, or X^3 Y by direct truncated substitution.

    x,y are kernel weights. For X^3 Y add the scaled ambient monomial
    correction at X^3, with coefficient chosen to cancel the pure cubic.
    """
    nx, ny = (2, 1) if mixed else (3, int(correction is not None))
    a6, b6, c6 = (scale(M[i], 3) for i in (0, 2, 3))
    slots = [{(0, 0, m): sp.S.One} for m in M]
    slots += [{(0, 0, t): sp.S.One for t in (a6, b6, c6)},
              {(0, 0, a6): inc.z[0], (0, 0, b6): inc.z[2], (0, 0, c6): sp.S.One}]

    def put(i, j, vector):
        for (slot, r), c in vector.items():
            slots[slot][i, j, r] = c

    put(1, 0, inc.kernels[x][0])
    if ny:
        put(0, 1, inc.kernels[y][0])

    def multiply(left, right):
        out = defaultdict(int)
        for (i, j, r), a in left.items():
            for (k, l, s), b in right.items():
                if i+k <= nx and j+l <= ny:
                    out[i+k, j+l, add(r, s)] += a*b
        return out

    def evaluate():
        out = defaultdict(int)
        for z, f in zip(inc.z, slots):
            square = multiply(f, f)
            cube = multiply(f, square)
            for index, value in multiply(cube, cube).items():
                out[index] += z*value
        for index, value in multiply(slots[6], slots[7]).items():
            out[index] -= value
        if correction:
            w = character(correction)
            assert w == total((x, x, x))
            c = -cubic(x, x, x) / inc.cok[w][restrict(correction)]
            term = {(3, 0, (0, 0, 0)): c}
            for f, exponent in zip(slots, correction):
                for _ in range(exponent):
                    term = multiply(term, f)
            for index, value in term.items():
                out[index] += value
        return {(i, j, r): c for (i, j, r), v in out.items() if (c := sp.cancel(v))}

    for degree in range(2, nx+ny):
        errors = evaluate()
        assert all(i+j >= degree for i, j, _ in errors)
        for j in range(ny+1):
            i = degree-j
            if i > nx:
                continue
            w = total((x,)*i + (y,)*j)
            block = {r: v for (a, b, r), v in errors.items() if (a, b) == (i, j)}
            put(i, j, inc.solve(w, block))
    errors = evaluate()
    assert all((i, j) == (nx, ny) for i, j, _ in errors)
    return inc.project(total((x,)*nx + (y,)*ny), {r: v for (_, _, r), v in errors.items()})


@cache
def cubic(*keys):
    repeated, count = Counter(keys).most_common(1)[0]
    assert count >= 2
    if count == 3:
        return coefficient(repeated, repeated)
    other, = set(keys) - {repeated}
    return coefficient(repeated, other, mixed=True)


TRIPLES = defaultdict(list)
for t in combinations_with_replacement(K, 3):
    if total(t) in COK:
        TRIPLES[total(t)].append(t)


def cubic_support(s):
    """Every one-term active row must occur. A two-term row might cancel."""
    return {w: count for w, ts in TRIPLES.items()
            if (count := sum(set(t) <= set(s) for t in ts))}


@cache
def candidates(target):
    return tuple(possible(target))


def possible(target):
    for n in range(7):
        for support in combinations(K, n):
            counts = cubic_support(support)
            if {w for w, c in counts.items() if c == 1} <= target <= counts.keys():
                yield support


def tangent(s):
    """Rows possibly nonzero in the image of the cubic differential."""
    return {w for w, ts in TRIPLES.items() for t in ts if sum(k in s for k in t) >= 2}


def verify_cubics():
    assert K == words('015 051 105 150 501 510')
    for k in K:
        v, u = INC.kernels[k]
        assert v[6, k] == 1 and (7, k) not in v and u[7, k] == 1
    assert len(TRIPLES) == 15 and sum(map(len, TRIPLES.values())) == 18
    assert all(cubic(*t) for ts in TRIPLES.values() for t in ts)
    assert list(possible(set())) == [()] + PAIRS
    for pair in PAIRS:
        assert len(tangent(pair)) == 5
        for k in set(K)-set(pair):
            a, = [x for x in pair if total((x, x, k)) in COK]
            assert TRIPLES[total((a, a, k))] == [tuple(sorted((a, a, k)))]
    for cycle in CYCLES:
        # The three pure cubes fix the three active variables. Each other
        # variable hits its own pair of rows, giving differential rank six.
        assert len(tangent(cycle)) == 9
        for x in cycle:
            opposite = residue(scale(x, -1))
            assert set(TRIPLES[total((x,)*3)]) == {(x,)*3, (opposite,)*3}
        for k in set(K)-set(cycle):
            rows = [total((a, a, k)) for a in cycle if total((a, a, k)) in COK]
            assert len(rows) == 2 and all(len(TRIPLES[w]) == 1 for w in rows)
    print('18 nonzero cubic coefficients. Three pairs give the projective zero locus.')


def projected(m, k, inc=INC):
    assert character(m) not in COK
    v = inc.kernels[k][0]
    return inc.project(plus(character(m), k), inc.second(inc.lift(m), v),
                       inc.derivative(m, v))


def verify_formulas():
    """Locate exceptional seeds of the original assignment symbolically."""
    inc = Incidence()
    regular = p*q*(p+1)*(q+1)*(p+q)*(p-1)*(q-1)*(p-q)

    def unit(f):
        # Require all zeros and poles to be off the specified open set.
        assert f != 0
        for a in sp.fraction(sp.cancel(f)):
            for b, _ in sp.factor_list(a, p, q)[1]:
                assert sp.div(regular, b, p, q, domain=sp.QQ)[1] == 0

    for pivots, inv in inc.inverses.values():
        if pivots:
            unit(inv.det())
    for f in inc.cok.values():
        for v in f.values():
            unit(v)

    x, y, u, z, v, w = K
    factors = [(p*q-1)*(11*p*q+7*p+7*q+11),
               (p-q**2)*(7*p*q+11*p+11*q**2+7*q),
               (p**2-q)*(11*p**2+7*p*q+7*p+11*q)]
    poly = sp.Poly(sp.prod(factors), p, q)
    assert poly.sqf_part().total_degree() == poly.total_degree()
    cubes = {}
    for ts in TRIPLES.values():
        for t in ts:
            a, count = Counter(t).most_common(1)[0]
            b = a if count == 3 else next(i for i in t if i != a)
            cubes[t] = sp.factor(coefficient(a, b, mixed=count == 2, inc=inc))
    for (a, b), f in zip(((x, u), (y, z), (v, w)), factors):
        c = cubes.pop((a,)*3)
        unit(c/f)
        assert sp.cancel(cubes.pop((b,)*3)-c) == 0
        for t in ((a, a, b), (a, b, b)):
            assert sp.cancel(cubes.pop(t)-3*c) == 0
    assert len(cubes) == 6
    for c in cubes.values():
        unit(c)

    m = digits('200112')
    for k, row in ((x, digits('123')), (u, digits('213'))):
        assert [(n, a) for n, a in product(MIXED, (x, u))
                if plus(character(n), a) == row] == [(m, k)]
        expected = (2*p*q+p+q+2)/(3*(p+1)*(q-1))
        assert sp.cancel(projected(m, k, inc)-expected) == 0
    assert [(n, k) for n, k in product(MIXED, K)
            if plus(character(n), k) == digits('123')] == [(m, x)]
    print('Verified the three cubic factors, six unit coefficients and mixed terms.')


def diagonal():
    """First-order data for the remaining equal-parameter case."""
    matrices = dict(blocks())
    diag = {w: a.subs(q, p) for w, a in matrices.items()}
    assert sum(a.rank() for a in diag.values()) == 71
    assert {w for w, a in diag.items() if a.rank() < matrices[w].rank()} == set(
        words('024 114 204'))
    w = digits('114')
    f, = diag[w].T.nullspace()
    assert list(f) == [0, -1, 1]
    m = digits('200112')
    assert [n for n in MIXED if character(n) == w] == [m]
    assert [n for n in SECOND if character(n) == w] == [m]
    assert MIXED[m] == -SECOND[m] == 1
    assert f[INC.rows[w].index(restrict(m))] == 1
    w = digits('033')
    assert not any(character(n) == w for n in MIXED)
    m, = [n for n in SECOND if character(n) == w]
    f, = diag[w].T.nullspace()
    assert f[INC.rows[w].index(restrict(m))] != 0
    print('At general p=q rank 71. Rows 114 and 033 exclude every nonzero plane velocity.')


def slow(perm, forms, pair):
    """Leading vertical order less than one third of the base order."""
    axis, = [i for i, a in enumerate(PAIRS) if a == pair]
    weights = set(map(character, forms))
    active = weights & COK
    assert active <= tangent(pair)
    tests = []
    for a, k in product(pair, set(K)-set(pair)):
        if total((a, a, k)) in active:
            row = total((a, k, k))
            assert row in COK and row not in tangent(pair)
            assert len(TRIPLES[row]) == 1
            tests.append((a, k, row))
    # No term linear in the normalized ambient variable at any order in h.
    if any(all(w[axis] != r[axis] for w in weights) for _, _, r in tests):
        return 'missing weight'

    def linear(row):
        return [(m, k) for m, k in product(forms, pair) if plus(character(m), k) == row]

    if word(perm) == '042351':
        assert {word(r) for _, _, r in tests} == {'123', '321'}
        (m, k), = linear(digits('123'))
        assert projected(m, k) and not linear(digits('321'))
        return 'incompatible orders'

    assert word(perm) == '145032'
    (a, k, row), = tests
    assert (a, k, row) == words('150 105 354')
    (m, i), = linear(row)
    assert i == a and word(m) == '122100' and projected(m, a)
    # In units of the order of h, the base has order four. The other coordinates
    # have order at least three. List every possible contributor through six.
    order = {b: 1 if b in pair else 2 if b == k else 3 for b in K}
    terms = set()
    for d in range(7):
        for t in combinations_with_replacement(K, d):
            for n in [None, *forms]:
                cost = sum(order[b] for b in t) + 4*bool(n)
                if not cost or cost > 6:
                    continue
                w = total(t if n is None else (*t, character(n)))
                if w in COK - tangent(pair):
                    terms.add((word(w), n, t))
    assert terms == {('354', m, (a,)), ('354', None, (k, k, a)),
                     ('303', m, (k,)), ('303', None, (k, k, k)),
                     ('444', digits('130110'), (k,)), ('444', m, (a, a)),
                     ('444', None, (k, k, a, a))}
    assert cubic(k, k, k)*projected(m, a) != cubic(k, k, a)*projected(m, k)
    return 'sixth order'


@cache
def ratio(x, y, k, m):
    return coefficient(x, y, correction=m)/cubic(x, x, k)


def cycle_test(forms, cycle):
    """Compare two fourth-order rows with the same inactive kernel variable."""
    if cycle == CYCLES[0]:
        x, y, k = words('015 501 510')
    else:
        x, y, k = words('051 510 501')

    def ratios(a, b):
        row = total((a, a, k))
        assert TRIPLES[row] == [tuple(sorted((a, a, k)))]
        assert row == total((a, a, a, b)) and word(row) != '123'
        assert [t for t in combinations_with_replacement(cycle, 4)
                if total(t) == row] == [tuple(sorted((a, a, a, b)))]
        inputs = [m for m in forms if character(m) == total((a,)*3)]
        assert {(m, i) for m, i in product(forms, cycle)
                if plus(character(m), i) == row} == {(m, b) for m in inputs}
        return {m: ratio(a, b, k, m) for m in inputs}

    left, right = ratios(x, y), ratios(y, x)
    groups = Counter(residue(add(m, n)) for m, n in product(left, right))
    assert any(groups[residue(add(m, n))] == 1 and left[m] != right[n]
               for m, n in product(left, right))
    return tuple(left.values()), tuple(right.values())


def equal(forms, support):
    if support in CYCLES:
        cycle_test(forms, support)
        return 'quartic'
    assert support == words('015 051 510')
    assert cubic_support(support) == {digits(w): 1 if w != '033' else 2
                                      for w in '033 330 435 534'.split()}
    rhs = []
    for w in words('435 330 534'):
        m, = [m for m in forms if character(m) == w]
        rhs.append(m)
    assert residue(add(rhs[0], rhs[0])) != residue(add(rhs[1], rhs[2]))
    return 'cubic relation'


def finite_fiber(support):
    """Once the right side is fixed, successively solve for one power."""
    unknown = set(support)
    while unknown:
        for ts in TRIPLES.values():
            terms = [t for t in ts if set(t) <= set(support)]
            active = {k for t in terms for k in t} & unknown
            if len(active) == 1:
                k, = active
                assert sum(k in t for t in terms) == 1
                unknown.remove(k)
                break
        else:
            raise AssertionError(support)


def plane_directions(perm, s, counts):
    """Count a superset of possible nonvertical projective leading directions."""
    b = [transport(m, perm) for m in SECOND]
    left = set(map(character, s)) & COK
    right = set(map(character, b)) & COK
    assert left and right
    # A nonzero minor forbids the simultaneous cancellation of two rows.
    for i, j in combinations(left & right, 2):
        labels = Counter(residue(add(m, n)) for m, n in product(s, b)
                         if {character(m), character(n)} == {i, j})
        assert 1 in labels.values()
    assert not candidates(frozenset(left | right))
    cases = [('S', left), ('B', right)]
    cases += [('cancel', (left | right)-{w}) for w in left & right]
    for kind, target in cases:
        assert target
        for support in candidates(frozenset(target)):
            finite_fiber(support)
            counts[kind] += 1


def verify():
    verify_cubics()
    verify_formulas()
    diagonal()
    outcomes = Counter()
    counts = Counter()
    for perm in assignments():
        forms = [transport(m, perm) for m in MIXED]
        plane_directions(perm, forms, counts)
        target = set(map(character, forms)) & COK
        assert target
        branches = [a for a in PAIRS if target <= tangent(a)]
        supports = candidates(frozenset(target))
        assert not (branches and supports) and len(branches) <= 1
        if branches:
            outcomes[slow(perm, forms, branches[0])] += 1
        elif supports:
            result, = {equal(forms, s) for s in supports}
            outcomes[result] += 1
        else:
            outcomes['support'] += 1
    assert outcomes == {'support': 107, 'missing weight': 6, 'incompatible orders': 1,
                        'sixth order': 1, 'cubic relation': 1, 'quartic': 4}
    assert counts == {'S': 9, 'B': 20, 'cancel': 13}
    print('Plane supports before coefficient tests:', dict(counts))
    print('All 120 weighted leading loci have projective dimension zero.')
    print('Fixed direction, 120 orbits of six assignments:', dict(outcomes))

    a = set(map(character, MIXED)) & COK
    b = set(map(character, SECOND)) & COK
    assert a == {digits('123')} and b == set(words('033 303 330'))
    assert not list(possible(a | b)) and not list(possible(a))
    assert not any(b <= tangent(pair) for pair in PAIRS)
    assert all(character(m)[0] not in (2, 3) for m in MIXED)
    assert set(possible(b)) == set(CYCLES)
    values = [cycle_test(SECOND, cycle) for cycle in CYCLES]
    assert values == [((sp.Rational(-425, 54),), (sp.Rational(1588, 1197),)),
                      ((sp.Rational(-1, 10),), (sp.Rational(26659, 15960),))]
    print('Original assignment, B-dominant arc ratios:', values)
    print('All leading directions of the specified plane excluded.')


if __name__ == '__main__':
    verify()
