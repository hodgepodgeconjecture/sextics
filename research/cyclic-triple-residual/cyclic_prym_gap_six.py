"""Projective involutions at gap six. Prepared with OpenAI Codex assistance."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product

from small_denominator_bound import add, gradient, monomials, polynomial, sub, units, weight


LETTERS = "uvTxyw"
NAMES = tuple(x + y for x in LETTERS for y in LETTERS) + ("1",)
ONE = 36
PROTECTED = {(0, 0, 1), (1, 0, 1)}
LABELS = [m for m in monomials(6) if max(m) <= 4 and weight(m) in PROTECTED]
ODD = {i for i in range(36) if (i // 6 < 3) != (i % 6 < 3)}
INDICES = range(6)


def increment(row, key, value):
    total = row.get(key, 0) + value
    if total:
        row[key] = total
    else:
        row.pop(key, None)


def ordered(*args):
    return tuple(sorted(args))


def projected_equations(degree):
    # Coefficients in Z of [s^degree] 7F(Z+sRZ), as polynomials in R.
    rows = defaultdict(dict)
    for exponent, coefficient in polynomial.items():
        variables = [i for i, n in enumerate(exponent) for _ in range(n)]
        assert len(variables) == 6 and weight(exponent) == (0, 0, 0)
        for places in combinations(INDICES, degree):
            source = tuple(variables[i] for i in places)
            for target in product(INDICES, repeat=degree):
                z = variables.copy()
                for i, j in zip(places, target):
                    z[i] = j
                m = tuple(z.count(j) for j in INDICES)
                if weight(m) not in PROTECTED:
                    continue
                term = ordered(*(6*i + j for i, j in zip(source, target)))
                increment(rows[m], term, coefficient)

    # The 36 linear multiples of the partial derivatives have distinct
    # leading terms Z_i^5 Z_j. Every other term already lies in the box.
    for i, j in product(INDICES, repeat=2):
        lead = tuple(5*x + y for x, y in zip(units[i], units[j]))
        if weight(lead) not in PROTECTED:
            continue
        row = rows.pop(lead, {})
        for m, coefficient in gradient[i].items():
            key = add(m, units[j])
            if key == lead:
                assert coefficient == 42
                continue
            assert key in LABELS
            for term, c in row.items():
                increment(rows[key], term, -Fraction(c * coefficient, 42))
    assert set(rows) <= set(LABELS)
    return [rows[m] for m in LABELS]


def quadrics():
    rows = projected_equations(2)
    for i, j in product(INDICES, repeat=2):
        row = {ordered(6*i + k, 6*k + j): 1 for k in INDICES}
        assert len(row) == 6
        if i == j:
            row[ONE, ONE] = -1
        rows.append(row)
    for variable in range(ONE + 1):
        rows.append({ordered(7*i, variable): 1 for i in INDICES})
    return rows


def variable_weight(variable):
    if variable == ONE:
        return (0, 0, 0, 0, 0, 0)
    i, j = divmod(variable, 6)
    return sub(units[j], units[i])


def cubics(quadratic):
    rows = projected_equations(3)
    for row in quadratic:
        if not row:
            continue
        i, j = next(iter(row))
        u = add(variable_weight(i), variable_weight(j))
        for k in range(ONE + 1):
            if weight(add(u, variable_weight(k))) in PROTECTED:
                rows.append({ordered(a, b, k): c for (a, b), c in row.items()})
    return rows


def reduce_rows(rows, zero):
    """Exact row operations after setting proved-zero entries to zero."""
    table = {}
    for row in rows:
        r = {m: Fraction(c) for m, c in row.items() if zero.isdisjoint(m)}
        while r:
            pivot = min(r)
            c = r[pivot]
            if pivot not in table:
                table[pivot] = {m: v/c for m, v in r.items()}
                break
            for m, v in table[pivot].items():
                increment(r, m, -c*v)
    for pivot in sorted(table, reverse=True):
        r = table[pivot]
        for j in set(r).intersection(table) - {pivot}:
            c = r[j]
            for m, v in table[j].items():
                increment(r, m, -c*v)
    return list(table.values())


def propagate(groups, zeros, nonzeros):
    zero = set(zeros)
    nz = set(nonzeros) | {ONE}
    while zero.isdisjoint(nz):
        size = len(zero) + len(nz)
        for group in groups:
            for row in reduce_rows(group, zero):
                if len(row) == 1:
                    left = set(next(iter(row))) - nz
                    if not left:
                        return None
                    if len(left) == 1:
                        zero.update(left)
                elif len(row) == 2:
                    a, b = map(set, row)
                    if a <= nz:
                        nz.update(b)
                    if b <= nz:
                        nz.update(a)
            if len(zero) + len(nz) > size:
                break
        else:
            return zero, nz
    return None


def labels(indices):
    return " ".join(NAMES[i] for i in sorted(indices))


def main():
    assert len(LABELS) == 67
    assert all(max(m) <= 3 or (max(m) == 6 and c == 7) for m, c in polynomial.items())
    quadratic = quadrics()
    cubic = cubics(quadratic)
    # Initial reduction leaves the same row spaces after any specialization
    # setting coordinates to zero.
    groups = [reduce_rows(rows, set()) for rows in (quadratic, cubic)]
    ranks = [len(group) for group in groups]
    assert ranks == [119, 739]
    print("Ranks of the equations", ranks)
    zeros = set()
    while True:
        previous = zeros
        zeros, nz = propagate(groups, zeros, set())
        if zeros - previous:
            print("Forced zero", labels(zeros - previous))
        assert nz == {ONE}
        killed = set()
        possible = {}
        for i in sorted(ODD - zeros):
            result = propagate(groups, zeros, {i})
            if result is None:
                killed.add(i)
            else:
                possible[i] = result
        if not killed:
            break
        print("Contradiction if nonzero", labels(killed))
        zeros.update(killed)

    assert labels(ODD - zeros) == "vw wv"
    for i, (zero, nz) in possible.items():
        assert (ODD - zeros) <= nz
        # The two coordinates of the exceptional block decouple.
        assert all(6*a + b in zero for a, b in product(INDICES, repeat=2)
                   if (a in (1, 5)) != (b in (1, 5)))
        print("If", NAMES[i], "is nonzero, forced zeros", labels(zero))

    # On this block the final two equations use the boxed monomial v^3w^3.
    target = (0, 3, 0, 0, 0, 3)
    assert target in LABELS
    assert all(target not in {add(m, u) for m in row}
               for u in units for row in gradient)


if __name__ == "__main__":
    main()
