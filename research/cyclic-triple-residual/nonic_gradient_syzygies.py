"""Search the entire base-denominator family for linear and quadratic gradient syzygies."""
from nonic_base_denominators import BASE, base_family
from nonic_field_elimination import contradiction, primitive
from nonic_sparse_corrections import algebra


def weight_blocks(degree):
    blocks = {}
    exponents = (tuple(int(i == k) for k in range(5)) for i in range(5)) if degree == 1 else algebra.monomials(degree, n=5)
    terms = list(exponents)
    for component, original_axis in enumerate(BASE):
        for monomial in terms:
            lifted = (*monomial[:2], 0, *monomial[2:])
            weight = algebra.weight(algebra.sub(lifted, algebra.units[original_axis]))
            blocks.setdefault(weight, []).append((component, monomial))
    return blocks


def syzygy_equations(denominators, terms):
    """Normalize the first field coefficient to one, and impose q(d)=0."""
    equations = {}
    for j, (i, coefficient) in enumerate(terms):
        for a, denominator in enumerate(denominators):
            key = (a, len(denominators)-1+j) if j else (0, a)
            for m, v in denominator.items():
                if m[i]:
                    t = list(map(sum, zip(m, coefficient)))
                    t[i] -= 1
                    row = equations.setdefault(tuple(t), {})
                    row[key] = row.get(key, 0) + m[i]*v
    return [row for eq in equations.values() if (row := primitive(eq))]


def main():
    _, basis = base_family()
    denominators = [{m: int(v) for m, v in d.clear_denoms()[1].terms() if v} for d in basis]
    for degree in (1, 2):
        open_charts = []
        excluded = 0
        for weight, terms in weight_blocks(degree).items():
            for j in range(len(terms)):
                # Earlier coefficients vanish on this stratum. The j-th is a projective unit.
                eq = syzygy_equations(denominators, terms[j:])
                if contradiction(eq, len(basis)+len(terms)-j-2):
                    excluded += 1
                else:
                    open_charts.append((weight, j))
        assert excluded == (25 if degree == 1 else 70)
        assert open_charts == ([] if degree == 1 else [((0, 0, 1), j) for j in range(5)])
        print('Degree', degree, 'excluded field charts', excluded, 'unresolved', open_charts, flush=True)


if __name__ == '__main__':
    main()
