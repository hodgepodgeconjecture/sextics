"""Test the four possible first directions using weighted quadrics, cubics and quartics."""

import argparse
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from sympy import Matrix, ilcm
from nonic_affine_nilpotence import physical_basis
from nonic_binary_macaulay import bitmask, monomials
from nonic_dyadic_denominators import transform_quadrics
from nonic_first_order_parity import first_data
from nonic_index_fourteen import add_pi
from nonic_three_factor_lifts import echelon, kernel

# Each row gives an original square form. Its square is in the original ideal modulo two.
ROOTS = ((0, 7), (1,), (2, 8), (5, 18), (6, 13, 15, 20, 21, 23), (9,), (10,), (11,), (16,))
CASES = ("generic", "a", "equal", "b")


def square_data(basis, point, directions):
    pairs = monomials(25, 2)
    binary = np.asarray(np.array(basis, dtype=object) % 2, np.uint8)
    qrows, pivots = echelon(np.column_stack((binary, np.eye(len(basis), dtype=np.uint8))))
    assert all(j < len(pairs) for j in pivots)
    forms = np.zeros((len(ROOTS), 25), dtype=int)
    residues, gradients = [], []
    for a, ids in zip(forms, ROOTS):
        a[list(ids)] = 1
        square = np.array([int(a[i] * a[j]) * (1 + (i != j)) for i, j in pairs], dtype=object)
        use = np.array(square[pivots] % 2, np.uint8) @ qrows[:, len(pairs) :] % 2
        difference = square - use.astype(object) @ np.array(basis, dtype=object)
        assert all(int(c) % 2 == 0 for c in difference)
        half = np.asarray((difference // 2) % 2, int)
        grad = np.zeros(25, int)
        for c, (i, j) in zip(half, pairs):
            grad[i] += c * int(point[j])
            grad[j] += c * int(point[i])
        residues.append(sum(c * int(point[i]) * int(point[j]) for c, (i, j) in zip(half, pairs)) % 2)
        gradients.append(directions @ grad % 2)
    return forms, np.array(residues, np.uint8), np.array(gradients, np.uint8)


def chart(index, m, case, point, directions, squares):
    assert index >= 16 and index % 2 == 0 and m >= 2 and m % 2 == 0 and 6 * m < index
    roots, residues, derivs = squares
    first = {"a": [1, 0], "equal": [1, 1], "b": [0, 1]}.get(case)
    tangent = directions if first is None else (np.array(first) @ directions % 2)[None, :]
    slopes = derivs if first is None else (derivs @ np.array(first) % 2)[:, None]
    eye = np.eye(25, dtype=int)
    anchor = eye[3]
    V, S = eye[6] + eye[12], eye[0] - eye[7]
    W = V + eye[7] + eye[13]
    # On the b-axis the order of V is only bounded below. On the other charts it is exactly two.
    k = m + 1 if case == "b" else m
    target_order = index + 1 if case == "b" else 3 * index // 2 - k
    choices = [
        (target_order, "scale", S),
        (2 * k + 1, "r23", eye[23]),
        (2 * k, "ww", W),
        (k, "vv", V),
        (index // 2, "zOne", eye[1]),
    ]
    for weight, prefix, constraints in [
        ((index + m) // 2 + 1, "h", np.vstack((residues, slopes.T))),
        ((index + m) // 2, "l", residues[None, :]),
    ]:
        for j, combo in enumerate(kernel(constraints.astype(np.uint8)).T):
            choices.append((weight, f"{prefix}{j}", combo.astype(int) @ roots))
    for j, row in enumerate(kernel(np.vstack((tangent, anchor)).astype(np.uint8)).T):
        choices.append((m + 1, f"n{j}", row.astype(int)))
    choices.extend((m, f"p{j}", row) for j, row in enumerate(eye))
    pivots, selected = {}, []
    for wt, name, row in sorted(choices, key=lambda x: -x[0]):
        row = row - int(row @ point) * anchor
        key = bitmask(np.asarray(row % 2, np.uint8))
        while key and key.bit_length() - 1 in pivots:
            key ^= pivots[key.bit_length() - 1]
        if key:
            pivots[key.bit_length() - 1] = key
            selected.append((wt, name, row))
    assert len(selected) == 24
    selected.append((0, "unit", anchor))
    weights, names, forms = zip(*selected)
    inverse = Matrix(np.array(forms)).inv()
    den = ilcm(*[z.q for z in inverse])
    assert den % 2
    change = np.array([[int(v) for v in row] for row in (inverse * den).tolist()], dtype=object)
    return list(weights), list(names), change, (S, V, W, eye[1], eye[7], eye[20]), k, target_order


def packed_quadrics(basis, weights, change, index, precision):
    # First make the initial quadrics independent, with enough extra digits for all later products.
    pairs = monomials(25, 2)
    extra = 5 * index
    rows = []
    for row in transform_quadrics(basis, change):
        orders = [
            index * ((c & -c).bit_length() - 1) + weights[i] + weights[j] if c else None
            for c, (i, j) in zip(row, pairs)
        ]
        low = min(o for o in orders if o is not None)
        bits = [0] * (precision + extra)
        for j, (c, o) in enumerate(zip(row, orders)):
            if c:
                coeff = c // (c & -c)
                for k in range(o - low, len(bits), index):
                    if coeff & 1:
                        bits[k] |= 1 << j
                    coeff >>= 1
        rows.append(tuple(bits))
    pivots = {}
    while rows:
        pending = []
        for row in rows:
            while row[0]:
                j = row[0].bit_length() - 1
                if j not in pivots:
                    pivots[j] = row
                    break
                row = add_pi(row, pivots[j], index)
            else:
                if any(row[1:]):
                    pending.append(row[1:])
        rows = pending
    assert len(pivots) == 28 and all(len(r) >= precision for r in pivots.values())
    return [r[:precision] for r in pivots.values()]


def multiples(quadrics, degree):
    terms = monomials(25, degree)
    positions = {m: i for i, m in enumerate(terms)}
    pairs = monomials(25, 2)
    entries = []
    for row in quadrics:
        masks = []
        for word in row:
            ids = []
            while word:
                b = word & -word
                ids.append(b.bit_length() - 1)
                word ^= b
            masks.append(ids)
        entries.append(masks)
    rows = []
    for mult in monomials(25, degree - 2):
        shifts = [1 << positions[tuple(sorted(mult + m))] for m in pairs]
        rows.extend(tuple(sum(shifts[i] for i in ids) for ids in grouped) for grouped in entries)
    return rows


def additional_initials(rows, index, upper, *, keep=1):
    """Divide binary dependencies over the DVR. Each emitted row is an integral consequence."""
    previous, added, pivots = [], [], {}
    for level in range(len(rows[0])):
        sources = previous + rows
        dependencies = []
        for i, row in enumerate(rows, len(previous)):
            lead, used = row[0], 1 << i
            while lead:
                j = lead.bit_length() - 1
                if j not in pivots:
                    pivots[j] = (lead, used)
                    if level:
                        assert len(row) >= keep
                        added.append(row[:keep])
                    break
                prior, combination = pivots[j]
                lead ^= prior
                used ^= combination
            else:
                dependencies.append(used)
        if len(pivots) == upper or len(rows[0]) == keep:
            break
        next_rows = []
        for mask in dependencies:
            total = (0,) * len(rows[0])
            while mask:
                bit = mask & -mask
                total = add_pi(total, sources[bit.bit_length() - 1], index)
                mask ^= bit
            assert not total[0]
            if any(total[1:]):
                next_rows.append(total[1:])
        if not next_rows:
            break
        previous = [r[:-1] for r in sources]
        rows = next_rows
    assert len(pivots) <= upper
    return added, len(pivots)


def polynomial(mask, terms, names):
    out = []
    while mask:
        bit = mask & -mask
        out.append("*".join(names[j] for j in terms[bit.bit_length() - 1]))
        mask ^= bit
    return "+".join(out)


def leading(form, order, weights, names, change, point, index):
    form = form.copy()
    form[3] -= int(form @ point)
    parts = []
    for coeff, w, name in zip(form @ change, weights, names):
        if coeff:
            v = index * ((coeff & -coeff).bit_length() - 1) + w
            assert v >= order
            if v == order:
                parts.append(name)
    return "(" + "+".join(parts) + ")" if parts else "0"


def test_chart(basis, point, directions, squares, index, case, singular, refinement_rounds=0, order=2):
    w, n, T, quantities, k, scale_order = chart(index, order, case, point, directions, squares)
    for round_no in range(refinement_rounds + 1):
        qs = packed_quadrics(basis, w, T, index, 26)
        eqs = [polynomial(r[0], monomials(25, 2), n) for r in qs]
        ranks = []
        for d, upper in ((3, 700), (4, 8722)):
            extra, rank = additional_initials(multiples(qs, d), index, upper)
            terms = monomials(25, d)
            eqs.extend(polynomial(r, terms, n) for (r,) in extra)
            ranks.append(rank)
        s, v, ww, z1, a, b = [
            leading(f, h, w, n, T, point, index)
            for f, h in zip(quantities, (scale_order, k, 2 * k, index // 2, order, order))
        ]
        eqs.extend(["unit+1", z1 + "+1", ww + "+" + v + "^2"])
        if case != "b":
            eqs.append(s + "*" + v + "+1")
        nonzero = {"a": a, "equal": a, "b": b, "generic": a + "*" + b + "*(" + a + "+" + b + ")"}[case]
        eqs.append("iv*(" + nonzero + ")+1")
        body = (
            "ring r=2,("
            + ",".join(n + ["iv"])
            + "),dp;\nideal I="
            + ",\n".join(eqs)
            + ";\nideal J=std(I);\n"
        )
        body += (
            "if(reduce(1,J)==0){matrix proof=lift(I,ideal(1));matrix value=matrix(I)*proof;"
            'if(value[1,1]==1){print("NO_POINT");}}else{print("LEADING_LOCUS");\n'
        )
        if round_no < refinement_rounds:
            body += "\n".join(f'if(reduce({vname}^8,J)==0){{print("ZERO {vname}");}}' for vname in n)
        body += "\n};\nquit;\n"
        with TemporaryDirectory() as scratch:
            f = Path(scratch) / "initial.sing"
            f.write_text(body)
            run = subprocess.run([singular, "-q", str(f)], capture_output=True, text=True, check=True)
        lines = run.stdout.splitlines()
        assert not any(line.lstrip().startswith("?") for line in lines), run.stdout[-1200:]
        assert ("NO_POINT" in lines) != ("LEADING_LOCUS" in lines), run.stdout[-1200:]
        empty = "NO_POINT" in lines
        print(
            f"index {index}, order {order}, {case}, round {round_no}, ranks {ranks}: "
            f"{'excluded' if empty else 'leading locus survives'}",
            flush=True,
        )
        if empty:
            return True
        vanishing = [n.index(line[5:]) for line in lines if line.startswith("ZERO ")]
        if not vanishing:
            return False
        for j in vanishing:
            w[j] += 1
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indices", type=int, nargs="+", default=[16, 18, 20, 22, 24, 26])
    parser.add_argument("--cases", nargs="+", default=list(CASES), choices=CASES)
    parser.add_argument(
        "--refine", type=int, default=2, help="Maximum number of refinements using vanishing residues."
    )
    args = parser.parse_args()
    basis = physical_basis()
    p, dirs = first_data(basis)
    squares = square_data(basis, p, dirs)
    for e in args.indices:
        if e < 16 or e % 2:
            parser.error("Choose an even index of at least 16.")
        for order in range(2, (e - 1) // 6 + 1, 2):
            for c in args.cases:
                excluded = test_chart(
                    basis,
                    p,
                    dirs,
                    squares,
                    e,
                    c,
                    os.environ.get("SINGULAR", "Singular"),
                    args.refine,
                    order,
                )
                if (e <= 26 and args.refine >= 2) or (e == 28 and c == "equal" and args.refine >= 3):
                    assert excluded


if __name__ == "__main__":
    main()
