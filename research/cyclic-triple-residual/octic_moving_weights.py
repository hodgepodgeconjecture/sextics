"""Weighted quadrics and center multiples for the two moving parameters over Q."""
from fractions import Fraction
from math import lcm

import numpy as np
import sympy as sp

from octic_dyadic_model import geometric_cover, substitute
from octic_endpoint_weights import ORDERS, strata, weighted_initial_rows
from octic_plane_residues import pullback
from octic_quartic_jets import monomials
from octic_two_residue_points import unit_chart

N = 35
PAIRS = monomials(N, 2)
MULTIPLIERS = (0, 33, 34)


def term_weights(terms, s, r, mu):
    scale = lcm(s.denominator, r.denominator, mu.denominator, 2)
    w = np.full(N, int(scale * mu))
    w[[0, 7, 28, 33, 34]] = [0, int(scale * r), int(scale * s), scale // 2, scale]
    return scale, np.array([sum(w[j] for j in t) for t in terms])


def center_multiples(forms, multipliers=MULTIPLIERS):
    products = [[tuple(sorted((j,) + t)) for t in PAIRS] for j in multipliers]
    terms = sorted({t for group in products for t in group})
    index = {t: i for i, t in enumerate(terms)}
    cubics = np.zeros((len(multipliers) * len(forms), len(terms)), dtype=forms.dtype)
    for i, group in enumerate(products):
        cubics[i * len(forms):(i + 1) * len(forms), [index[t] for t in group]] = forms
    return cubics, terms


def competing_terms(forms):
    target = [PAIRS.index((0, 28)), PAIRS.index((7, 7))]
    scale, wt = term_weights(PAIRS, Fraction(7, 16), Fraction(23, 32), Fraction(3, 4))
    for row, initial in weighted_initial_rows(forms, scale, wt):
        if not initial[target].all() or list(ORDERS[row[target]]) != [1, 0]:
            continue
        for s in (Fraction(3, 8), Fraction(1, 2)):
            for r in (Fraction(11, 16), Fraction(3, 4)):
                scale, wt = term_weights(PAIRS, s, r, Fraction(3, 4))
                margin = np.delete(scale * ORDERS[row] + wt - int(scale * 2 * r), target)
                assert margin.min() >= 0
                if r == Fraction(11, 16):
                    assert margin.min() > 0
        return
    raise AssertionError('No two-term valuation relation')


def exclude_weights(forms):
    # Subtract z_6 from z_20 and z_11 from z_30 in the new coordinates.
    change = np.eye(N, dtype=np.int64)
    change[21, 7] = change[31, 12] = 1
    forms = substitute(forms, change, 256)
    competing_terms(forms)
    cubics, terms = center_multiples(forms)
    # Each triple is an affine weight in (r,mu), with s=2r-1.
    axes = [(0, 1, 0)] * N
    axes[0], axes[7], axes[28] = (0, 0, 0), (1, 0, 0), (2, 0, -1)
    axes[33], axes[34] = (0, 0, Fraction(1, 2)), (0, 0, 1)
    types = {tuple(map(sum, zip(*(axes[j] for j in t)))) for t in terms}
    regions = strata(types, max_offset=3)
    assert len(regions) == 24
    other = [j for j in range(1, 33) if j not in (7, 28)]
    needs_cubics = 0
    for r, mu in regions:
        s = 2 * r - 1
        eq = np.stack([v for _, v in weighted_initial_rows(forms, *term_weights(PAIRS, s, r, mu))])
        leaves = [space for space, _ in geometric_cover(eq, N, nonzero=(0,))
                  if all(space[j].any() for j in (0, 7, 28)) and (mu == 1 or space[other].any())]
        if not leaves:
            continue
        needs_cubics += 1
        initial = np.stack([v for _, v in weighted_initial_rows(cubics, *term_weights(terms, s, r, mu))])
        for space in leaves:
            chart, variables, coords = unit_chart(space, 0)
            equations = pullback(initial, terms, chart, variables)
            units = [1] if mu == 1 else {coords[j] for j in other} - {0}
            inverse = sp.Symbol('inverse')
            for u in units:
                ideal = [*equations, 1 - inverse * u * coords[7] * coords[28]]
                assert list(sp.groebner(ideal, inverse, *variables, modulus=2)) == [1]
    assert needs_cubics == 6
    print('All 24 valuation strata excluded, including six requiring cubic tests.', flush=True)
