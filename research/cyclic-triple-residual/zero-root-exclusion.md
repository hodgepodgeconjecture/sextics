# Excluding a double root at the anchored endpoint

Research result, 2026-11-28, prepared by OpenAI Codex for the contributor.
This is a characteristic-zero exclusion of one affine boundary stratum of
the incidence curve. It is not a primitive or a target certificate. It has
not been formalized in Lean.

## Statement and reduction

For \((K,L)=(1,2)\), the fixed incidence equations have no complex
solution with \(Z(0)=Z'(0)=0\), that is, \(z=d=0\). The same exclusion
holds for generic \((K,L)\). Thus the finite ordinary double-root locus
generically loses no point by restricting to roots \(u\ne0\).

Keep the original normalization \(Q_j=[t^j]7H\). On this stratum,
\[
Q_0=7(\xi^6+66).
\]
The polynomial \(T^6+66\) is Eisenstein at 3. Consequently
\(E=\mathbb Q[\xi]/(\xi^6+66)\) is a field, with \(\xi\ne0\).
The next three coefficient equations successively eliminate \(a,e,f\).
Their pivots, in that order, are
\[
42\xi^5,\qquad 5,\qquad 5.
\]
All are units in \(E\). After these substitutions, the remaining equations
are three polynomials \(g_4,g_5,g_6\in E[b,c]\) of degrees 4, 5, 6.
The script checks the triangular eliminations first over
\(\mathbb Q(\xi)\), before using the endpoint relation.

Consider the coefficient map whose columns are the multiples
\[
b^ic^j g_d,\qquad i+j\le13-d,\quad d\in\{4,5,6\},
\]
and whose rows are all monomials of total degree at most 13 in \(b,c\).
It is a matrix with 105 rows and 136 columns. Full row rank implies that
the constant polynomial 1 is a linear combination of the three equations.
This would exclude all geometric solutions, not merely rational points.

## A minor that lifts to characteristic zero

Reduce at the prime 67 and \(\xi=1\). This is a valid endpoint reduction
because \(1^6+66=67\). None of the triangular pivots vanishes there.
The script builds the reduced equations independently over the rationals
and checks their specialization against the modular calculation.

The 105 columns recorded in `zero-root-lift.json` form a square minor
whose determinant is **63 modulo 67**. Its entries are integral at this
reduction. Therefore the corresponding determinant is nonzero in \(E\):
if it vanished in this field, it would vanish in the integral quotient
defined by the monic endpoint polynomial, and hence after reduction.
The matrix thus has rank 105 over \(E\). In particular,
\(1\in(g_4,g_5,g_6)\), and the original affine stratum is empty over
every embedding of \(E\) into \(\mathbb C\).

This argument uses a nonzero **full-row-rank minor**. A modular unit-ideal
output alone would not justify the conclusion. The explicit modular
identities in `zero-root-certificates-67.json` provide additional replayable
checks, but the rank minor is what makes the characteristic-zero inference
valid. The case \(\xi=1\) suffices for the lift; the other modular endpoint
roots are independent checks.

For generic parameters the endpoint polynomial is
\(\xi^6+K^6+1+L^6\), and the same triangular construction has pivots
\(42\xi^5,5K^3,5K^3\). Work where these are invertible. The same minor
is a rational function on this finite endpoint algebra. At \((1,2)\), it
is nonzero at all six complex endpoint roots by the field argument above.
Its norm is therefore nonzero there. Inverting that norm and the pivot
denominators gives a nonempty parameter open set where the minor is a
unit on every endpoint sheet. This proves the generic exclusion, without
asserting it for all parameter values or for other boundary strata.

## Why the earlier prime needed care

At prime 13, \(1+L^6=1+2^6=65=0\). The translated-cubic boundary
from `finite-boundary.md` then has \(w^2=-4(1+L^6)=0\), violating a
generic nonvanishing condition used in that boundary analysis. The smooth
local discriminant-zero witness remains a valid local witness, but global
trace computations at that prime require separate reduction analysis.

The prime-13 root-at-zero certificates are still correct: all six endpoint
roots have explicit degree-11 identities giving 1. However, their
78-by-85 coefficient matrices have rank 74, not full row rank. Those
certificates alone were not lifted to characteristic zero. Moving to 67
and using the full-rank degree-13 matrix resolves this specific issue.

## Reproduction and limits

From the repository root:

```sh
python3 research/cyclic-triple-residual/certify_zero_root.py
python3 research/cyclic-triple-residual/certify_zero_root.py --prime 67 --output research/cyclic-triple-residual/zero-root-certificates-67.json
python3 research/cyclic-triple-residual/zero_root_lift.py
```

The first two scripts verify explicit polynomial identities modulo the
specified prime. The third checks the rational triangular equations,
coefficient-specialization correspondence and the indicated nonzero minor.
The characteristic-zero field and norm arguments are the mathematics given
above; the scripts do not constitute a Lean proof of them.

The method uses standard elimination, Eisenstein's criterion and
specialization of matrix rank. The incidence construction is the same as
in `algebraic-curve-model.md`; its original sources and attribution remain
there. SymPy supplies exact polynomial arithmetic and the finite-field
linear algebra is independently replayed with explicit polynomial products.
No protected input or verifier has been modified.
