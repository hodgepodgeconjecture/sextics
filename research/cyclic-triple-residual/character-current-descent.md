# What a three-component sheet sum must preserve

Research audit, 2026-11-29, prepared by OpenAI Codex for the contributor.
These are universal identities and necessary compatibility checks for a
proposed construction. No new target existence result is asserted.

The existing reduction in `constructive-current.md` asks for three rational
functions in the actual incidence field E satisfying
\[
\sum_{i=1}^3\nabla_i b_i=B,\qquad
\nabla_i=\partial_i-\frac{\partial_i\Delta}{6\Delta},\qquad
B=\frac{J_s}{3}-\frac{J\Delta_s}{18\Delta}.
\]
The commuting endpoint derivations extend uniquely to finite algebraic
extensions in characteristic zero. All identities below are on the open
function field where the nonzero discriminant is invertible. They do not
assert regularity at a compactification boundary.

## Correct character descent

Put L=E(r), with \(r^6=\Delta\), and assume the degree is six, as proved
for the generic incidence field in `incidence-irreducibility.md`. The
constants contain the sixth roots of unity. For a current component,
\[
\partial_i(b_i/r)=\nabla_i(b_i)/r.
\]
Thus the full problem is ordinary divergence upstairs with source B/r.
Ordinary trace from L to E kills this source. A zero traced source does
not prove that the original source has a primitive.

The correct coefficient projection is
\[
P(f)=\tfrac16\operatorname{Tr}_{L/E}(rf).
\]
It satisfies
\[
\nabla_iP(f)=P(\partial_i f),
\quad\text{equivalently}\quad
\partial_iP(f)=P(\partial_i f)+\frac{\Delta_i}{6\Delta}P(f).
\]
This follows either from differentiating the finite trace or on the basis
\(1,r,\ldots,r^5\): P kills the first five basis terms and sends r^5 to
Delta. The character projection itself is P(f)/r. Consequently, if
\(\sum_i\partial_i f_i=B/r\), then \(b_i=P(f_i)\) is a valid solution
of the three-component equation. Conversely a valid b supplies f=b/r.
The projection is a useful descent interface, not an existence theorem.

For an additional finite extension M/E with the same Delta and extended
endpoint derivations, normalized trace commutes with each nabla_i.
Hence an M-valued solution descends to E. Enlarging the field cannot by
itself remove an exactness obstruction; a cover is useful only if it makes
an actual construction possible. This statement does not authorize tracing
across varying incidence sheets with different connections without a
transport comparison.

## Two pitfalls in averaging sheets

For a variable weight w and current v,
\[
\sum_i\nabla_i(wv_i)=w\sum_i\nabla_i(v_i)+\sum_i(\partial_iw)v_i.
\]
A character-correcting weight can therefore create a new residual source.
Any proposed weighted sum must account for this last term explicitly.

Suppose two sheet connections are represented over a common differential
field by nonzero discriminants Delta_1 and Delta_2. Multiplication by a
nonzero rational function g intertwines them precisely when
\[
\partial_i\log g=\frac16(\partial_i\log\Delta_1-
\partial_i\log\Delta_2)\quad\text{for all }i.
\]
It follows that \(g^6\Delta_2/\Delta_1\) is constant for all three
endpoint derivations. At valuations trivial on that constant field, the
divisor of Delta_1/Delta_2 must therefore be divisible by six. This is a
necessary test for this particular scalar rational identification. It is
not a prohibition on general correspondences or on adjoining further
Kummer roots. We have not computed these ratios for the 120 incidence
sheets, and do not assert that they pass or fail the test.

This is why the accepted symmetric-residual moving-sheet proof cannot be
imported solely on the strength of the words "finite trace": it has a
common weighted divergence equation and an exact summed source identity.
Those compatibility identities must be supplied for this target as well.

## The freedom absent from the one-component search

The connection is flat: \([\nabla_i,\nabla_j]=0\). Every skew potential
\(\psi_{ij}=-\psi_{ji}\) therefore gives a zero-divergence current
\[
c_i=\sum_j\nabla_j\psi_{ij},\qquad \sum_i\nabla_i c_i=0.
\]
Such changes can redistribute poles between components without changing
the source. This is a genuine freedom discarded by a one-component ansatz.
It does not imply that every divergence-free current has such a rational
potential; global cohomology can obstruct that assertion too.

Equivalently, with the endpoint volume form vol, the full equation says
\(d(\iota_{b/r}\mathrm{vol})=(B/r)\mathrm{vol}\). Fixing two endpoint
parameters and asking for a one-variable primitive imposes an additional
restriction. Failure of that restriction is not failure of this equation.

## Construction gates and next work

A concrete proposed sheet sum should supply:

1. Its coefficient field, endpoint derivations and action on the character.
2. An explicit transport to a common divergence operator, including any
   derivative-of-weight terms.
3. An exact identity for the summed source equal to the protected B.
4. The finite trace and rational-field transport needed for certificate closure.

The immediately useful test is the second gate. A scalar sheetwise
identification can first be screened by discriminant valuations. If it
fails, a more general correspondence or explicit multi-component identity
is needed. Replacing our scalar equation by an unstructured larger ansatz
would not address this gap.

## Checks and attribution

Run `python3 research/cyclic-triple-residual/character_current_descent.py`.
The script checks all nine connection commutators, all eighteen weighted
trace basis/derivative cases, skew-potential divergence, the weight defect,
character-trace vanishing and the horizontal-intertwiner identity using
exact symbolic arithmetic. Results are in `character-current-descent.json`.
These are not Lean checks and do not evaluate the unknown global pairing.

Finite trace of derivations, character projection and the twisted de Rham
complex are standard constructions. This audit specializes their interfaces
to the already established actual-source reduction. The incidence and
source work is credited in README.md and the accepted companion solve.
It does not introduce new hypotheses on the protected target or claim a
new general theorem of rational integrability.
