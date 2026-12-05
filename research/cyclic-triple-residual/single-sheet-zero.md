# Separating the sixth-root characters of the 120 sheets

Research checkpoint, 2026-11-29, prepared by OpenAI Codex for
`hodgepodgeconjecture`. This establishes an obstruction to a specific
scalar transport construction. It does not establish an obstruction to
arbitrary currents or prove the protected target. The algebraic argument
below is supported by exact computations, but is not formalized in Lean.

## Result and field of definition

Let B be the endpoint threefold from `algebraic-curve-model.md`, over the
complex numbers. Let E be the degree-120 incidence field over C(B), and
let M be its normal closure. Write Delta_i for the 120 conjugates of the
cubic discriminant in M. We use the geometric integrality and exact degree
proved in the separate checkpoint `incidence-irreducibility.md`.

The new local calculation, with the lifting argument below, gives a
valuation v of M for which, after labeling the sheets,
\[
v(\Delta_1)=1,\qquad v(\Delta_j)=0\quad (j\ne1).
\]
Transitivity on the sheets gives such a valuation for each sheet. Hence
\[
\prod_{i=1}^{120}\Delta_i^{m_i}\in M^{\times6}
\quad\Longrightarrow\quad 6\mid m_i\text{ for every }i.
\]
Indeed, apply the valuation belonging to each sheet to the displayed
relation. The 120 discriminant classes are independent in
\(M^\times/M^{\times6}\). Standard Kummer theory therefore gives
\[
[M(\sqrt[6]{\Delta_1},\ldots,\sqrt[6]{\Delta_{120}}):M]=6^{120},
\]
with Galois group \((\mathbb Z/6\mathbb Z)^{120}\).
This degree is over the normal closure M, not over the endpoint field.
It describes a compositum of all conjugate covers, not the one-sheet
720-degree integration curve.

The argument does not require the full permutation group to be symmetric,
nor any two-transitivity assertion. Transitivity and the single-sheet
valuation suffice.

## Exact finite witness

The prime is 67. The endpoint is
\((\xi,K,L,z)=(24,1,21,31)\); here
\(w=2z+(5/7)K^3=34\), so the reduced presentation is defined.
The original incidence point, in the order
\((\xi,a,b,c,d,e,f,K,k_1,L,z)\), is
\[
(24,19,36,54,47,1,52,1,1,21,31).
\]
The cubic on this sheet is \(Z(t)=31+47t+t^2+52t^3\).
All entries and table values in this section are modulo 67.

| Check | Result |
| --- | ---: |
| Finite slope algebra dimension | 120 |
| Degree-12 and degree-13 Macaulay ranks | 335, 440 |
| Trace-pairing rank | 120 |
| Multiplication-by-Delta rank | 119 |
| Multiplication-by-Delta-squared rank | 119 |
| Seven-equation incidence Jacobian determinant | 40 |
| Implicit endpoint derivatives of Delta, in K,L,z order | 7, 48, 58 |
| Augmented incidence-plus-Delta Jacobian determinant | 42 |
| Selected degree-13 infinity minor determinant | 50 |

The multiplication matrices commute, annihilate the three original
reduced equations, and send every stated basis monomial applied to 1 to
its advertised basis vector. The transition matrix between truncations
is invertible. These are checked assertions, not inferred from the number
of free monomials alone. Border multiplication relations give spanning
by this basis, and the verified cyclic representation gives independence.

The trace pairing is nondegenerate, so this finite algebra is reduced.
After passing to the algebraic closure it is a product of 120 copies of
the field. The rank 119 of discriminant multiplication therefore says
exactly one geometric point has Delta zero. That point is rational over
F67, since its one-dimensional kernel is stable under Frobenius. The
script obtains its slopes as the eigenvalues of the three commuting
slope operators on this kernel, reconstructs Z, and checks the original
seven incidence equations directly.

The infinity minor is taken from degree-13 multiples of the leading
homogeneous parts of the degree-4,5,6 equations. Full rank 105 means
there are no common projective zeros at h=0. The selected original rows
are saved for independent replay.

## Why this supplies a characteristic-zero valuation

Keep K=1,L=21,k1=1 and solve the original seven equations Q together
with Delta=0 for \((\xi,a,b,c,d,e,f,z)\). The augmented Jacobian is
invertible modulo 67. Multivariate Hensel lifting supplies a
characteristic-zero solution specializing to this point. These are
algebraic equations with a nonsingular isolated solution in the generic
fiber, so the lift is algebraic over the rational numbers. It may then
be embedded in the complex numbers.

The script also carries out three Newton doublings and checks all eight
equations modulo \(67^8\). This finite check is a replayable diagnostic;
the existence argument uses the invertible Jacobian, not a claim that
a finite p-adic approximation is an exact algebraic answer.

The infinity minor remains a unit along the lift. The nearby projective
complete intersection is thus finite, with length 4*5*6=120, contained
in this affine chart; the complete-intersection family is flat there.
The nondegenerate trace pairing makes the family etale after shrinking
the endpoint neighborhood. Its 120 sheets separate over an etale
splitting neighborhood. On the chosen sheet Delta=0, while its values
on the other sheets remain units: at the special point they were all
nonzero. This latter condition is open, equivalently the complementary
factor of the discriminant characteristic polynomial has unit constant
term after splitting off the distinguished branch.

The derivative Delta_z=58 and the incidence Jacobian determinant 40
also remain units. Thus the chosen discriminant zero is simple in
characteristic zero, with K and L free, and defines a genuine smooth
divisor. Taking the normal closure of a finite etale cover introduces
no ramification in this neighborhood. A valuation above this divisor
therefore has orders (1,0,...,0) on the sheet discriminants.

All these are local claims on a specified open set. No claim of good
reduction at every divisor or point is needed. The separate generic
irreducibility argument connects this open incidence cover to the
component containing the accepted seed. Without that earlier argument,
the present computation alone still gives the local separating witness,
but would not justify transitivity on the full 120 sheets.

## Consequence for the sheet-sum proposal

As derived in `character-current-descent.md`, a rational scalar horizontal
identification between sheet connections would require a nonzero g in M
with
\[
g^6\Delta_j/\Delta_i\in\mathbb C^\times.
\]
The three endpoint derivations have constant field C in this finite
algebraic extension. The separating valuation gives order -1 or 1 to the
ratio for i distinct from j, which is incompatible with the displayed
sixth-power equation. Thus **no two distinct sheet connections admit
such an identification over the incidence normal closure**.

Adjoining extra Kummer roots can change these valuation indices and
trivialize the connections. That does not contradict this statement.
Nor does it supply a primitive: normalized trace with the correct fixed
character still descends any actual solution. Non-scalar differential
operators, correspondences, and currents with explicit derivative-of-weight
correction terms have not been excluded. In particular this result is
not a nonexistence argument for the protected certificate.

## Relation to the remaining leads

The three-component source-matching equation
\[
W(g)=K^3/(2\xi^3)-\operatorname{div}V^{(0)},\qquad
W=\nabla\xi\times\nabla\Delta,
\]
remains open. Its chart-overlap calculation in `motion-chart-gluing.md`
removes a class of spurious residue tests, but does not remove genuine
boundary poles or compact cohomology. It is now preferable to analyze
that equation or a genuinely non-scalar correspondence rather than
continue seeking scalar weights making all sheet connections identical.

For the old one-component pairing, this good-fiber witness also gives
\[
w=34,\quad\Delta_\xi=34,\quad\dot\Delta=29,\qquad
-2\dot\Delta/(w^2\Delta_\xi^2)=10\pmod{67}.
\]
The dot here means the actual source deformation at fixed xi,K,L.
The script derives it from the original seven-equation source system
and subtracts the endpoint coordinate-motion term. This is **one local
contribution**. It does not compute the global sum, establish global
holomorphy of the proposed dual differential, or decide exactness.

## Reproduction and search coverage

```sh
python3 research/cyclic-triple-residual/single_sheet_zero.py
python3 research/cyclic-triple-residual/sheet_fiber_screen.py --vary-L --maximum 64 --output /tmp/vary-L.json
```

The deterministic varying-L screen uses seed 17, starts from 4608 eligible
rational endpoints with nonzero xi,L,w and K=1 over F67, and stops at the
first verified noninvertible discriminant. It found this witness on its
second fiber. The earlier fixed-L=2 screen exhausted all 84 eligible
rational endpoints and found none. Neither screen ranges over extension
fields. Two earlier prime-13 presentations had singular basis transition
matrices and were explicitly rejected, not counted as valid algebras.

The calculation builds on the protected instance, the accepted companion
incidence construction and seed due to `rbajaj5`, and the research models
and attribution in README.md. The lifting and finite-cover arguments are
standard etale and Hensel theory; the final degree calculation uses
classical Kummer theory. All new files are research checkpoints. No
protected input, target theorem, discussion, or PR has been changed.
