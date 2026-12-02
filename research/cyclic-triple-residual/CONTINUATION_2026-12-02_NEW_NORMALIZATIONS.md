# Continuation: new-family normalizations and the five-dimensional boundary block

The exact cyclic-triple-residual target is still unsolved. This checkpoint
adds a source, report, explanation, and this continuation file. Every
previously tracked file, including the protected instance, is unchanged.
No PR, discussion post, or human-comment reply was sent.

Read [the new normalization note](norm-new-family-normalizations.md) and
its [exact report](norm-new-family-normalizations.json). They supersede
the local “uncomputed” entries for these two families in the preceding
global ledger; they do not replace that ledger's global exclusions.

## Results

- The genus-ten rank-five family in X=0, with free y, has a complete
  normalization over r*s nonzero, described by an explicit quartic cover.
  Its 144 finite simple ramification points are smooth, not extra ends.
  The limiting exchange fibers are smooth elliptic curves. All 72 forms
  are regular, with minimum orders 9,8,5,2 in the four numerator families.
- The genus-25 rank-six family has a unibranch cusp normalization where
  c*(11c^3-(5/7)e^3) is nonzero. Only two of the 72 forms have poles;
  both are double poles. An exact first-jet identity and explicit rational
  two-forms show that their cohomological component residues are zero.
- The compact intrinsic genus-25 exchange surface is smooth, has pg=36
  for each of its three norm copies, and has 144 simple nodal fibers.
  Across the three copies its protected-character H2,0 block has dimension
  five, with the displayed monomial basis. This is NOT a positive cylinder
  or a proved extension to the resolved threefold.
- The 36 simple zeros of 11c^3-(5/7)e^3 per norm copy are now accounted
  for. The reduced norm germ is hhat^2+delta*g^3=0. Its normalization is
  an A1 surface, and its resolution introduces P1 times a smooth elliptic
  curve, hence no H2,0. This uses the written normal-form argument and
  exact transversality/fiber checks; it is not Lean formalization.

A crucial check: the genus-25 exchange term from x*y*a is S^2*T. An
exploratory S*T^2 expression was rejected by substitution into the
protected polynomial before recording any result. The saved fiber
criterion is 729A0^4-4B0^6, not the criterion for that different cubic.

## Next concrete step

Treat the six shared projective junctions: the genus-25 infinity points
are exactly the b=0 endpoints of the genus-ten rank-five family. Derive
one full original-polynomial chart at such a point, account for its
normalization branches and any exchange-resolution surfaces, and then
use symmetry for the other five. Preserve all four parameter directions
when deriving the chart; do not infer a resolution from a fiber alone.

Remaining coordinate ends are the six r=0 and six s=0 genus-ten points,
the twelve c=0 genus-25 points, and the shared six above. All counts are
per norm copy before accounting for intersections. Other genus-ten
families and old/global gaps remain outstanding.

The five intrinsic target forms are now concrete data for a possible
extension/restriction test. Finding them is not enough: a positive route
would have to extend a nonzero class globally, compute its actual image,
and prove that the exact A belongs to it. The selected-cubic alternative
remains second-order obstructed as described in the earlier checkpoint.
Do not describe either route as awaiting only Lean syntax.

## Checks and standing constraints

`python research/cyclic-triple-residual/norm_new_family_normalizations.py`
passes all exact assertions. The source checks the protected hash, full
incidence coefficient divisions, Jacobians, discriminants, pole orders,
first jets, and all 18 group actions. No solution files exist from this
checkpoint, so no solve-verifier or kernel-replay success is claimed.

Continue on the contributor's fork branch with additive research
checkpoints. Keep protected files fixed. PRs and discussion messages
still require user review. No paid compute is presently needed.
Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
