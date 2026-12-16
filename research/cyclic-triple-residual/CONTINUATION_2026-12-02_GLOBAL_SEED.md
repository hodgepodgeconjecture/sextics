# Continuation: global gaps and the selected-cubic obstruction

The protected cyclic-triple-residual target remains unsolved. This
checkpoint executes the first two tests in ROADMAP_2026-12-02.md.
It adds research files only; the protected sextic, q and A are unchanged.
No PR, discussion post, or human-comment reply was made.

Read these new notes first:

- [Global bad locus and coverage ledger](norm-global-bad-locus.md).
- [Selected cubic: pairing and obstruction together](selected-cubic-seed-audit.md).

## Established in this checkpoint

1. For nonzero u, the norm rank test reduces exactly from a 7-by-9
   Jacobian to a 4-by-6 quotient matrix, with still smaller root-chart
   formulas. All ten Grassmannian charts and three quadratic frames
   give a finite global cover, with u=0 handled separately.
2. All 72 existing final numerators are polynomial L^14 sections.
   Adjunction makes their associated forms regular over smooth exchange
   points of the rank-seven norm locus. The remaining polar centers
   are contained in the specified global bad locus, not arbitrary
   smooth chart boundaries.
3. The F13 census enumerated all 5,259,970 rational lines, found 1,476
   norm points, and distinguished singular total exchange points from
   singular fibers. Independent symbolic replay checked every reported
   representative. It does not prove characteristic-zero exhaustion.
4. The old inventory omitted 24 genus-ten norm curves inside X=0 or
   a=0, three copies of each of eight explicit families. Their generic
   ranks are in the report. F13 sees only their coordinate intersection
   points, so absence of generic rational points cannot exclude them.
5. Three norm copies of an explicit genus-25 curve occur outside both
   hyperplanes: line (S,-e^2S,T,cS,eS), u=vT^2, with
   c^6-(5/7)c^3e^3+e^12+e^6+1=0. Rank is six for c nonzero, and the
   transverse equation has a nonzero quadratic term. Its normalization
   and exchange geometry are still uncomputed. Its rank-five reduction
   at p=13 is a bad-reduction phenomenon within this family.
6. There are 108 exact exchange singularities above smooth norm points
   (line (S,0,T,rS,sT), u=vST, r^6=s^6=-1, v^3=5rs^2/7), with unit
   norm minor. The total space must be audited separately from the base.
7. The selected mixed cubic seed has tangent dimension four, a nonzero
   normal obstruction for A, and a nonzero dualizing pairing. The full
   28-by-28 test also proves the required distinguished direction is
   obstructed at second order. No actual positive cylinder was obtained.

## Next decisions, with concrete success conditions

The global coverage question is now a substantive missing calculation,
not a small list of old endpoints. Preserve the old local proofs and
23-dimensional conditional residue block, but do not call it complete.

- First normalize the genus-ten rank-five family in X=0 (free y), and
  the genus-25 rank-six family. Compute the exchange geometry and the
  parameter/group action. The useful output is the actual target H2,0
  block, or a proof that these strata add none; genus alone is not enough.
- Use the quotient rank equations to organize saturated characteristic-zero
  component calculations on the Grassmannian charts. Benchmark one chart
  and specify an exact certificate before committing to a large search.
  Do not request EC2 merely because the full ambient problem is large.
- Resolve the 108 smooth-base exchange cusp points, beginning with one
  symmetry orbit. Determine target contribution and form orders there.
- In parallel as a mathematical direction, the selected-cubic candidate
  needs either higher-order branch existence with nonzero generic pairing
  or a different unobstructed seed. The next finite computation would be
  the full weighted Kuranishi elimination, not just evaluating raw terms.

Even a successful positive pairing must still be extended globally and
shown to reach the exact A in the 41-dimensional target H3,1 piece. Only
then do the new upstream CechDeRham bridges become certificate steps.

## Validation and persistence

These are the verification commands with the temporary directory made portable.

```sh
workdir="$(mktemp -d)"
g++ -O3 -std=c++17 research/cyclic-triple-residual/norm_global_census.cpp -o "$workdir/norm-global-census-verified"
"$workdir/norm-global-census-verified"
python research/cyclic-triple-residual/norm_global_bad_locus.py
python research/cyclic-triple-residual/selected_cubic_seed_audit.py
```

All completed successfully. JSON reports are committed alongside their
sources. These checks are computer algebra, not Lean compilation or
kernel replay. No solution files were added, so a solve verifier run
would not be a meaningful gate here. No paid compute was used.
Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
