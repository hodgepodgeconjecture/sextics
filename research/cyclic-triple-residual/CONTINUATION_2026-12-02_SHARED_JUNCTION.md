# Continuation: the shared junction and its elliptic component

The protected target remains unsolved. This is an additive research
checkpoint, not a solve submission. No PR, discussion comment, or human
reply was posted. The latest completed source is norm_shared_junction.py;
read [its explanation](norm-shared-junction.md) and
[report](norm-shared-junction.json).

The environment restarted from the old 710d7a4 checkout. The saved fork
head 22d50bfd was fetched and used in a new local working branch before
any work. That old checkout was not taken as the current research state.

## Verified progress

- At each shared line (0,S,T,rS,0), r^6=-1, u=vT^2, the first weighted
  extraction has a rational component and two repeated axes. The repeated
  axes were not incorrectly classified as resolved rational components.
- One repeated component normalizes to the elliptic curve
  W^2=(p+1)(117p^2-95). Its exchange surface is birational to E1 times the
  fixed smooth elliptic E0. There are eighteen such surfaces across r,v,
  with a three-dimensional protected-character H2,0 block.
- The other repeated component has a rational double-cover chart whose
  deck involution identifies the two signs. Its quotient boundary is
  birational to P1 times E0 and has pg=0.
- All 72 existing forms are regular on the three controlled normalized
  loci. Their minimum orders are (20,19,20,8), (35,31,26,5), and
  (44,45,50,29). These strata add no component residue for those forms.
- The genus-25 infinity attachment is p=-1 on the elliptic component.
  Its exact full-polynomial family and unit cubic jet extend the earlier
  ordinary-cusp normalization through the attachment. The normalized
  base and exchange space are smooth there. This closes those six
  genus-25 infinity attachments, not every point over the original six
  junctions.

## Next step

Work at the common origin p=q=d=0 of the first exceptional model.
Match its branches to the p=0 points of the elliptic curve and the d=0
endpoint of the rational quotient. Then handle the complementary
weighted-projective points and the rational/elliptic intersections.
The note lists their parameters explicitly. Do not duplicate one
intersection as several independent endpoints without checking its maps.

The new three-dimensional block and the older five-dimensional block are
intrinsic vertical-boundary cohomology. They are not positive supported
classes. A solution still requires a global extension/nonvanishing test,
exact membership of A, and the Lean certificate. The old local residue
block is still conditional on global coverage; do not call it globally
exact on the basis of this checkpoint.

## Validation

The full source passed all exact assertions, including every coefficient
of the protected incidence, all normalizations on their stated open
loci, the attachment jet, all 72 numerator bounds, and all G18 character
signatures. The source/report hash binding and unchanged protected files
were checked. No Lean or solve-verifier success is claimed.

Keep future checkpoints additive on the fork. PRs and discussion posts
require user review. No paid compute is needed for the present local
calculations. Prepared with OpenAI Codex assistance for
`hodgepodgeconjecture`.
