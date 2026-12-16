# Continuation: the displayed target residue problem has dimension 23

Read [the target test](norm-target-character-residue-test.md) and
[the coordinate-line geometry](norm-coordinate-line-boundary.md).
The protected HasCertificate statement remains unsolved.

The preceding tail closure is committed at
1bf7532da54eabd00521a5386e46a2ba24da8293. The coordinate-line locus
reached there is now identified exactly. Its normalized base is
V3=1+l6,Hc2=5l18+15l12+15l6+9, genus 34. Its exchange Jacobian is
an untwisted degree-18 base change from an elliptic surface over a
genus-one curve. Its minimal fibers are 378 I1 and 15 I0*, chi=39,
pg=72 per r. This does not resolve the ambient threefold remotely.

The V-deck character dimensions are (24,26,22). Across all six r
components, the protected G18 character has dimension 18. Eighteen
honest global L14 numerators prescribe it, with exact determinant
-592704/125. Their 34-chart audit passes; only the intended new
coordinate-line logarithmic poles occur on those charts. All prior
endpoint and missing-family exclusions persist.

The canonical-frame character was independently computed, not
inferred from numerator weights. Of the old 36 pg=2 forms, only
family0 (i,j)=(0,2) and family1 (5,2) have the target character.
Of the old 18 K3 forms, only (i,j)=(0,0),(2,0),(4,0) do. The new
18 all do. All three local residue blocks are separated, giving
a full-rank 23-dimensional test on the displayed target subspaces.

Do not conflate the Jacobian's pg=72 per component, the six-component
target block of dimension 18, and the combined displayed target
dimension 23. These count different objects. Nor does local residue
surjectivity prove global nonextension or produce a positive support
class. The eventual global boundary/duality map and target Gysin
calculation are still needed.

Next priorities:

1. Use the 23 target-character forms, preserving the exact canonical
   linearization, to focus the global logarithmic-form audit.
2. Resolve the new coordinate-line ambient endpoints V=0,l=infinity
   and singular elliptic fibers; the complete Jacobian fiber table
   now constrains their possible correction data.
3. Close the previously listed independent gaps: old affine-line
   infinity, the rational-elliptic q=infinity tails and extra G=0
   attachment, other old endpoints, and undisplayed norm singularities.
4. Establish the actual global residue exactness/duality statement.
   Only then decide whether a target-character global form survives.
   A positive answer still needs its exact Gysin pairing and Lean;
   a negative answer excludes this route, not the target itself.

Four new sources, reports, and independent replays support this
checkpoint. The source helpers and protected (F,q,A) are unchanged.
No discussion posts, PR, human replies, or paid compute are authorized
by this checkpoint; the user's review requirement remains in force.
