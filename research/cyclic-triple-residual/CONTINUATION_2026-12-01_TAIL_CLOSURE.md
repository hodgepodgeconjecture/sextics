# Continuation: the genus-four rational tail now closes

Read [the new note](norm-genus4-tail-closure.md), following
[the previous checkpoint](CONTINUATION_2026-12-01_GENUS4_ENDS.md).
The HasCertificate target is unsolved; local residue rank remains 54.

Two exact charts close the old epsilon=infinity point and the last
rational component added there. First use epsilon_old=1/q,
p_old=q*A,M_old=M/q. Normal Jacobian 19440V9r11/7 for every
finite A on q=0; canonical 1/(D4*q7*A24); form bounds
(6,17),(3,10),(3,13). At A nonzero the exchange is exact A2.

At A=infinity use q_old=e*p4,A_old=1/p and eliminate u0 and u1
exactly, with determinant 9V4. Normal Jacobian 2160V5r11/7,
canonical -1/(9D4V4e7p2), form bounds (6,9),(3,4),(3,1).
No further exceptional parameter curve is introduced. Both crossings
use weights (2,1,2,2), discrepancy zero, followed by an A2 chart
or a smooth cubic-cone blowup of discrepancy -1. All 54 forms stay
regular, including quotient charts.

The last p=0 curve meets the coordinate-line locus
X=l*S,x=r*T,a=0,y=T,b=S,V3=1+l6. Its remote points need a
separate calculation. Preliminary scratch work suggests that its
two normalized branches form another genus-34 curve and that the
exchange exceptional cubic varies nontrivially. Those structural
claims are not part of this checkpoint's checked script yet.

Still open: that coordinate-line geometry; the separate old affine-line
infinity; older rational-elliptic tails at q=infinity; the extra G=0
attachment; other old or undisplayed loci; then global residue/duality,
target Gysin, and Lean. Read the new report and replay for exact
checks and dependency hashes. No existing files or target were changed.
