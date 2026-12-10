# A full local residue test in the protected target character

Research checkpoint, 2026-12-01. The
[coordinate-line calculation](norm-coordinate-line-boundary.md) gives
an 18-dimensional boundary block in the protected character. Eighteen
actual global degree-fourteen numerator sections now prescribe that
entire block. Their residue determinant is -592704/125, and all pass
the 34 previously controlled chart types. The older pg=2 and K3 blocks
contribute only two and three dimensions in this character. Thus the
displayed target residue problem has dimension 23 and full local rank.

This is not a global exactness or nonextension theorem. The remaining
unresolved boundaries could add poles, residues, or cohomology. It is
also not a positive support construction or a Lean certificate.

## The eighteen numerator sections

Let L be the Plucker line bundle. Use
a=p_(X0,Y0), e=p_(X0,Y2), b=p_(X1,Y2), f=p_(Y1,Y0),
and p0=p_(Y0,Y2), all sections of L. For coordinate functionals i,j,
write Uij=u(i_i(pi),i_j(pi)), a section of L2. In particular HXy=UXy,
U0=Ubb, and Uyy,Uxx are the corresponding quadratic contractions.
These definitions are global; none of the local coefficients is being
promoted to a global section by assumption.

Pad each numerator with the unique nonnegative power of p0 making
its degree fourteen. Put Ui=Uyy^(2-i)*Uxx^i for i=0,1,2. Take:

| Three numerators in each row, before padding | Role |
| --- | --- |
| HXy2*a6 times Uyy, Uxx, Uxx*b2 | even r powers, l3 residues |
| UXX*a6*Ui | even r powers, (Hc-2)l3 residues |
| e2*a6*b^(2i) | even r powers, l3+l9 residues |
| f*a8*b^(2i) | odd r powers, Hc-3-5l6 residues |
| UXb*a4*Ui*b | odd r powers, Hc-3-l6 residues |
| U0*a5*Ui*b | odd r powers, Hc-3+l12 residues |

The first row's padding exponents are (2,2,0). The remaining rows
have padding 2, 6-2i, 5-2i, 3, and 2, respectively. The exact signs
and nonzero scalar factors are retained in the saved matrix.

Every numerator has order exactly h2 in the generic coordinate-line
chart. The norm canonical residue is

\[
\frac{49}{48600r^{12}l^6h^2H_c}\,dl\wedge dh.
\]

The ordinary exchange blowup contributes h^-1. Changing its cubic
coordinates by S=lY,z=lW contributes l^-1; replacing omega_actual by
omega_D contributes V^-1. Since r12=1, the residue of a numerator
with leading coefficient h2*c is

\[
\frac{49c}{48600l^7V}\frac{dl}{H_c}\wedge\omega_D.
\]

In the common frame
(49/48600)*V2/(1+l6)2 * dl/Hc wedge omega_D, the eighteen densities
are exactly the polynomials in the table, times the stated r powers
and nonzero constants. They span the basis at the end of the previous
note. The exact 18-by-18 change-of-basis determinant is

\[
-\left(\frac{84}{5}\right)^3=-\frac{592704}{125}\ne0.
\]

The calculation includes the p0 signs and reduces r6=-1 exactly.
It does not rely on a finite-field rank guess.

## Pole audit on the controlled charts

The new audit covers eleven prior generic normalizations, the generic
old pg=2 surface, and twenty-two previously controlled special/chart
types. It recomputes the valuations of every contraction and every
new numerator, then applies the already verified canonical factors
and exchange discrepancies. The unchanged prior drivers supply their
actual charts and run their own assertions as well.

All new forms are regular on these charts except for logarithmic poles
along the intended coordinate-line surface. At its plus l=0 endpoint,
the K3 t=-3 chart gives orders (2,-1) after the two exchange blowups.
At its minus endpoint, the last rational-tail chart gives (4,-1).
The minus-one orders are exactly the intended residue divisor.

At the old generic pg=2 and K3 surfaces the new forms are regular.
Conversely, the older 54 forms have orders (8,3,0), by family, on the
new coordinate-line surface after its exchange blowup; none has a
logarithmic residue there. The old pg=2/K3 off-diagonal residue blocks
were already zero. This separates the three local residue blocks.

A diagnostic initially produced negative p-orders in two rational
bridges. Those were spurious: the coordinates satisfy hp=s3. The
correct cover is s=A*B,p=B3, and its canonical generator was already
normalized accordingly. The revised audit uses those actual toric
coordinates. This is recorded so the invalid independent-(s,p) test
is not reused.

No previously excluded parameter or remote boundary is silently
included. The 34-chart count is a count of controlled types, not a
proof that every singular norm line has been classified.

## Only five older residues have the protected character

For the projective diagonal group in the preceding note, let the
coordinate weights be (gX,gx,gw,gy,ga,0). A Plucker section pij has
weight gi+gj, and Uij has weight 2gw+gi+gj. In the affine frame
Y0=T,Y2=S, the norm ambient-volume weight minus the seven equation
weights, plus the exchange differential weight, is 4gw modulo six.
Consequently a degree-fourteen numerator of global weight W gives
a canonical three-form of weight W-14gy+4gw. This computation includes
the canonical frame; counting numerator weights alone would be wrong.

The protected A*Omega character is gX+gw. Evaluating all 18 group
elements gives exactly the following old target-character forms:

\[
H_{ay}c_0^2U_0^2p_0^6,\qquad
H_{Xy}c_0d^5U_0^2p_0^2,
\]

from the pg=2 block, and

\[
a e^3 b^i p_0^{10-i},\qquad i=0,2,4,
\]

from the K3 block. Here c0=p_(Y1,Y2), d=p_(Y0,X1), with the
unchanged preceding conventions. The older full-rank residue maps
are equivariant isomorphisms onto those displayed blocks, so these
counts give their entire target subspaces. Every one of the new
eighteen forms has the target character. The separated residue map
therefore has full target rank 2+3+18=23.

This is a smaller and more relevant test than demanding control of
every symmetry character. It still concerns only the displayed
exceptional families.

## What the next global step must establish

The practical next task is to determine whether these 23 forms are
globally logarithmic with precisely the permitted residue data on a
complete equivariant resolution, and to identify the actual global
boundary/duality map. A local full-rank residue matrix does not supply
that map or its exactness. The new Jacobian's projective completion
likewise does not resolve the surrounding threefold at V=0,
l=infinity, or its singular elliptic fibers.

If this test proves that the displayed target-character boundary
forms cannot survive globally, it would narrow or exclude this route;
it would not construct the desired certificate. If a class survives,
its Gysin image must still be paired with the exact source. The
whole-plane-section cylinder obstruction in
[the earlier gate](norm-line-cylinder-gate.md) continues to apply.

## Reproduction and credit

Run, in order, the four sources linked below. Each accepts an optional
--output pointing to a nonexistent file. Reports and independent
replays bind their source/dependency hashes and the unchanged target.

| Computation | Source | Exact report | Independent replay |
| --- | --- | --- | --- |
| Boundary and Jacobian | [source](norm_coordinate_line_boundary.py) | [report](norm-coordinate-line-boundary.json) | [replay](norm-coordinate-line-boundary-replay.json) |
| Eighteen residues | [source](norm_coordinate_target_residues.py) | [report](norm-coordinate-target-residues.json) | [replay](norm-coordinate-target-residues-replay.json) |
| Thirty-four chart types | [source](norm_coordinate_target_poles.py) | [report](norm-coordinate-target-poles.json) | [replay](norm-coordinate-target-poles-replay.json) |
| Target-character restriction | [source](norm_target_residue_characters.py) | [report](norm-target-residue-characters.json) | [replay](norm-target-residue-characters-replay.json) |

The construction uses adjunction, Poincare residues, tautological
contractions, finite-group character decompositions, and the elliptic
surface results credited in the preceding note. It builds on the
unchanged project and earlier research checkpoints. New calculations
and exposition were developed with OpenAI Codex assistance for
hodgepodgeconjecture. These are exact symbolic checks and written
geometric deductions, not Lean kernel proofs. No target-verifier run,
PR, discussion post, or paid compute is included.
