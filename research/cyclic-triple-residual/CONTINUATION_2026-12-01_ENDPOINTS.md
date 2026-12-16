# Continuation: resolved zero endpoints and a nonzero exceptional H2,0

Prepared 2026-12-01. This follows
[the genus-34 checkpoint](CONTINUATION_2026-12-01_NORMALIZATION.md).
The exact HasCertificate target remains unsolved. No earlier tracked
file was modified, and no PR, discussion post, or human reply was made.

Read [the endpoint note](norm-boundary-endpoint-surfaces.md) first.

## New results

All six s=0 preimages on the genus-34 curve, for each r6=-1, have
explicit smooth normalization charts. Use the two Y0 coefficients
s,t, with u1=s2*t*M (not s4*t*M). The divided incidence has a unit
Jacobian at V3=1,N2=5/V. The exchange is transversely A2 at each
endpoint and is smooth elsewhere on its fiber. Thus the remaining
endpoint count for this boundary family is 18 per r: twelve over
v=0 and six over infinity.

A new infinity chart extracts an exceptional surface with h20=2.
Its epsilon orders for the norm equations are
(24,14,10,15,20,25,30). The chart uses Y0=S,
Y1=epsilon2*S+epsilon7*B*T and X0=epsilon4*E*S+epsilon9*G*T.
The generic initial Jacobian is nonzero.

Before descent the exceptional parameter curve is

```
B^2 = -k*E*(E+r)^2*(2*E+r)^2 / (3*c(E)),
c(E)=3*E^3+2*r*E^2+6*r^2*E+6*r^3, k=5/7.
```

It has genus one, but it is an auxiliary double cover. The chart
involution changes the signs of epsilon,B,G,P,R,Y and fixes E,Z.
After quotienting, the actual exceptional surface over P1_E has
global minimal equation

```
y^2=x^3+144*k^2*r^4*E^4*(E+r)^2*(2*E+r)^2*c(E)^2.
```

It has two IV* and five IV fibers, Hodge O(3), chi(O)=3, q=0, pg=2.
Two holomorphic forms are dE wedge dx/y and E*dE wedge dx/y.
An independent degree-three product cover uses
c0^3=12*k*r^2*E^2*(E+r)*(2*E+r)*c(E), a genus-five curve,
and the fixed elliptic curve Y2=X3+1. The invariant product-form
dimension is again two. This verifies that the forms survive the
finite quotient rather than belonging only to an auxiliary cover.

The minimal relative elliptic differential is epsilon3 times the
naive one. Thus a multiplicity-three Hodge correction is genuinely
present at this generic parameter-boundary component.

## Important limits

The exceptional surface evaluates to the point
[0:r:0:0:0:1] of X. Its pg=2 is NOT a nonzero target Gysin result.
It is not yet known whether its forms extend to global forms of the
resolved norm-line divisor or survive the relevant boundary maps.
Do not identify H2,0 of this surface with H2,0 of the threefold.

The source deformation F-lambda*A lifts: replace the auxiliary root
equation by V3=1+epsilon12-lambda*epsilon12*E3. All seven initial
equations remain unchanged. The pointed numerator has order 42,
but no support or Gysin conclusion follows from that number alone.

The full infinity endpoint resolution is not complete. Special E
values, the other endpoint branches, and other singular loci still
need analysis. The 18-point count was reduced only by settling s=0;
the new exceptional surface is an extracted component, not a claim
that the six infinity endpoints are all resolved.

## Concrete next step

The continuation also constructed a full rank-36 local canonical
residue block; see [the residue note](norm-boundary-residue-block.md).
The canonical three-form has epsilon order -17. The global L14
numerators U2*c0^3*p0^9 and U2*e*c0*p0^10 have order 16 and give the
two holomorphic residues, with nonzero common factor
-1/(972*k^2*r^10*V^2). Multiplying by d^i*U0^j, with appropriate
p0 padding, i=0,...,5 and j=0,1,2, prescribes all 36 residues at the
six r and three V centers. The characteristic-zero argument is two
Vandermonde tensor products; both modulo-13 determinant blocks are one.

This is a local residue block, not a global nonextension theorem.
The other poles of these rational three-forms remain uncontrolled.
Audit them before applying a global residue sequence or duality.

Determine the extension/boundary map for the two explicit holomorphic
forms, keeping the entire multiplicity-three Hodge correction and
the contraction to X in view. The completed exceptional surface's
own R1 over P1 is O(-3), with H1 dimension two, so the earlier
H1=0 shortcut does not apply. This is not yet an identification of
the full resolution's R1 sheaf: its thickening and extensions at
special points may matter.

The generic chart and source motion provide exact inputs for that
calculation. If global forms survive, compute their actual Gysin
pairing with the protected source. If they do not, record the
obstruction and finish the remaining normalization audit.

Reproduce with `norm_boundary_zero_endpoint.py` and
`norm_boundary_infinity_surface.py`, then
`norm_boundary_residue_block.py`; all have saved JSON and replay
checks. Existing Lean partial-current files were unchanged. No new
Lean target proof, protected verifier run, paid compute, or continuing
background calculation is implied by this checkpoint.
