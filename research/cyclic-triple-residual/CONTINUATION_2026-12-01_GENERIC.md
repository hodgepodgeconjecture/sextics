# Continuation: all displayed generic families and a genus-82 boundary

Prepared 2026-12-01. Read
[the full new note](norm-remaining-cancellations.md). This follows
[the first pole repair](CONTINUATION_2026-12-01_POLES.md).
The protected cyclic-triple-residual HasCertificate target is unsolved.
No prior tracked file was modified; no PR or discussion post was made.

## Final residue basis to use from now on

Use the polarization repair from the preceding checkpoint for 34
sections. Replace its (i,j)=(0,0) section in each family by

```
-Hay*c0^2*d^6*p0^4
-HXy*c0*d^6*p0^5.
```

These remain global L14 sections. At the original infinity surfaces,
p0=1,d=r+epsilon30*Q,r6=-1. The differences have numerator order 46,
so all 36 residues and the exact full-rank block are unchanged.
The reason for this second repair is real: the old two corner forms
had logarithmic poles on the X1,Y0 cancellation family.

## What is now checked

All six displayed cancellation families pass the generic pole audit.
The new Y1,Y2 family has three smooth normal branches and canonical
order -2; the X1,Y1 family has one cusp branch and order -2; the
X1,Y0 family has six branches and order -4. The rank-seven Y0,Y1
parameter family has a smooth exchange fiber. The final form bounds
for the three new families are (1,1), (8,13), (1,1), respectively.
Every earlier generic chart and the earlier zero endpoints were
rechecked and remain regular.

For X1,Y0, use theta=s6/(s6+1) and the equations

```
f=eta3-9eta2+18eta-11theta+(6eta-9)nu
g=nu2+(eta2-3)nu-3eta2+8eta-6theta.
```

Eliminating theta gives a smooth projective genus-one curve E.
Its degree-six theta map has eight finite simple branch values
(theta=1 and the seven P7 roots in the report) and two infinity
points of inertia three. Theta=81/88 is only an apparent resultant
collision; its two normalization points are unramified.

The fiber product with C0:v3=s6+1 is geometrically connected.
C0 -> theta is abelian degree 18 with inertia (6,6,3) at (0,1,infinity).
Any common subfield with E is Galois and unramified at 0 and 1;
it could branch only at infinity, hence is trivial. The normalized
boundary Gamma has genus 82. Its norm-deck quotient has genus 28;
the cubic deck cover is unramified, with H10 characters (28,27,27).

The 126 simple branch points per r over the seven P7 values have
smooth normalized parameter charts after exchanging the base
coordinate. Their exchange fibers are smooth and the final forms
are regular. The remaining normalization endpoint counts per r
are 18 at s=0, 36 at v=0, and 18 at infinity.

The additional epsilon=s9*tau zero-crossing chart verifies smooth
charts at all 18 s=0 preimages per r on a birational modification.
Its volume factor is s^-29*tau^-4, its exchange is A2, and all final
forms have lower orders (14,1) or (9,1). This covers the crossings
and adjacent exceptional curves generically, NOT their whole
exceptional fibers. Other tau values and tau=infinity remain.
The smaller s4 and s6 rescalings fail because of the quadratic
and cubic X0 terms in C, respectively.

## The next unresolved step

Continue with the exceptional curves in those zero charts and the
other special endpoints. Also still open are special parameters of
the earlier Y0,Y2 normalization, the earlier v=0/infinity points,
special E values in the pg=2 extraction, and the possibility of norm
singularities outside all displayed cancellation families. Do not
confuse the complete generic-family audit with a global pole theorem.

Only a full pole/residue or duality argument can decide extension
of the exceptional two-forms. An actual Gysin calculation against
A=X0^3*Y0^3 is still required after that. The high-genus boundary
curve itself is not a target certificate or a global H20 computation.

Reproduction scripts: norm_remaining_cancellations.py and
norm_xy_zero_charts.py, with exact JSON reports and replay hashes.
These runs need seconds locally, not EC2. No new Lean proof or
protected verifier run is claimed; existing Lean partial lemmas
are unchanged. A solve still requires a clean allowed-file branch
and user review before any PR or public discussion post.
