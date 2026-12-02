# Continuation: repaired residues and the next global pole audit

Prepared 2026-12-01. This follows
[the endpoint checkpoint](CONTINUATION_2026-12-01_ENDPOINTS.md).
The exact cyclic-triple-residual HasCertificate statement remains
unsolved. All earlier tracked files were preserved. No PR, discussion
post, human reply, paid compute, or continuing background run is implied.

Read [the new pole note](norm-boundary-residue-poles.md) and its exact
script/report, norm_boundary_residue_poles.py and
norm-boundary-residue-poles.json.

## New facts

The original 36 residue forms have real poles on another cancellation
family: X0=0,X1=sS,Y0=rT,Y1=S,Y2=T,u=vS2, with r6=-1,v3=s6+1.
Its generic normalization has exactly three branches, of multiplicities
1,1,2. Five variables eliminate linearly; the residual two quadrics
are coprime and give total multiplicity four, exhausted by the three
explicit unit-Jacobian charts. The exchanges are A1,A2,E6 and the
canonical three-form orders are -2,-3,-5. The old i=5,j=2 first-family
numerator has valuation zero and hence those actual poles.

Polarizing u supplies global L2 sections
Hay=u(i_Y1(pi),i_Y0(pi)) and HXy=u(i_X0(pi),i_Y0(pi)). Replace the
old degree-14 numerators by

```
Hay*c0^2*d^i*U0^j*p0^(10-i-2j)
HXy*c0*d^i*U0^j*p0^(11-i-2j),  i=0..5, j=0..2.
```

Their infinity initial terms are still epsilon16*N and epsilon16*E*N.
The differences from the original forms have numerator order 25,
so all 36 residues and their full rank are unchanged. The new forms
are regular on all three generic branches of the new family, all
five previously displayed generic charts, and the resolved s=0
endpoints. The note gives the exact lower-bound table. Do not keep
using the original numerators for a global logarithmic-form claim.

There are at least 36 displayed pair-cancellation curves, six for
each pair of X1,Y0,Y1,Y2. In pair order
(X1,Y0),(X1,Y1),(X1,Y2),(Y0,Y1),(Y0,Y2),(Y1,Y2), their generic
norm-incidence ranks are 5,6,6,7,5,6. All have exact monomial minor
proofs. This is not a classification of every singular line, and
parameter smoothness in the rank-seven case does not settle the
exchange threefold.

## Concrete remaining work

Continue the pole audit with the repaired 36 sections. The generic
(X1,Y0), (X1,Y1), (Y1,Y2), and exchange over (Y0,Y1) cancellation
families still need calculation. Also unresolved are the finite
excluded parameters of the new Y0,Y2 family, the older omitted
endpoints, special E values of the pg=2 extraction, and the possibility
of singular lines outside the displayed families.

Only after controlling all other poles and residues can one use the
full residue/duality map to decide whether the exceptional two-forms
extend globally. A global Gysin calculation against the fixed source
is still further work. The pg=2 surface is contracted to a point of X;
neither its forms nor the rank-36 local residue block alone supply a
certificate. The actual source deformation still lifts as recorded
in the endpoint note.

The new exact script runs in a few seconds locally. No EC2 is warranted.
All old Lean partial-current files are unchanged; no new target proof
or protected verifier run exists. A future solve still needs a clean
allowed-file branch from current upstream and user review before any
PR or public discussion post.
