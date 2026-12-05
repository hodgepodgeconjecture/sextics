# Continuation: toric bridge at the finite exceptional pole

Prepared 2026-12-01. This follows
[the affine exceptional-curve checkpoint](CONTINUATION_2026-12-01_AFFINE.md).
Read [the new toric note](norm-finite-pole-toric.md).
The exact HasCertificate statement remains unsolved.

## New checked local model

At lambda=1/9,eta=3,nu=infinity of the genus-four curve, set
h=1/N_old and n=s3/h. The new chart has exact relation hn=s3.
Its seven divided norm equations have a unit normal Jacobian
78732*V10*r10 at

```
E=9*V3/(k*r), tau=k2*r2/(81*V6), M=3*V,
G=3*V2/(k*r), H=-1/(18*r5), Q=1/(9*r5),
U=-1/(6*r6*V2), V3=1.
```

This is an actual etale A2 parameter model on a birational incidence
chart. The previously subleading X0 squared term forces it; completing
the old exceptional curve without changing the transverse model
would miss the new component.

The new exceptional component is rational, with coordinate E:

```
tau=k*r/(9*V3*E), G=3*V2/(k*r), M=k*r*E/(3*V2),
n=(k*r2*E2-9*r*V3*E)/V2.
```

The curve Jacobian with E free is -8748*V9*r9. Its finite E!=0
part is smooth even at the critical point of projection to n.
The point E=9*V3/(k*r),n=0 meets the old component. The ends
E=0 and infinity remain unexamined; do not identify them with older
missing points without a new chart.

## Why the 36 forms extend here

The norm dualizing coefficient is s^-23*tau^-4*n^-2, times a unit.
On h=A3,n=B3,s=A*B it becomes A^-23*B^-29. The final residue basis
from the generic checkpoint has coefficient lower bounds (17,14)
and (9,9), respectively, after these poles are cancelled.

The full covered exchange has tangent cubic

```
z3-3*V0*S2*z+k*r*A*B*S
```

and remainder divisible by A6*B6 of total degree at least 15.
The cubic surface has two A2 points. The ordinary vertex blowup is
crepant; at both singular points its exact equation is
Z3-3*V0*c2*Z+k*r*d*c + q12*d6*R. The critical section d=c=0 is
exact and the transverse Hessian is a unit. Parametric Morse gives
an A2 family, whose minimal resolution is crepant.

The mu3 cover action preserves the canonical form. After an
equivariant crepant resolution, remaining fixed-point quotients
have determinant-one types (0,1,2) or the scalar order-three type;
both admit the elementary crepant resolutions described in the note.
All 36 invariant forms therefore extend downstairs. This is a
written local geometric argument supported by exact identities,
not a new Lean theorem.

The same forms remain regular on the whole finite E!=0 part of
the rational component. The two ends, all other missing projective
points, other endpoints, and possible other singular loci remain.
No full global pole theorem, global extension/nonextension result,
or target Gysin computation follows yet.

## Reproduction and saved work

Run norm_finite_pole_toric.py; its JSON report and exact replay
hashes are saved alongside it. All earlier tracked files and the
protected (F,q,A) were preserved. No PR, discussion post, human
reply, paid compute, or protected target-verifier run was made.
