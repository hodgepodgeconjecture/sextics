# Continuation: the zero-chart affine exceptional locus is settled

Prepared 2026-12-01. This follows
[the complete generic-family checkpoint](CONTINUATION_2026-12-01_GENERIC.md).
Read [the new exceptional-curve note](norm-xy-exception-curve.md).
The protected HasCertificate target remains unsolved.

Keep the final 36-section basis from the generic checkpoint, including
its two -d6 corner replacements. No further change to those sections
was needed in this continuation.

## New result

In the X1,Y0 zero chart epsilon=s9*tau, retain all finite tau and put
lambda=9*tau/(k2*r2). The initial equations reduce to two equations
in eta,nu,lambda after five linear eliminations. Their affine curve
is a disjoint union of:

- the affine line eta=nu=0, with Jacobian determinant 18;
- the normalization of a geometrically irreducible plane quintic
  with exactly two ordinary nodes, with nine projective points deleted.

The second component has genus four. Its degree-nine map to lambda
has only five finite solutions at lambda=0; the other four approach
eta=infinity. This explains why the six finite crossing solutions
alone did not complete the exceptional fiber audit.

Use delta=3*lambda*eta2-2eta+3. The exact affine singular ideal of
the plane quintic is (delta,eta2-10eta+6). All five infinity points
of that plane model are smooth. Keeping nu separates the two
branches at both nodes. Every finite point of the original initial
curve is therefore smooth.

Consequently the full divided incidence is smooth along this entire
displayed affine exceptional locus. Its exchange is uniformly A2,
and the existing monomial numerator bounds cancel s^-29*tau^-4.
All 36 final forms are regular there, including critical points of
the curve's projection to lambda. This improves the preceding
generic-only statement for these particular exceptional curves.

## Exact next locations

The nine omitted points on the genus-four component are:

- four at lambda=0, eta=infinity, delta/eta a root of
  c4+c3-2c2+2c-1;
- one at lambda=1/9, eta=3,delta=0, with nu infinite;
- three at lambda=infinity, eta=0,delta3=-54, with lambda pole order two;
- one at lambda=infinity, the plane infinity point [delta:eta]=[1:0],
  with lambda pole order three.

There is also infinity on the rational component. The original tau
value of lambda=1/9 is k2*r2/81. The node preimages are already
included in the finite model and are not missing points.

These points require new charts and could extract further components.
The other earlier endpoints, special E values on the pg=2 surface,
and potential singular norm lines outside the displayed families
remain open as before. This is not a global pole or nonextension
theorem, nor a target Gysin calculation.

The script norm_xy_exception_curve.py replays the preceding protected
zero-chart checks, then verifies the exact resultant, singular ideal,
Hessians, node separation, and point list. Its report and replay hashes
are saved alongside the note. No prior tracked file was changed,
and no PR, discussion post, human reply, paid compute, or new Lean
target verification was performed.
