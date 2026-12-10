# An invariant octic over the five-adic rationals requires at least four residue coordinates

Use the primitive 36-coordinate model for the invariant octic denominator of the protected target. Normalize its first unit coordinate to one. All 116,796 projective residue points with at most three nonzero coordinates are excluded, with arbitrary higher digits and arbitrary numerator pole order. The support bound is in this specific basis at five. It applies to rational denominators as well, since the ordinary numerator equations at a fixed denominator are linear over its field of definition.

The [two-coordinate census](octic-two-coordinate-residues.md) together with the [binary plane exclusion](octic-binary-residue-plane.md) handles all 2,556 points with one or two nonzero coordinates. For support of size three there are $4^2\binom{36}{3}=114240$ points. Skip the 16 points on the binary plane and any point in the [eight excluded families](octic-rational-shear-exclusion.md), using each family's annihilating linear forms for membership. Among the other points, 6,308 satisfy the 62 invariant denominator quadrics modulo five, 128 allow a first correction through 25, and 96 survive affine-linear consequences of the denominator equations through 125.

Those 96 have six possible supports. Take any two of the three coordinates $20,21,22$, and adjoin either coordinate $19$ or coordinate $24$. All 16 projective coefficient choices on each such support pass these initial filters. At each of the 96 points the undivided ordinary residual increases the rank of the numerator matrix modulo five, so an integral numerator fails immediately. For a numerator with a pole use the [leading vector test](octic-shear-pole-tests.md), allowing the residual in the span at the first divided equation so that a pole of order one is included. At 64 points the possible leading vector space is zero. At the other 32 it has dimension one. Restrict the first denominator correction to the affine slice for that unique projective direction and impose the denominator quadrics through 125. No first correction survives.

The replay for the three-coordinate count is independent of the choice of higher denominator digits. For the complete bound, replay the two earlier results linked above as well.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_three_coordinate_residues.py
```
