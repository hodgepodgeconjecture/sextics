# Continuation: the genus-34 boundary and its remaining endpoints

Prepared 2026-12-01. Read this after
[the first December checkpoint](CONTINUATION_2026-12-01_NORM_BOUNDARY.md).
The protected target is still unsolved; every earlier tracked file is
unchanged. No public post, PR, or human reply was made.

The next calculation produced an explicit normalization of an entire
open boundary family. For each r6=-1, the family is

```
X0=0, X1=r*T, Y0=s*S, Y1=S, Y2=T,
u=v*S^2, v^3=s^6+1.
```

Its two generic norm-line branches join along the connected genus-34
curve

```
v^3=s^6+1,
h^2=9*s^18+15*s^12+15*s^6+5.
```

The derivation, exact weighted chart, and all limitations are in
[the normalization note](norm-boundary-normalization.md), with the
reproducer `norm_boundary_normalization.py` and its JSON report.

The cubic action v -> omega*v fixes h. The H1,0 character dimensions
are (8,15,11) for (1,omega,omega^2), with a complete explicit basis.
This proves that the two generic transverse branches are on the same
geometric norm-line component; it does not identify that component
with the earlier F11 seed or prove global irreducibility of the whole
norm-line scheme.

Along s*v nonzero with s finite, the exchange model is transversely
A2. All 54 branch points of the double cover are smooth points of the
normalized parameter surface and have the same exchange type. Their
local resolutions contribute no R1(O). Nontrivial H1 of the genus-34
curve therefore does not itself supply the required H2,0.

Exactly 24 points of this compact parameter curve are outside that
generic calculation, for each r:

- 12 over v=0 (s6=-1), where the preceding Fermat-line charts apply
  in some exceptional directions;
- six over s=0 (v3=1);
- six over s=infinity.

These counts are on the normalized curve, not necessarily distinct
images in the original incidence. Analyze these endpoints next, then
determine the global corrected Hodge line and higher direct images.
Other singular loci of the norm-line scheme remain unaudited.

Useful observations to test, not established results: at s=0 one can
replace the normal coordinate u1 by the Y0 coefficient of T to avoid
the factor s^5 in the old chart. This endpoint also meets families of
lines with Y0 and X1 both proportional to T. At infinity, use Y0 as
the S-coordinate and Y1=S/s; the special cubic term in C vanishes to
higher order there. Neither observation is a completed resolution.

Exact symbolic checks completed locally without paid compute. The
previous Lean module was unchanged. No target HasCertificate proof,
new Lean verification, or background run is implied by this checkpoint.
