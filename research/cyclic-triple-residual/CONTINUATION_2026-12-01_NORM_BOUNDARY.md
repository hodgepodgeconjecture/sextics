# Continuation: norm-line compactification and boundary resolution

Prepared 2026-12-01 for `hodgepodgeconjecture`. This supplements
[the preceding checkpoint](CONTINUATION_2026-11-30_COVARIANT.md).
The protected target remains unsolved. Upstream main was checked and
remains at 087bf472ac9aa8cd20792f8b646c1de1962266de.

## What this continuation established

Read [the mathematical note](norm-line-boundary-resolution.md) first.
The earlier norm-line note's unresolved positivity assumption is now
settled: the full norm-line scheme is finite over Gr(2,5), and the
Plucker line on a smooth resolved surface component is big and nef.
Its inverse has H0=H1=0 by Kawamata--Viehweg and Serre duality.

The remaining singularity assumption cannot be skipped. There are 108
Fermat lines with u=0 in X0=0, arranged in three pairings of the four
remaining base coordinates. Their complete incidence ranks are 5,5,6,
respectively, rather than the expected seven. These ranks have exact
monomial minors over all r6=s6=-1.

For the rank-six pairing, an exact weighted chart has equation orders
(3,3,3,3,6,9,12), a nonzero seven-variable initial Jacobian, and a
nonzero pointed-evaluation minor. It describes an actual divisorial
norm-line component. At a generic point of its parameter boundary,
the naive exchange model has a simple elliptic transverse singularity,
with discrepancy -1. The regular elliptic differential is epsilon
times the old differential; the Hodge line acquires a boundary correction.

The exceptional elliptic surfaces in that chart are nevertheless
rational elliptic surfaces. Their short Weierstrass coefficients have
degrees (2,4) in a rational direction parameter, and their Hodge line
is O_P1(1). Thus H2,0=0 for all 36 root choices. At r=s=i, the exact
discriminant is squarefree of degree eight, with eight I1 fibers and
one IV fiber at infinity.

For the other two pairings, the generic charts yield:

- six rational exceptional parameter curves, with smooth exchange
  total space at their generic points;
- a fixed j=0 elliptic curve over a rational parameter, producing an
  exceptional surface birational to E times P1 and hence H2,0=0;
- a D4 transverse rational-double-point model on the other generic
  component.

The quadratic term k*X0^2*Y0*Y1*Y2^2 is essential to the second
rank-five calculation. It forces weights two for u and three for the
kernel direction. Do not replace that calculation by ordinary scaling.

## Checks and limitations

The two exact symbolic audits read the protected target and retain 5/7:

```sh
python research/cyclic-triple-residual/norm_line_boundary_audit.py
python research/cyclic-triple-residual/norm_line_rank5_boundary.py
```

Their saved JSON reports contain the original-equation valuations,
initial systems, nonzero minors, exceptional equations, and precise
scope. The optional --output flag creates a new path exclusively.

No identification with the earlier F11 norm-line component is claimed.
No global component count, global normalization, full resolution, or
full H2,0/Gysin computation was completed. The H2,0 of a displayed
exceptional surface is not the H2,0 of the resolved threefold.
Neither the scalar-current exclusion nor the bounded current search
needs to be reopened because of these calculations.

The old Lean partial-current module was unchanged. No new Lean theorem
or protected target verifier run is claimed. These are written geometric
arguments with exact symbolic checks, not a HasCertificate proof.

## Next work that can change the result

Normalize and resolve the omitted intersection points of these boundary
components, including the points outside the chosen kernel charts.
Determine the corrected Hodge line and any remaining R1/R2 sheaves,
including their extensions at those points. For the completed elliptic
surface models already calculated, their own R1 bundles are O(-1) and
O on P1, so their H1 vanishes. This does not determine the full
resolution's higher direct images across the omitted loci.

A global support conclusion needs that calculation plus an audit of
other norm-line singularities. If it vanishes, this candidate can be
set aside rigorously. If a character-compatible H2,0 contribution
survives, compute its actual Gysin image before attempting a certificate.

All work is on the existing contributor research branch. Existing
tracked files and the target are unchanged. No PR, discussion post,
or human reply was made. No EC2 or paid compute was used, and no
background calculation is left running by this checkpoint.
