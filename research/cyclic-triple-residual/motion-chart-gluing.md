# Local obstruction checks for the source-matching motion

Research checkpoint, 2026-11-29, prepared by OpenAI Codex for the contributor.
This refines `source-motion.md`; it does not supply a rational current.

Let X denote the incidence coordinate xi, let Delta be its cubic
discriminant, and put \(W=\nabla X\times\nabla\Delta\) in the three
endpoint coordinates. On the locus where these gradients are independent,
let \(V^{(i)}\) be the source-matching motion whose i-th component is zero.
It is defined when the corresponding two-by-two minor, equivalently the
i-th component of W up to the chosen ordering, is nonzero.

All these motions solve the same two algebraic constraints. Therefore
\[
V^{(j)}=V^{(i)}+h_{ij}W,\qquad
h_{ij}=\frac{V^{(j)}_i-V^{(i)}_i}{W_i}.
\]
The division is only used on the overlap of the charts. Define
\(R_i=k_0^3/(2X^3)-\operatorname{div}V^{(i)}\). Since div W=0,
\[
R_j=R_i-W(h_{ij}).
\]
The repair equations \(W(g_i)=R_i\) agree under
\(g_j=g_i-h_{ij}\), giving exactly the same final vector field.
The script checks all nine rational transition identities with arbitrary
independent gradients and arbitrary two-component source forcing, as well
as the differential divergence identity.

## What this says about poles

On a smooth normalized fiber curve with X and Delta fixed, let eta be the
rational differential dual to W, so eta(W)=1. Then the remaining
integration problems use \(\omega_i=R_i\eta\), and
\[
\omega_i-\omega_j=dh_{ij}.
\]
Suppose W is regular and nonzero at a point, one motion chart is regular
there, the incidence source derivatives are regular, and X is a unit.
In that chart omega is regular. In any other chart its pole differs from
this regular form by an exact differential, which has zero residue.
Thus a vanishing chosen two-by-two minor by itself cannot supply a local
residue obstruction to the repair equation.

This does not classify the zeros or poles of W on the compactification,
prove source regularity at every incidence boundary, or remove compact
cohomology. A nonzero global de Rham class can remain despite zero local
residues. The statement is limited to the displayed regular overlap
conditions; it is not a proof that the repair equation is solvable.

## Relation to the other leads

- The three-component motion lead should next inspect genuine boundary
  behavior or its global differential class, not merely poles created by
  choosing a motion chart.
- The sheet-transport lead now has a verified separating discriminant
  divisor; see `single-sheet-zero.md`. `sheet_discriminant_audit.py` checks finite endpoint fibers
  using multiplication matrices, original equations, basis reconstruction
  and a trace pairing. A count of 120 free truncated monomials alone is
  not accepted as a finite-algebra certificate.
- The earlier global Kummer pairing is still uncomputed. Neither these
  chart identities nor finite endpoint traces replace its full residue sum
  or its holomorphic-remainder check.

Two prime-13 fiber presentations were rejected: both have 120 free
monomials at degrees 12 and 13 but transition rank only 104. The script
records the rejection instead of producing invalid multiplication matrices.
This is a failure of these presentations to give the desired algebra; no
specific geometric cause is inferred. It illustrates why removing one known
bad-prime factor is not a complete good-reduction audit.

At prime 67, the control fiber (X,K,L,z)=(1,1,2,0) has a verified algebra
of dimension 120. Its trace pairing has rank 120, so the finite algebra is
reduced; discriminant multiplication has rank 120, so Delta is a unit.
This gives a valid control fiber, not a witness of a single-sheet zero.
All 84 eligible rational endpoints over this field, with K=1,L=2,
were checked. Every one has trace-pairing rank 120 and discriminant
multiplication rank 120. This screen did not find the desired witness.
The full bounded screen is recorded in `sheet-fiber-screen.json`; its
scope excludes extension-field endpoints and other parameter values.
Varying L then supplied a witness on the second tested fiber, at
(X,K,L,z)=(24,1,21,31). The simple-zero and lifting checks, and their
consequences for scalar transport, are in `single-sheet-zero.md`.

## Reproduction and limits

```sh
python3 research/cyclic-triple-residual/motion_chart_gluing.py
python3 research/cyclic-triple-residual/sheet_discriminant_audit.py
python3 research/cyclic-triple-residual/sheet_discriminant_audit.py --prime 13 --xi 9 --L 2 --z 1 --output /tmp/rejected-a.json
python3 research/cyclic-triple-residual/sheet_discriminant_audit.py --prime 13 --xi 2 --L 1 --z 1 --output /tmp/rejected-b.json
python3 research/cyclic-triple-residual/sheet_fiber_screen.py
```

The screen fixes K=1,L=2 and prime 67, lists the eligible nonzero-X endpoint
points with w nonzero, shuffles using seed 17, and stops at the first
verified fiber with noninvertible discriminant. Each individual run has a
60-second timeout. Use `--maximum 8` for the shorter initial experiment.

The construction uses standard linear algebra, divergence, and the fact
that exact rational differentials have zero residues. The finite algebra
builds on the already supplied `finite_curve_algebra.py`; original target
binding and mathematical attribution remain in `algebraic-curve-model.md`
and README.md. No protected file, Lean target theorem, discussion post or
PR is changed by this research checkpoint.
