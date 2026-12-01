# Kernel-checked partial-current reduction

Research checkpoint, 2026-11-30. Ten universal identities from
[the explicit partial current](discriminant-free-current.md) now compile
without warnings under the repository's pinned Lean 4.36.0 toolchain
and pass independent `leanchecker` replay. This is not the protected
HasCertificate theorem, and the remaining primitive is not assumed to exist.

The source is [DiscriminantFreeCurrent.lean](lean/DiscriminantFreeCurrent.lean).
The [check report](partial-current-lean-checks.json) binds its SHA-256,
the pinned mathlib revision, the audited axioms, and timings. All ten
theorems use only `propext`, `Classical.choice`, and `Quot.sound`.

## What is proved

In a characteristic-zero field, take a derivation L with

\[
L(\beta)=H\ne0,\qquad L(C)=0,\qquad w^6+\beta w^3+C=0,
\]

and assume `w*(beta+2*w³)` is nonzero. Put

\[
\delta f=\frac{H L(f)-fL(H)}{H^2},\qquad
N=H L(A)-A L(H),
\]

\[
T=-\frac{30w^4+6\beta w}{(6w^5+3\beta w^2)^3},\quad
P=-\frac1{3w^5(\beta+2w^3)},\quad Q=-\frac1{5w^5}.
\]

The assembled theorem `weighted_partial_current` proves

\[
A T=\delta(A P-\delta(A)Q)
-\frac{H L(N)-3N L(H)}{5w^5 H^4}.
\]

The displayed remainder is present in the conclusion. The theorem has
no premise supplying a solution of another differential equation.

The supporting lemmas derive the w-derivative from the root relation,
prove the two rational antiderivatives, and check the product rule with
the volume correction. The determinant-frame lemmas separately prove
that

\[
E=\frac{D_yC}{H}D_x-\frac{D_xC}{H}D_y,
\qquad H=D_x\beta D_yC-D_y\beta D_xC
\]

satisfies `E(beta)=1`, `E(C)=0`, and, when the mixed C-partials commute,

\[
D_x(D_yC/H)-D_y(D_xC/H)=-E(H)/H.
\]

This is the correction needed to interpret the scalar identity as a
divergence relative to the base-coordinate volume.

## Scope of the formalization

These are field and derivation identities. The previously saved SymPy
calculation binds the explicit beta,C,H,A formulas to the protected
record. This new Lean module does not construct the protected sextic's
function field, formalize its de Rham complex, or turn a primitive into
a legal homogeneous certificate. Above all, it does not integrate the
nonzero remainder. No `proof.json`, solution submission, or protected
instance-verifier pass is claimed.

The runner uses the committed toolchain, Lake manifest, and Lean options;
it creates temporary compiled files and records only textual results.
Reproduce after obtaining the pinned dependencies with:

```sh
python research/cyclic-triple-residual/run_partial_current_checks.py --lake /path/to/pinned/bin/lake
```

The mathematical input is the standard differentiation of a simple
residue and integration by parts, as explained in the preceding note.
The explicit reduction and Lean proofs were developed with OpenAI Codex
assistance for `hodgepodgeconjecture`. Existing files are unchanged.
