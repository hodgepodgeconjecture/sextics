# Continuation checkpoint: polar supports and the connected cubic frame

Prepared 2026-11-30 for `hodgepodgeconjecture`. This supplements the older
research-status file and takes precedence over its open questions where
the results below explicitly settle them.

**The protected target is still unsolved.** No rational primitive for
the full current equation or exact target HasCertificate theorem has
been constructed. All work is on `codex/cyclic-residual-currents` in
the contributor's fork. Existing files and the protected target were
preserved. No PR, discussion post, or human reply was made.

## Results established in this continuation

1. [The ten coordinate polars](polar-sector-obstruction.md) carry none
   of the entire 41-dimensional (3,1) sector containing the target.
   All ten complete source systems have saved nonzero rank minors,
   independently replayed. The componentwise support argument excludes
   their entire union together with X0,C7,Delta7, at every pole
   multiplicity. Do not rerun larger numerator searches on products of
   those factors.
2. [Ordinary cusp curves](cuspidal-divisor-character.md) genuinely sweep
   out a new divisor outside that union. Its universal normalization
   is birational to a P1-bundle, and the cubic deck action is on the
   rational fiber alone. Its full resolved H2,0 has no nontrivial cubic
   character. This divisor cannot serve the target, even though the
   parameter surface and evaluation have the required dimensions.
3. [The Hessian normal operator](frame-covariant-current.md) is
   compatible with the full fixed-cubic stabilizer. Its density is
   exactly the previous density modulo the incidence ideal, throughout
   the source deformation. The source multiplier and motion terms
   remain included. The explicit kernel ell_0 satisfies Pi_h*ell_0=0,
   and its constant/degree-three scalar multiples explain later rank
   deficits rather than being numerical accidents.
4. [The full degree-18 frame cover](frame-cover-connectivity.md) is
   geometrically connected. The new irreducible cubic fiber, together
   with a smooth Q(i)-rational point of the cubic-root incidence and
   the previously proved Kummer branching, closes the residual
   degree-three component question. Averaging over all frame and
   diagonal symmetries is now justified on the selected field.
5. [The large current search](frame-degree7-obstruction.md) excludes
   every polynomial coefficient field l of degree at most nine in
   `U=Pi_h*l`. It uses 3454 coefficients, 3654 jet equations, 28 known
   exact relations, and a nonzero 3427-by-3427 augmented determinant.
   Three specified Plucker denominators also fail with coefficient
   numerators of degree at most three. These are bounded presentation
   exclusions, not a pole bound or a target nonexistence theorem.

## Formal status

The preceding checkpoint's ten universal Lean lemmas in
[DiscriminantFreeCurrent.lean](lean/DiscriminantFreeCurrent.lean)
compiled and independently kernel-replayed under the pinned toolchain,
using only the permitted axioms. Their source and check logs are saved
in the branch. This continuation did not change or rerun them.

The new support, connectivity, and rank arguments are written
computer-assisted mathematics. They are not new Lean proofs. The
protected target verifier was not run because there is no target proof
to submit. A future solve must be assembled on current upstream with
the permitted solution-file boundary; this research branch itself is
not an eligible solve PR diff.

## What remains worth doing

The actual missing step is still a rational three-current identity on
the connected frame field, or a new correspondence/divisor that serves
the protected character. The field has not become rational, and no
theorem makes all its rational top forms exact.

Use these gates before another expensive construction:

- For a proposed support, compute its possible nontrivial cubic-character
  H2,0 source before treating dimension or rational curves as evidence.
- For a bounded current search, identify its new denominators or
  generators and a reason they can change the source image. The next
  compatible polynomial degree alone is not such a reason.
- For a modular rank deficit, exhibit enough exact relations to bound
  characteristic-zero rank before claiming exclusion. The new relation
  generator is an example of doing this before the large computation.
- Do not reopen the solved scalar-repair, component-stability, old-pole,
  or degree-at-most-nine projected-polynomial questions.

The full H2,0 of the resolved norm-line/exchange divisor remains a
different, incompletely audited geometric possibility; its ordinary
parameter-surface cylinder was already shown zero. No positive support
claim is made for that divisor. Its singularities and possible mixed
fiber/base contribution need a real calculation before it can guide a
certificate construction.

## Compute and saved state

The largest new run completed locally in about six minutes with an
8 GiB address-space cap. All stated runs are finished. No EC2 or other
paid compute was used, and no present calculation justifies requesting
256 vCPUs.

Scripts, determinant packets, reports, proofs, and reproduction commands
are committed in this directory. Large compressed jet matrices were
temporary intermediates and can be regenerated with the saved scripts;
the compact committed packets record their exact hashes and selected
minors. PRs and discussion comments remain subject to the user's review.
