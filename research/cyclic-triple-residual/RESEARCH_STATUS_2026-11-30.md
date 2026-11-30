# Cyclic residual: research status and continuation map

Prepared by OpenAI Codex for `hodgepodgeconjecture`, 2026-11-30.
Read this before resuming the research. Older files are preserved as
dated records; their phrases such as "latest", "unsolved scalar test",
and "next decisive calculation" are not automatically current.

**The protected target is still unsolved in this research branch.**
We have excluded a substantial scalar ansatz and have an explicit full
three-current problem. This checkpoint also supplies a fixed-cubic
presentation of that full problem with its actual source density checked.
No rational current or target-specific Lean existence proof is supplied.

## Fixed task and publication boundary

- Instance: `cyclic-triple-residual`, q=1, A=X0^3 Y0^3, coupling 5/7.
  The exact F and variable order are in the unchanged
  [record](../../data/cyclic-triple-residual/instance.rec).
- Its recorded git blob is `11cfa831a163dfd3c9fc60fae9cbbfee7b6d180e`.
  The preceding checkpoint checked upstream's instance directory: only
  the four record files were present. Recheck upstream before submission;
  this is not a perpetual claim about its status.
- Working fork: `hodgepodgeconjecture/sextics`, branch
  `codex/cyclic-residual-currents`. This checkpoint extends
  `f89c0412a3fab5b7963b4d9602016e5b3a054d2b`.
- The user authorized research checkpoints on this branch. PRs,
  discussion posts, and replies to humans require the user's review.
  Preserve existing files; this checkpoint adds files only.
- This research branch is **not a solve-eligible PR diff**. A future
  solution must be assembled on current upstream with only the permitted
  files and exact `HodgeComputer.HasCertificate` theorem, following the
  then-current CONTRIBUTING.md. Do not submit these research scripts as
  solution files or edit the target/verifier/generated atlas.

## What is established, and by what kind of evidence

| Result | Evidence and scope | Main record |
|---|---|---|
| Free weighted-line quotient geometry is available, but does not directly serve this character | Accepted companion construction and source-character audit; cubic pullback serves X2 exponent 2 modulo 3, whereas A has exponent 0 | [README](README.md#fixed-inputs-and-prior-work), copied companion explanation in `inputs/` |
| Actual source reduces to the cubic compact part and a twisted three-current equation | Exact symbolic identities, source jets, and universal Lean identities; target incidence/closure are not formalized | [README source transport](README.md#exact-source-deformation-removes-the-residue-component), [source motion](source-motion.md) |
| The selected incidence field and sixth-root extension are nontrivial and connected in the audited projection | Written algebraic argument, irreducible fiber certificates, smooth seed and simple discriminant witness; distinguish the different curve projections | [incidence irreducibility](incidence-irreducibility.md), [Kummer witness](kummer-branch.json) |
| The source-matching scalar repair has no rational primitive in characteristic zero | Written proof plus completed exact arithmetic, controlling bad denominators; not Lean checked | [scalar nonexactness](scalar-repair-nonexactness.md), [denominator bridge](primitive-denominator-bridge.md) |
| Restoring both transverse components gives an equivalent full-current equation | Exact algebraic derivation and symbolic checks; no solvability claim | [transverse repair](transverse-repair.md) |
| A fixed-cubic cover presents the full source as an ordinary rational three-form with a specified multiplier | New algebraic derivation, symbolic target/source binding, group/determinant checks and independent seed derivative checks | [fixed-cubic frame](fixed-cubic-frame.md) |
| Nine universal Lean lemmas compile and replay with allowed axioms | Historical recorded Lean 4.36.0 check, not rerun in this checkpoint; all existence obligations remain hypotheses | [Lean checks](lean-checks.json), [Lean source](lean/CyclicCubicReduction.lean) |

"Exact arithmetic" means exact calculations in the stated rational or
finite field. A finite-field check is not silently promoted to a
characteristic-zero theorem. The accompanying lifting and degree
arguments must be read where such an implication is asserted.

## The decisive scalar result and its meaning

The source-matching motion imposed V(xi)=xi_s and V(Delta)=Delta_s.
On the curve with xi and delta=Delta fixed, this left D_K g=f.
At the verified prime-13 branch K=1+t, the coefficients of f at
t^(13^r-1), r=1,...,6, are

\[
(5,11,7,1,3,1).
\]

The last coefficient is nonzero at precision 13^6=4,826,809.
The independent degree certificate bounds the total pole degree of any
characteristic-zero primitive by 4,128,768. The denominator lemma forces
a primitive to have degree at least 13^6. These bounds contradict each
other. The argument treats generic xi and delta through an etale
parameter chart; it does not infer generic nonexactness from a single
numerical characteristic-zero fiber.

This closes the rational scalar-repair question for this ansatz, including
arbitrary denominators. Changing rational motion charts adds an exact
term and cannot rescue it. A finite algebraic extension cannot rescue
the same differential either, because normalized trace descends primitives.

It does **not** exclude arbitrary three-component currents, other
correspondences, or the protected certificate. It also does not retroactively
complete every other older one-variable test in a different projection.
The old curve fixing K,L and the repair curve fixing xi,delta are different.

The deep run finished: 2,067.565 seconds, peak RSS 6,123,572 KiB, two
FLINT threads, 7 GiB address-space cap. Its final report is
[deep-jet-13-power6.json](deep-jet-13-power6.json). Every incidence equation
after each Newton step and all five final linear solves were checked.
There is no outstanding process from that run. No EC2 was needed.

## The full problem we should now attack

In the actual incidence field E, with rho the endpoint volume density,
the current equation is equivalent to

\[
\boxed{D_KG+D_\xi U+(D_\delta-1/(6\delta))V=f/\xi^5.}
\]

All three unknowns are free rational functions. The nonzero relative
class of f may still be removed by the two transverse derivatives.
In H=E/D_K(E), the question is whether [f/xi^5] is in
D_xi H+(D_delta-1/(6delta))H. This is a reformulation, not a vanishing
theorem. With unrestricted rational poles, H is not being claimed finite
dimensional. A finite-dimensional de Rham calculation needs a specified
open and an argument about allowed poles.

The new [fixed-cubic presentation](fixed-cubic-frame.md) makes the same
full problem more concrete. It fixes Z0=S^3+9S^2T+4ST^2+10T^3 and uses
ten coefficients of five linear forms, constrained by seven sextic
coefficient equations. Its finite degree-18 cover absorbs the discriminant
root into a determinant p. The actual deformed density is

\[
\eta_s=-21\Delta_0^{5/6}p^{11}\det(N_s)\Omega_{\mathrm{frame},s}.
\]

The xi denominator cancels exactly from this formula. The multiplier
matters: the bare residue form and the target have different determinant
characters. The source is one third of the full deformation derivative
of this density, including coordinate motion. At the verified seed,
two independent constructions agree on density 9, derivative 5, and
source coefficient 6 modulo 13, after removing the fixed algebraic
constant. These nonzero numbers do not decide exactness.

## Next steps, in order of mathematical usefulness

1. **Reduce the actual framed source, with all currents available.**
   Use the explicit seven equations, Jacobian minor, cofactor density,
   and source normal in `fixed_cubic_frame.py`. Seek rational syzygies or
   a pole-reduction identity for the specified three-form. Keep the
   determinant character and derivative-of-multiplier terms throughout.
   A positive exact identity is useful immediately; an unsuccessful
   finite search is only a statement about its tested space.
2. **Justify any finite exactness computation.** A chosen smooth affine
   open can support a finite de Rham calculation. Establish a valid
   reduction/basis on that open before labeling a linear-algebra test
   complete. A negative result on one open need not rule out primitives
   after allowing additional divisors. Multi-current pole cancellations
   prevent importing the scalar primitive bound without a new argument.
3. **Keep geometric alternatives open.** A new correspondence must
   address the target character and compute its action on this source.
   Merely producing more free quotient lines, trivializing the elliptic
   family, or finding a finite cover does not meet this gate.
4. **Only after a construction exists, close the formal chain.** Bind
   the exact incidence and source, prove the current identity and its
   descent, discharge nonvanishing and denominator conditions, transport
   to the fixed polynomial field, and prove the exact protected theorem.
   The existing nine universal lemmas are reusable ingredients, not a
   substitute for these obligations.

The currently useful upstream interfaces include Piola contraction and
divergence and common-denominator substitution. Their hypotheses still
require an actual current and exact chart/source identities. Reading the
current technique guide did not supply that missing current. Do not
infer applicability from a theorem name alone.

There is no defined computation at present that justifies buying 256
vCPUs. The finished deep test already fit locally. Request additional
compute only after specifying the algebraic question, memory estimate,
parallel decomposition, and what each possible output would establish.

## Lessons that must survive handoffs

- A first Cartier obstruction modulo p is insufficient in characteristic
  zero: d(x^p/p)=x^(p-1)dx. The successful argument needed a global
  primitive degree bound and a deep enough coefficient to control bad
  denominators. It needed a smooth affine lift, not good proper reduction.
- The monomial-cover degree bound is used in characteristic zero. Its
  weights include 13; do not claim tame reduction of that cover at 13.
- Ordinary trace on the sixth-root extension kills the source. Use the
  weighted projection Tr(rf)/6 and include derivatives of variable weights.
  Additional finite covers can simplify construction but do not create
  exactness. See [character descent](character-current-descent.md).
- Source matching is a restriction. Formal local solutions, solvable
  motion jets, or vanishing local residues do not imply a global rational
  primitive. A single nonzero local pairing is not the complete global sum.
- Skew potentials can redistribute poles among current components. This
  is another reason scalar and multi-component pole arguments differ.
- De Rham reduction is a vector-space quotient, not ideal reduction.
  Ambient polynomials are not automatically a complete Riemann--Roch
  basis on the normalization. A criterion and an implemented complete
  test are different deliverables.
- A timed-out Groebner calculation is not a nonexistence proof. The
  native msolve saturation interface failed an earlier smoke test; use
  explicit inverse variables and independently check any output.
- Canonical-bundle/adjunction calculations were conditional on regularity.
  The root model is singular at the original Z=0 seed. Do not infer the
  birational type of a smooth resolution from that calculation alone.
- The playbook on `claude/sweet-maxwell-o1fed3` is useful guidance, not
  a theorem. Positive p_g rules out a p_g=0 vanishing criterion, not every
  way to serve a particular source. A large Galois orbit does not prove
  that every short construction is impossible. Its optimistic cyclic
  exactness hypothesis predates the scalar exclusion recorded here.
- Keep the three statuses separate: written mathematical argument,
  exact computational evidence, and Lean kernel-checked theorem.

## Index of earlier investigations and their limits

| Investigation | Records | What remains limited or superseded |
|---|---|---|
| Quotient/character audit and actual source transport | [README](README.md), `verify_source_deformation.py`, `source-deformation-exact.json` | Quotient geometry alone has the wrong character; transport does not supply the final current |
| Cubic reduction, paired cubic and root charts | [paired cubics](paired-cubics.md), `verify_cubic_connection.py`, `source_root_chart.py` | Universal identities and specific exclusions; changing infinity does not automatically remove the compact source |
| Single-sheet and double-root approaches | [single-sheet zero](single-sheet-zero.md), [double-root trace](double-root-trace.md), [zero-root exclusion](zero-root-exclusion.md) | Read the exact family/saturation hypotheses; these are not exclusions of every correspondence |
| Critical and Taylor elimination probes | [root Taylor](root-taylor-elimination.md), [critical elimination](critical-elimination.md), [critical lift](critical-lift.md), [reduced critical](reduced-critical.md), [critical Lagrange](critical-lagrange.md) | Bounded probes and specific local branches, not a complete global solve |
| Polynomial, Laurent, and radial current searches | [rational-current test](rational-current-test.md), [constructive current](constructive-current.md), `scalar-mixed-*.json`, `rational-radial-screen.json` | Finite ansatz exclusions; formal radial solutions have no proved rationality |
| Line-space geometry and strategy | [strategy reassessment](strategy-reassessment.md), `strategy-geometry.json` | Adjunction and sector screens do not prove target nonexistence |
| Boundary and principal-part calculations | [principal parts](principal-parts.md), [finite boundary](finite-boundary.md), [infinity boundary](infinity-boundary.md), [repair constant boundary](repair-constant-boundary.md), [repair exceptional boundaries](repair-exceptional-boundaries.md) | Audited strata are not a complete normalization or exhaustive boundary census |
| Finite sheet algebras | [finite curve algebra](finite-curve-algebra.md), `sheet-discriminant-audit.json`, `sheet-fiber-*.json` | Modular ranks and fiber screens do not themselves provide a generic sheetwise connection identification |
| Algebraic repair curve and complete criterion | [curve model](algebraic-curve-model.md), [global exactness test](global-exactness-test.md), [discriminant chart](discriminant-chart.md), [motion gluing](motion-chart-gluing.md) | Complete abstract criterion; the normalization/Riemann--Roch basis was not computed |
| Endpoint projection and initial modular obstruction | [endpoint obstruction](endpoint-exactness-obstruction.md), `endpoint-projection.json`, `endpoint-cartier-probe.json` | The initial modular result required the denominator bridge; the final scalar exclusion now supersedes that uncertainty |
| Characteristic-zero scalar exclusion | [denominator bridge](primitive-denominator-bridge.md), [scalar nonexactness](scalar-repair-nonexactness.md), `primitive-degree-certificate.json`, `deep-jet-13-power6.json` | Complete written/computational exclusion of the stated scalar repair; not a target certificate or Lean proof |
| Restored components and framed continuation | [transverse repair](transverse-repair.md), [fixed-cubic frame](fixed-cubic-frame.md) | Current frontier: exact reformulations and checked source; existence still open |

## Reproduction and provenance

From the repository root, the focused inexpensive checks are:

```sh
python3 research/cyclic-triple-residual/primitive_degree_certificate.py
python3 research/cyclic-triple-residual/independent_deep_seed_check.py
python3 research/cyclic-triple-residual/transverse_repair.py
python3 research/cyclic-triple-residual/fixed_cubic_frame.py
```

The expensive completed check, if genuinely needed for independent replay:

```sh
python3 research/cyclic-triple-residual/endpoint_deep_jet.py --power 6 --memory-gib 7 --output /tmp/deep-jet-13-power6-replay.json
```

The deep jet uses python-flint 0.9.0; symbolic checks use SymPy. Earlier
reports retain their precision, prime, bounds, scope, and failure data.
The new frame check was run in this checkpoint; historical runs and Lean
logs are preserved, not represented as freshly rerun. The protected target
verifier has not been run for a solution because no solution has been built.

Credit starts with the accepted companion construction and the residual
discussion: `rbajaj5` supplied the free seed; the construction and source
machinery credit `fqlx`, `HeadOfNaps`, Benjamin E. Diamond, and Lean/mathlib
contributors. The prior discussion includes `fqlx`'s connection work,
`kejace`'s bounded exclusions, and `benediamond`'s lifted elliptic and
double-root analysis. See [the original credit and source links](README.md#fixed-inputs-and-prior-work).
The branch's investigations, new denominator argument, and framed-source
audit were prepared by OpenAI Codex. These records make no priority claim
over unpublished or unreplayed work by others.
