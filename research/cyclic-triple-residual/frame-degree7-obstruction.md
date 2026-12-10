# The projected polynomial current has no coefficient solution through degree nine

Research checkpoint, 2026-11-30. This completes the larger search prepared
in [the covariant-current note](frame-covariant-current.md). It excludes
a specified presentation of polynomial currents. The unrestricted rational
current equation and the protected target are still open.

## Precise statement

Use the fixed target, the connected fixed-cubic incidence component,
its residue volume Omega, the Hessian normal projection Pi_h, and the
actual polynomial source R_h defined in the linked note. There is no
ten-component polynomial coefficient field l, with complex coefficients
and total degree at most nine, such that

\[
\operatorname{div}_{\Omega}(\Pi_h l)=R_h
\]

in this incidence function field.

The [new connectivity proof](frame-cover-connectivity.md) justifies
averaging over the full cubic stabilizer and the protected diagonal
symmetries. Averaging preserves degree and a solved equation. Its
central cubic subgroup retains only coefficient degrees 1,4,7. Thus
the complete character space relevant to this bound has 3454
coefficients: 4 linear, 218 quartic, and 3232 of degree seven.

This is not an exclusion of all polynomial tangent vector fields of a
given degree. The presentation `U=Pi_h*l` is unrestricted when l may be
rational: a tangent U satisfies `Pi_h*U=P_h*U`, so `l=U/P_h` works.
Requiring l to be polynomial with a degree bound is a real restriction.

## Exact rank argument

The incidence jet is computed through total degree 27 in three free
coordinates. Differentiating it gives 3654 valid coefficient equations
through degree 26 for the 3454 unknown constants. All seven incidence
identities, the normal-operator identity, and tangency are checked at
the full jet precision. Selected columns are also checked by direct
intrinsic differentiation, independently of the product-rule assembly.

Modulo 13 the coefficient matrix has rank 3426; adjoining the actual
source gives rank 3427. The entire modular nullity is explained by
known exact relations:

- 20 independent Reynolds projections of incidence equations times
  linear ambient fields;
- eight independent invariant-cubic multiples of the exact projection
  kernel ell_0.

The [relation packet](frame-character-degree7-exact.json) verifies all
120 generating relation vectors against all 3654 jet equations. Its
28-by-28 coefficient minor has determinant 10 modulo 13. These are
specializations of exact characteristic-zero relations, and the minor
proves their independence. Therefore the characteristic-zero coefficient
rank is at most 3454-28=3426.

The separately saved [augmented minor](frame-character-degree7-minor.json)
has order 3427 and determinant five modulo 13. Its row and column
indices refer to the deterministic original jet matrix, whose hash is

```text
d805af0f65f54c556fa9b45b299919e2f56125704370cd2a2000ae5a0fc5f346
```

Hence the characteristic-zero augmented rank is at least 3427. The
two bounds are incompatible with a solution. This handles arbitrary
complex coefficient constants, including those with bad denominators
at 13. There is no unexplained kernel and no inference of characteristic-
zero inconsistency from a modular rank jump alone.

The [independent replay](covariant-degree7-minor-replay.json) recomputes
the selected square determinant directly, without row reduction.
It also replays the earlier quartic and three rational-current minors;
all six checks pass.

## Cost and reproduction

The full degree-seven source and coefficient computation finished in
373.133 seconds locally. It used an 8 GiB address-space limit and no
paid compute. The exact-relation/augmented-minor pass took 22.743
seconds. The run is finished; no background job is implied by this note.

With SymPy, PyYAML, NumPy, and python-flint installed:

```sh
python research/cyclic-triple-residual/frame_covariant_current.py --degree 26 --coefficient-degree 7 --target-character --output /path/to/probe.json --cache /path/to/frame-covariant-character-degree7.npz
python research/cyclic-triple-residual/frame_character_relations.py --matrix /path/to/frame-covariant-character-degree7.npz --output /path/to/exact.json --minor-output /path/to/minor.json
python research/cyclic-triple-residual/frame_character_relations.py --matrix /path/to/frame-covariant-character-degree7.npz --output /path/to/replay.json --verify-minor /path/to/minor.json
```

The discovery report correctly labels the raw rank calculation as
modular-only. The exact-relation pass in this note is the additional
step that upgrades it. No new Lean theorem or HasCertificate verifier
run was performed for this result.

## What this changes

Searching the same projection with constant coefficients through
degree nine cannot finish the current. The three tested Plucker
denominators also fail with arbitrary polynomial coefficient numerators
through degree three, now without an equivariance qualification, by
the connectivity and averaging argument.

No degree bound has been proved for unrestricted rational coefficients.
Higher degrees, other polynomial tangent generators, new polar divisors,
and different correspondences remain open. A larger bounded search
should be tied to a new geometric or algebraic reason to expect it to
work; these exclusions alone are not evidence of convergence to a proof.

The next serving-divisor proposal must also pass the character test
exhibited by [the cuspidal-divisor audit](cuspidal-divisor-character.md):
its resolved H2,0 must have a nontrivial cubic-character component.
An actual ruled divisor with deck action only on its rational fibers
does not pass that test.

Credit and source conventions are those of the covariant-current and
connectivity notes. This larger exact search and its independent rank
audit were developed with OpenAI Codex for `hodgepodgeconjecture`.
