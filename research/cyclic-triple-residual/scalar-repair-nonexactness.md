# The source-matching scalar repair has no rational primitive

Research result, 2026-11-30. Prepared by OpenAI Codex for
`hodgepodgeconjecture`.

**Conclusion:** the source-matching repair differential on the generic
curve with xi and Delta fixed is nonexact in characteristic zero. This
excludes every rational scalar repair in the actual incidence field,
without imposing a guessed denominator family or degree cutoff.

This is a written algebraic argument with a completed exact-arithmetic
computation. It is **not Lean-formalized**. It does not disprove
`HodgeComputer.HasCertificate` or exclude the full three-component
current equation. The protected sextic target remains unsolved here.

## The decisive completed computation

Let omega=f(t) dt on the verified branch K=1+t at

\[
p=13,\quad (\xi,\delta,K)=(4,9,1),\quad
(a,b,c,d,e,f,L,z)=(10,8,7,9,4,10,2,1).
\]

Here f in the coordinate tuple denotes the cubic coefficient; f(t) in
omega denotes the differential coefficient. The incidence and projection
Jacobians have determinants 3 and 2 respectively modulo 13. The endpoint
volume density is 5. Xi, delta, and the endpoint square-root coordinate
w0=12 are also units.

The calculation has completed through precision 4,826,809. It gives

\[
\boxed{[t^{4,826,808}]f(t)=1\pmod {13}.}
\]

The coefficients at t^(13^r-1) for r=1,...,6 are

\[
(5,11,7,1,3,1).
\]

The first five agree with the earlier shorter runs. Every defining
incidence equation was checked after every Newton step. All five final
linear solves were checked by substitution into the original Jacobian
at full precision. The new differential formula was separately bound
to two earlier expressions at both the p=13 seed and the known p=1009
point.

The run took 2,067.565 seconds (about 34.5 minutes), with two FLINT
threads and peak resident memory 6,123,572 KiB (about 5.84 GiB). It ran
locally with a 7 GiB address-space limit; no EC2 instance was launched.
The completed output is `deep-jet-13-power6.json`.

## Why this now proves a characteristic-zero obstruction

The argument and its hypotheses are developed in
`primitive-denominator-bridge.md`. Its two ingredients are:

1. Every hypothetical rational primitive of this exact differential has
   total pole degree at most M=4,128,768. This follows from a monomial-cover
   Bezout bound and the pole order of a characteristic-zero derivative.
   The bound is independently checked by `primitive_degree_certificate.py`;
   it is not merely the output of a degree optimization.
2. On an unramified smooth local model, a unit coefficient at t^(p^r-1)
   forces any rational primitive to have degree at least p^r. Bad
   denominators are included in this assertion.

For the second point, subtract a constant from a primitive g and choose
the smallest m such that h=p^m g is integral on the affine model.
If m>0, arrange that h has nonconstant reduction. Since dh=p^m omega,
the reduction of h is a p^m-th power in the special function field.
Its map degree is therefore at least p^m. The residue-degree inequality
for valued-field extensions bounds this degree by the generic degree
of g. Meanwhile a unit coefficient at t^(p^r-1) forces the coefficient
of t^(p^r) in g to have valuation -r, so m>=r.

In the completed computation,

\[
\deg(g)\ge13^6=4,826,809
   >4,128,768\ge\deg(g),
\]

which is impossible. The strict margin is 698,041.

This repairs the gap in the earlier single-Cartier test. The example
d(x^p/p)=x^(p-1) dx shows why a first modular obstruction alone cannot
prove characteristic-zero nonexactness. Here the global pole-degree
bound prevents denominators deep enough to explain the sixth obstruction.

## Component, parameter, and boundary audit

The conclusion is generic in xi and delta, not a claim inferred solely
from the numerical characteristic-zero fiber xi=4, delta=9. The unit
eight-variable Jacobian makes the K=1 incidence component etale over
the parameter plane at the test point. The Taylor coefficients are
regular algebraic functions there, so the nonzero finite value detects
a nonzero generic coefficient. Over the Witt DVR of an algebraic closure
of F_13(xi,delta), this generic point has an unramified Hensel lift and
the required integral formal parameter t=K-1.

The total incidence-field identification uses the degree-120
irreducibility and seed-component argument in
`incidence-irreducibility.md`. At the new point T and w0 are units, so its
characteristic-zero lift dominates the same endpoint threefold and lies
on that selected dominating component. We do not assume that every
projective incidence component is relevant. We also do not transfer the
old no-extra-constants result for the curve with K,L fixed to the different
curve with xi,delta fixed; the degree argument permits geometric splitting
after extending parameter constants.

No good reduction of the proper normalization at 13 is assumed. The known
bad boundary behavior at 13 therefore does not contradict this proof.
Only the smooth affine chart and the valued-field residue-degree inequality
are used in the denominator argument. Likewise, the monomial-cover weights
include 13, but that cover is used solely for a characteristic-zero degree
bound. No claim of tame reduction of that cover is needed.

Changing the particular source-matching motion changes omega by an exact
differential. Consequently switching rational motion charts cannot
restore exactness. Nor can a finite algebraic extension preserving this
differential: a primitive upstairs would descend by normalized trace in
characteristic zero. These observations do not rule out a construction
using different current constraints or a different correspondence.

## What remains for the certificate

The excluded ansatz fixes both V(xi)=xi_s and V(Delta)=Delta_s. These
constraints are sufficient conveniences, not requirements of the full
current equation. The source and the target (F,q,A) have not changed.

`transverse-repair.md` restores both free components and derives the
equivalent equation

\[
D_KG+D_\xi U+(D_\delta-1/(6\delta))V=f/\xi^5.
\]

All three unknowns are rational functions in the actual incidence field.
The nonzero relative class of f does not decide whether the two parameter
derivatives can remove that class. The equivalence to the original
three-endpoint twisted divergence, its rational gauge change, and the
preservation of K-exact terms have been checked symbolically.

This is the remaining construction problem. No rational U,V,G solving it
has been found, and no protected certificate is asserted.

## Reproduction, credit, and publication status

With SymPy and python-flint 0.9.0, from the repository root:

```sh
python3 research/cyclic-triple-residual/primitive_degree_certificate.py
python3 research/cyclic-triple-residual/denominator_probe_seed.py
python3 research/cyclic-triple-residual/independent_deep_seed_check.py
python3 research/cyclic-triple-residual/endpoint_deep_jet.py --power 6 --memory-gib 7 --output /tmp/deep-jet-13-power6.json
python3 research/cyclic-triple-residual/transverse_repair.py
```

The proof uses classical curve pole orders, Cartier theory, the valuation
fundamental inequality, and affine Bezout. Detailed references and proofs
are in `primitive-denominator-bridge.md`. The fixed incidence model and
source transport build on the companion free-line construction by
`rbajaj5` and the prior work credited in this research branch. The new
argument and implementation were prepared by OpenAI Codex.

Upstream was checked during this session: the instance folder still
contains only its four record files, and its `instance.rec` blob matches
the local fixed input, SHA `11cfa831a163dfd3c9fc60fae9cbbfee7b6d180e`.
All changes in this session are new research files. No existing target,
verifier, formal, website, or leaderboard file was modified. No PR,
discussion post, or response to a human comment was made. The target
Lean acceptance checks were not run because this is not a submitted
`HasCertificate` proof.
