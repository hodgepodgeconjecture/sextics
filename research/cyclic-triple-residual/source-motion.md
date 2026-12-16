# Matching source motion before solving for volume

Research checkpoint, 2026-11-29, prepared by OpenAI Codex for the contributor.
This tests three explicit candidates and gives an alternative sufficient
rational differential equation. It does not solve that equation or the target.

Use endpoint coordinates \(k=(k_0,k_2,k_3)\), with \(k_1=1\), and the
existing incidence field, discriminant Delta, and actual source deformation
\(H-sX_0^3Y_0^3\). The checked source reduction is
\[
J=\frac1{6\xi^5},\quad \xi_s=\frac{k_0^3}{6\xi^2},\quad
J_s=-\frac{k_0^3}{18\xi^8},\quad
B=\frac{J_s}{3}-\frac{J\Delta_s}{18\Delta}.
\]

## The density term must include explicit deformation

Although J at s=0 depends only on xi, its deformation is
\[
J(s)=\frac1{6\xi(s)^5-3s k_0^3\xi(s)^2}.
\]
Thus a motion V satisfying \(V\xi=\xi_s\) need not satisfy \(VJ=J_s\).
The exact difference is
\[
J_s-VJ=\frac{k_0^3}{12\xi^8}
       =J\frac{k_0^3}{2\xi^3}.
\]
Omitting this term would incorrectly accept a divergence-free candidate.
It is checked against the existing formula in `verify_source_deformation.py`.

## A concrete sufficient construction

Choose a rational endpoint vector field V satisfying the two algebraic
conditions
\[
V\xi=\xi_s,\qquad V\Delta=\Delta_s.
\]
Put \(b_i=JV_i/3\). With the established twisted divergence operator,
\[
\mathcal D(b)=\frac13\operatorname{div}(JV)
             -\frac{J V\Delta}{18\Delta}.
\]
Consequently the residual is exactly
\[
B-\mathcal D(b)=\frac J3\left(\frac{k_0^3}{2\xi^3}
                                  -\operatorname{div}V\right).
\]
The explicit discriminant pole cancels. To finish this particular
construction it suffices to find such a V with
\(\operatorname{div}V=k_0^3/(2\xi^3)\). This extra algebraic matching
condition is not proved necessary for arbitrary currents.

## Test the three simplest motions

For each pair of endpoint directions, set the third component to zero and
solve the two-by-two system given by the two matching conditions. This
specifies three rational candidates wherever their minors are nonzero;
there is no fitted coefficient bound.

At the saved nonsingular incidence point modulo 13,
\((\xi,a,b,c,d,e,f,k_0,k_1,k_2,k_3)=(9,10,12,3,6,8,3,1,1,2,1)\),
all three minors are nonzero. The source forcing at fixed endpoints is
\((\xi_s,\Delta_s)=(8,10)\). The required divergence is 7.

| Active endpoints | Minor | Motion components | Divergence | Regular residual |
| --- | ---: | --- | ---: | ---: |
| k0, k2 | 12 | (8,1) | 0 | 10 |
| k0, k3 | 7 | (1,11) | 12 | 4 |
| k2, k3 | 3 | (11,7) | 4 | 8 |

The script computes endpoint derivatives, all second endpoint derivatives,
and mixed source-endpoint derivatives directly from the original seven
incidence equations and their Hessians. It differentiates the actual
polynomial source as well. It then differentiates the two-by-two motion
system to evaluate divergence; finite differences are not used.

This point lies on Delta=0. The original expressions with 1/Delta are not
evaluated there. The rational residual after exact cancellation is regular
at the tested point, since the incidence Jacobian, xi and all three motion
minors are units. The checks reject these specific candidates modulo 13.
They are not a global good-reduction claim or an unrestricted nonexistence
result. The earlier prime-13 boundary degeneracy remains relevant to global
computations, but does not invalidate these unit-denominator local checks.

## Use the remaining component

Let
\[
W=\nabla\xi\times\nabla\Delta,
\]
where gradients use the three commuting endpoint derivations. Then
\[
W\xi=W\Delta=0,\qquad \operatorname{div}W=0.
\]
When the two gradients are independent, every motion satisfying the two
matching conditions is \(V=V^{(0)}+gW\), for any fixed particular motion
and a rational function g. The finishing equation is therefore
\[
\boxed{W(g)=\frac{k_0^3}{2\xi^3}-\operatorname{div}V^{(0)}}.
\]
This is ordinary differentiation along the curve where xi and Delta are
fixed; it has no Kummer logarithmic term. For the first particular motion,
the right side equals 7 at the test point, so a constant g cannot repair it.

This curve is different from the earlier one obtained by fixing k0 and k2.
No rationality, genus, complete pole bound, or exactness statement for this
new differential has been established. Removing the connection term does
not make rational integration automatic. It gives an explicitly specified
alternative sufficient route; it does not justify another blind coefficient
search or invalidate the earlier one-component analysis.

## Reproduction and credit

Run `python3 research/cyclic-triple-residual/source_motion_test.py`.
It verifies the rational density correction, the universal cross-gradient
identities, and the three actual incidence evaluations. Results are saved
in `source-motion-test.json`. No Lean theorem or protected verifier run is
claimed. The incidence, source deformation, and earlier mathematical work
are credited in README.md and `constructive-current.md`. The new calculation
uses standard implicit differentiation and vector-field divergence identities.
