# Restoring the two transverse current components

Research checkpoint, 2026-11-30, by OpenAI Codex for
`hodgepodgeconjecture`. This is an exact reformulation of the existing
three-endpoint-current problem. It does not construct a current or
establish the protected certificate.

## What the scalar test fixes

Write J0=1/(6 xi^5) for the incidence density; J0 is distinct from the
eight-by-eight projection Jacobian matrix. The existing problem is

\[
\operatorname{div}b-\frac{b(\Delta)}{6\Delta}
 =B,\qquad
B=\frac{(J_0)_s}{3}-\frac{J_0 c}{18\Delta},
\]

where (J0)_s=-K^3/(18 xi^8), a=xi_s=K^3/(6 xi^2), and
c=Delta_s at fixed endpoints. These are the actual source quantities,
including the explicit source dependence of J0.

Set b=J0 V/3. The source-matching construction imposes V(xi)=a and
V(Delta)=c, leaving one rational function to choose. In the K projection,
let rho be the endpoint volume density and define

\[
f=\rho\frac{K^3}{2\xi^3}
 -D_\xi(\rho a)-D_\delta(\rho c).
\]

The scalar repair asks for D_K g=f. Failure of this condition says that
those two matching constraints cannot both be retained. It does not
settle the unconstrained three-component equation.

## An equivalent equation with all three components free

For arbitrary rational functions U,Vc,g in the actual incidence field,
give the endpoint motion the following coordinate components:

\[
V(\xi)=a+U/\rho,\qquad
V(\delta)=c+V_c/\rho,\qquad
V(K)=g/\rho.
\]

Conversely every rational endpoint vector field has exactly this form
on the common etale chart. This parametrization therefore restores all
three components of the existing current problem. It is not a bounded
ansatz for U,Vc,g.

In coordinates (xi,delta,K), the endpoint volume is
rho dxi wedge ddelta wedge dK. Substituting b=J0 V/3 into the full
twisted divergence equation and using D_xi log(J0)=-5/xi gives

\[
\boxed{D_Kg+(D_\xi-5/\xi)U
 +(D_\delta-1/(6\delta))V_c=f.}
\]

The known scalar equation is the special case U=Vc=0. The derivative
terms from the varying volume density are included in U and Vc; omitting
them would change the equation.

The xi twist is rationally removable. Set
G=g/xi^5, U0=U/xi^5, and V0=Vc/xi^5. Then

\[
\boxed{D_KG+D_\xi U_0
 +(D_\delta-1/(6\delta))V_0=f/\xi^5.}
\]

Only the sixth-root discriminant character remains. If r^6=delta, dividing
by r turns this into ordinary divergence in (xi,delta,K) on the same
Kummer extension. This change of notation preserves the character; it
does not use the ordinary trace that would annihilate the source.

Given a solution, the endpoint vector is reconstructed explicitly. Its
K component is g/rho, and its L and z components are obtained by applying
the coordinate derivative matrix to
(a+U/rho,c+Vc/rho,g/rho). Multiplying by J0/3 gives b. Thus a rational
solution here returns to the previous current construction without a
new target or an unproved scalar sheet identification.

## The cohomological question left open

Let H=E/D_K(E), the relative rational differential quotient, with dK
understood. The commuting lifted derivations preserve D_K(E). The equation
above is equivalent to

\[
[f/\xi^5]\in
D_\xi H+(D_\delta-1/(6\delta))H.
\]

A nonzero class [f] does not decide this membership question. The
transverse derivatives can contribute nonzero relative classes. This
identifies exactly what must replace an impossible scalar primitive.

H here is a rational-function quotient with unrestricted poles; no claim
that it is finite dimensional is made. A chosen stable affine open has
a finite-dimensional relative de Rham calculation, but restricting all
current components to that open would require its own justification.
The curve pole argument for a scalar primitive does not automatically
bound poles of a multi-component current, where cancellations are possible.

The next substantive construction must identify rational U0,V0 that
remove this relative class, or provide geometry computing their images.
The equation alone is not a solvability theorem, and a larger arbitrary
monomial screen would not answer it completely.

## Checks and attribution

`transverse_repair.py` checks the exact full divergence identity with
symbolic functions rho,c,U,Vc,g, verifies removal of the xi twist, and
checks preservation of K-exact terms by both parameter operators.
Reproduce from the repository root:

```sh
python3 research/cyclic-triple-residual/transverse_repair.py
```

The result is recorded in `transverse-repair.json`. This uses the fixed
incidence/source construction and the companion work by `rbajaj5`
credited in earlier checkpoints, together with standard volume-change,
twisted de Rham, and Gauss--Manin identities. It is not Lean-formalized.
No existing file or public discussion is changed.
