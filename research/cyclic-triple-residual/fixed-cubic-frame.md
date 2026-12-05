# A fixed cubic model for the full current problem

Research checkpoint, 2026-11-30, by OpenAI Codex for
`hodgepodgeconjecture`. This is a new presentation and source audit, not
an exactness theorem or a Lean certificate. The target and every earlier
file are unchanged.

## The finite cover

Write the fixed quotient as H(X0,X1,Y0,Y1,Y2,Z), replacing X2^3 by Z,
with coupling 5/7. Fix

\[
Z_0(S,T)=S^3+9S^2T+4ST^2+10T^3,
\qquad \Delta_0=-24340.
\]

Let each of the five ordinary coordinates be an arbitrary linear form
in S,T. Impose the seven coefficients of H=0. There are ten variables
and seven equations. The source deformation is exactly H-s X0^3 Y0^3;
it does not change the protected target.

Over an algebraically closed field of characteristic zero, GL2 acts
transitively on nonsingular binary cubics. The stabilizer of a fixed
cubic has order 18: its projective action permutes the three distinct
roots, and the scalar kernel has order three. Thus the framed scheme
gives a finite etale cover of degree 18 of the weighted-line incidence
on its nonsingular-cubic, rank-two open. This is a statement about the
cover, not a claim that its total space is connected or rational.

Put R equal to the matrix whose rows are X1 and Y1, and p=det(R).
On p nonzero, use (X1,Y1) as normalized line coordinates. Then

\[
Z_{\mathrm{norm}}=Z_0\circ R^{-1},\qquad
\Delta=\Delta_0/p^6,\qquad r=\Delta_0^{1/6}/p.
\]

The determinant image of the order-18 stabilizer is all of mu6; its
kernel has order three. The cover therefore factors through the known
sixth-root discriminant cover, with residual degree three. A choice of
the constant sixth root is understood. No extra transcendental parameter
or freely chosen discriminant has been introduced.

## The source density is not the bare residue form

Order the ten framed variables by the row pairs
(X1,Y1,X0,Y0,Y2). Let Q_s be the seven coefficients of 7(H-sA), in
descending S degree, and let Omega_frame_s be their Poincare residue
form with this ambient orientation. Under a stabilizer element gamma,
the ambient ten-volume has character det(gamma)^5 and the equation
volume has character det(gamma)^21. Hence

\[
\gamma^*\Omega_{\mathrm{frame},s}
  =\det(\gamma)^{-16}\Omega_{\mathrm{frame},s}.
\]

The actual density from the earlier source transport is

\[
\eta_s=(J_s^{\mathrm{density}}/r)\,dK\wedge dL\wedge dz,
\qquad
J_s^{\mathrm{density}}=
 (6\xi^5-3sK^3\xi^2)^{-1}.
\]

Here the subscript s denotes the deformed density, not its derivative.
Its derivative at fixed endpoints divided by three is precisely
(B/r) dK wedge dL wedge dz. This explicit deformation term must be retained.
The endpoints (K,L,z) are invariant under the stabilizer, whereas p
has determinant character. Consequently eta_s has character det(gamma),
which differs from the residue form's det(gamma)^2 character.

The exact multiplier can be computed without expanding a large determinant.
Use normalized ambient order (K,b,xi,a,L,c,z,d,e,f) and dependent order
(xi,a,b,c,d,e,f). Write T_s for the seven-by-seven dependent Jacobian.
The permutation to dependent-first order has sign +1. Two change-of-volume
calculations give

\[
\Omega_{\mathrm{frame},s}
 =-\frac{p^{-10}}{3\Delta_0}\,
   \frac{dK\wedge dL\wedge dz}{\det T_s}.
\]

For completeness: adding four variable cubic coefficients, the ambient
change from normalized variables and R has determinant p^9. The seven
equations transform with determinant p^21. The cubic orbit Jacobian at
R is -3 Delta_norm p^4. Slicing back to fixed cubic coefficients gives
p^(-16)/(-3 Delta_norm), which is the displayed factor. The script checks
the orbit identity at the identity symbolically, its covariance, and two
nonidentity matrices directly.

The first row of T_s is
(7(6xi^5-3sK^3xi^2),0,...,0). If N_s is its lower-right six-by-six
submatrix, the apparent xi pole cancels **identically**, not just at the
test point:

\[
\boxed{\eta_s=-21\Delta_0^{5/6}p^{11}\det(N_s)
                 \Omega_{\mathrm{frame},s}.}
\]

The character balance is 11-16=-5, congruent to 1 modulo six, as required.
This does not assert that the multiplier is polynomial in the framed
coordinates: N_s uses normalized coefficients, which involve p inverses.

## An explicit source for ordinary three-variable divergence

On a framed chart, choose seven dependent variables with Jacobian minor
m_s nonzero and let x1,x2,x3 be the remaining coordinates, respecting
orientation. The choice below has positive orientation. Let W_s be the
normal to the deformation with these three coordinates fixed:

\[
(Q_s)_y W_s=7A|_{\text{binary sextic}},\qquad W_s(x_i)=0.
\]

Define, omitting the harmless nonzero constant Delta0^(5/6),

\[
h_s=-21p^{11}\det(N_s)/m_s,\qquad
\beta=\left.\frac13(\partial_s+W_s)h_s\right|_{s=0}
                  dx_1\wedge dx_2\wedge dx_3.
\]

All expressions here are specified rational functions in the fixed-cubic
incidence field. The full current question is now to find rational
C1,C2,C3 with

\[
\boxed{D_{x_1}C_1+D_{x_2}C_2+D_{x_3}C_3
       =\left.\tfrac13(\partial_s+W_s)h_s\right|_{s=0}.}
\]

Changing the deformation lift changes beta by an exact form: the
difference is a tangent vector field V and its Lie derivative on the
top form eta is d(i_V eta). Thus this source represents the original
source class, including the coordinate-motion correction. It is not
legitimate simply to differentiate the bare residue form.

Finite trace in characteristic zero descends primitives through the
degree-three step. For the sixth-root step use the character projection
in [character-current-descent.md](character-current-descent.md), not the
ordinary trace that kills the source. Equivalently, first average the
deformation lift over the stabilizer and project a primitive to determinant
character. Therefore this presentation retains the full current problem;
it does not restore the excluded scalar matching constraints.

## Exact checks and what they establish

The seed at prime 13, in the stated row order, is

\[
(1,0,\ 0,1,\ 1,8,\ 4,10,\ 2,7).
\]

All seven equations vanish. The first seven columns form a Jacobian
minor of determinant 8, so the remaining coordinates are (va,u2,v2).
The source normal is (6,5,3,2,10,3,4,0,0,0), and p_s=8.
The unit minor supplies a smooth characteristic-zero Hensel lift;
the modular point is not itself being identified with a complex point.

Two independent assemblies give the following residues modulo 13:

| Quantity | Cofactor-residue calculation | Endpoint pullback calculation |
|---|---:|---:|
| Density, after removing Delta0^(5/6) | 9 | 9 |
| Full density derivative along the deformation | 5 | 5 |
| Source three-form coefficient, derivative divided by three | 6 | 6 |

The second calculation differentiates the endpoint coordinate Jacobian
using the implicit tangent matrix and its source derivative. It includes
both the explicit partial_s J term and the moving-frame volume term.
This is an exact seed audit of the formula, not a nonexactness test:
nonzero values of a differential form at a point do not obstruct exactness.

The script also binds the equations and source symbolically to the prior
normalized construction, verifies Sym3 determinant covariance, and
enumerates all 18 stabilizer elements for ST(S-T) over Q(zeta6). Every
nonsingular cubic has a conjugate stabilizer over algebraic constants.

```sh
python3 research/cyclic-triple-residual/fixed_cubic_frame.py
```

Results are in [fixed-cubic-frame.json](fixed-cubic-frame.json). All checks
pass with exact SymPy arithmetic. No Lean check is claimed for these new
statements.

## Next construction obligation

We now have a fixed complete-intersection presentation and the correct
source multiplier. The next useful calculation is a pole-reduction or
syzygy construction for this particular beta, retaining its determinant
character and all three currents. A successful identity in a localization
of the incidence coordinate ring would be decisive for this current
equation. A failed bounded ansatz would only exclude that ansatz.

There is no proved global pole bound for these multi-component currents.
The scalar curve bound cannot be reused in the presence of cancellations
between components. Nor does the presentation show that this threefold
is rational or that its rational top forms are all exact. No rational
primitive, target-class support theorem, or HasCertificate proof has
been constructed here.

This framing builds on the isotrivial elliptic interpretation credited
to `benediamond` in the instance discussion, the companion incidence seed
of `rbajaj5`, and the source transport and prior work credited in
[README.md](README.md#fixed-inputs-and-prior-work). The stabilizer, residue
transformation, and deformation-lift identities are standard algebraic
constructions, specialized and checked here by OpenAI Codex.
