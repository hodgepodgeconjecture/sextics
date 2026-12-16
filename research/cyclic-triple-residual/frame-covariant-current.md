# A covariant normal projection for the full current equation

Research checkpoint, 2026-11-30. The new operator retains the exact source
class in the fixed-cubic presentation and exposes its finite symmetries.
It provides smaller, reproducible current searches and exact kernel
relations. It does not supply a rational primitive or HasCertificate.

## Replace the arbitrary quadratic column by a Hessian

Keep the fixed cubic and the framed coefficient order from
[the polynomial reduction](frame-polynomial-reduction.md):

\[
f(S,T)=S^3+9S^2T+4ST^2+10T^3,\qquad
(X_1,Y_1,X_0,Y_0,Y_2)=(L_0,L_1,L_2,L_3,L_4).
\]

Each L_i has two coefficients u_i,v_i. The seven coefficients of
`F_s=7(H-s*A)` are Q_s, with Jacobian J in the ten framed variables.
The old six-by-six matrix K used the five ordinary quintic gradients
and the column `T^2*(F_s)_Z`. Replace T squared by

\[
h=-\frac{1587}{12170}S^2+\frac{621}{6085}ST
  +\frac{2921}{6085}T^2.
\]

This is the Hessian determinant of f divided by 48680/23. It satisfies
the exact identity

\[
h-T^2=\frac{173}{12170}f_S-\frac{117}{6085}f_T.
\]

On the deformed incidence Q_s=0, the line derivatives give
`(F_s)_Z*f_S=-sum u_i*(F_s)_i` and the analogous T identity.
Column operations therefore show `P_h=det K_h=P_old` on incidence,
for every source parameter s. The density and its full deformation
class are unchanged. This is an identity modulo the actual incidence
ideal, with only constant denominators.

## Why the normal operator now respects the full cubic stabilizer

Let Gamma be the order-18 stabilizer of f in GL2. For gamma in Gamma,
the Hessian transforms by `h(gamma*(S,T))=det(gamma)^(-2)*h(S,T)`.
The determinant on binary quintics is det(gamma)^15, and the last
column supplies det(gamma)^2. Hence

\[
P_h(\gamma x)=\det(\gamma)^{17}P_h(x).
\]

The Poincare residue volume has character det(gamma)^(-16). Thus P_h
times that volume has the required determinant character.

Construct the normal operator L_h exactly as before: split a binary
sextic a into `S*a_S/6+T*a_T/6`, apply adj(K_h) to the two quintics,
and remove the auxiliary cubic motion using the inverse of the fixed
orbit map

\[
\mathcal O(b)=f_S(b_{00}S+b_{01}T)+f_T(b_{10}S+b_{11}T).
\]

Its determinant is 73020. With the new column, the cubic correction is
`h*(S*c_S+T*c_T)`. All these operations are natural under Gamma, so
the projection

\[
\Pi_h=P_h I-L_hJ
\]

has the covariance of P_h times a vector-field endomorphism.
The code checks all 18 stabilizer matrices against the fixed cubic and
checks the predicted covariance at two independent points, including an
off-incidence point. The proof is the transformation of the displayed
operators, not an inference from two evaluations.

The full source remains

\[
\operatorname{div}_{\Omega}U=R_h,
\qquad
R_h=\partial_s P_h+\operatorname{div}V_h+21\operatorname{tr}b_h.
\]

The finite-jet implementation computes it independently as the full
deformation derivative of P_h/m plus the intrinsic divergence of the
constructed partial current, where m is the local incidence minor.
It retains the moving-coordinate term and the derivative of the source
multiplier. Every incidence equation, `J L_h=P_h I`, and `J Pi_h=0`
is checked through the computed jet precision.

## A small equivariant coefficient basis

Over algebraic constants, choose paired coordinates p_i,q_i for the
five standard two-dimensional representations of S3. A three-cycle
acts by `(p_i,q_i)->(omega*p_i,omega^2*q_i)` and a transposition swaps
p_i,q_i. Modulo 13 the change back to the original row coefficients is

\[
\binom{u_i}{v_i}=
\begin{pmatrix}1&1\\4&2\end{pmatrix}\binom{p_i}{q_i}.
\]

An equivariant quartic vector field is determined by its first
component in each row. It is an arbitrary sum of quartics with either
four p factors or one p and three q factors. The second component is
the swapped polynomial. Thus there are

\[
5\left(\binom84+5\binom73\right)=1225
\]

quartic coefficients, and 25 linear coefficients. These are the whole
Gamma-equivariant spaces in those degrees. There is no claim that
every polynomial or rational current on one selected component has
this equivariant bounded presentation.

The diagonal symmetries of the protected target reduce the family
further. In row order `(X1,Y1,X0,Y0,Y2)`, the cubic weights are
`(0,0,1,0,2)` and the Y-signs are `(0,1,0,1,1)`. The residue volume is
invariant under these symmetries, P_h is Y-odd, and R_h is invariant.
Consequently the coefficient field l in `U=Pi_h*l` has the coordinate
weight and the opposite coordinate Y-sign. Filtering monomials gives

| Coefficient degree | Counts in the five output rows | Total |
| --- | --- | ---: |
| 1 | 2,1,0,1,0 | 4 |
| 4 | 46,47,37,47,41 | 218 |
| 7 | 668,658,631,658,617 | 3232 |

The degree-seven search therefore has 3454 coefficients. This is a
character restriction justified by the operator and source, not a
selection of numerically promising monomials.

## An exact kernel that explains the quartic rank deficit

Set `g=F_Z=14f+5B(L)`, a binary cubic, and define

\[
b_0=\mathcal O^{-1}(g),\qquad
\ell_0(L_i)=(u_i,v_i)b_0(S,T)^t.
\]

This coefficient field has degrees one and four, with degree-one part
`(14/3)` times the Euler field. It is nonzero. On incidence the chain
rule gives

\[
J\ell_0=-g^2.
\]

For the source g squared, the Euler quintic split is
`g*g_S/3` and `g*g_T/3`. Decompose each quadratic g_S/3,g_T/3 in the
constant basis `(f_S,f_T,h)`. The incidence derivative relations give
the inverse K_h coefficients directly. Removing the resulting cubic
motion then yields

\[
L_h(g^2)=-P_h\ell_0,
\qquad\boxed{\Pi_h\ell_0=0}.
\]

The [kernel checker](frame_covariant_kernel.py) verifies the intermediate
quadratic and quintic identities exactly in the ambient polynomial ring,
retaining the incidence-ideal error terms. It also matches the resulting
55 nonzero coefficients modulo 13 to the computed finite-jet kernel.

The unfiltered quartic system has 1250 columns and rank 1249 modulo 13.
The exact nonzero kernel above bounds its characteristic-zero rank by
1249. A saved augmented minor of order 1250 has determinant 3 modulo 13.
Thus the source is outside this family over C, including coefficients
with bad denominators at 13. The target-character-filtered quartic
system independently has ranks 222 and 223, with augmented determinant
12 modulo 13.

## Three small rational-current families

For a Plucker coordinate D=det(L_i,L_j), test `U=Pi_h*l/D`.
The determinant twist changes the coefficient basis: cubic first
components have two p factors and one q factor, and the second
component is minus the swap. There are `5*15*5=375` coefficients.

All three tested denominators are units at the smooth seed. Direct
coefficient checks through total jet degree 12 give:

| D | Numerator columns | Coefficient rank | Augmented rank | Augmented determinant mod 13 |
| --- | ---: | ---: | ---: | ---: |
| det(X1,Y1) | 375 | 375 | 376 | 6 |
| det(X1,X0) | 375 | 375 | 376 | 8 |
| det(X0,Y0) | 375 | 375 | 376 | 6 |

These are exact characteristic-zero exclusions of these cubic numerator
families. They do not exclude arbitrary pole orders or numerator degrees
over those divisors, sums of different current families, or all currents
supported there. The complete prescribed-support tests in the base
coordinates must not be confused with these bounded incidence searches.

## Exact relations for the degree-seven step

Multiplying any incidence equation Q_j, whose degrees are 0,3,6, by a
linear ambient coefficient field gives degrees 1,4,7 and vanishes on
incidence. Reynolds projection preserves that identity. In the target
character, 112 such projected generators span 20 independent relations.

There are also eight invariant cubic scalars with the target's diagonal
character. Multiplying each by ell_0 gives eight further exact projection
kernels. Together the 120 known generators have rank 28 modulo 13.
A saved 28-by-28 determinant certifies their independence over the
characteristic-zero lifting field. The coefficient rank is therefore
at most `3454-28=3426`, before computing any high-order source jet.

The relation generator records actual coefficient vectors and verifies
them against the full jet matrix when that matrix is supplied. This
prevents treating predictable presentation redundancies as unexplained
modular behavior.

## Arithmetic, scope, and credit

The seed has dependent incidence minor 8 modulo 13. The cubic
discriminant, the orbit determinant, the Hessian normalizing constants,
and the representation change are units at 13. The stabilizer is finite
etale of order 18 there. Its elements and the diagonalizing basis lift
over an unramified algebraic extension. Nonzero jet minors therefore
give characteristic-zero rank bounds on the smooth lifted branch.
They are not Cartier nonexactness arguments.

Every bounded exclusion in this note is separate from the full rational
three-current problem. No theorem asserts that a primitive must lie in
one of these finite spaces. No protected target verifier run or new Lean
certificate is claimed.

Reproduction uses `frame_covariant_current.py`,
`frame_covariant_kernel.py`, `frame_character_relations.py`, and
`replay_covariant_minors.py`. The saved JSON files contain matrix hashes,
minor indices, determinant values, exact-kernel checks, and precise
search dimensions. Temporary compressed matrices can be regenerated
with the script's `--cache` argument; they are not solution files.

This builds on the fixed-cubic frame, source transport, and prior work
credited in the linked polynomial-reduction note, including
`rbajaj5` and `benediamond`. Hessian covariance, Reynolds projection,
adjugates, and the normal/conormal residue identities are standard
constructions. The new operator, explicit projection kernel, character
bases, and computational audits were developed with OpenAI Codex for
`hodgepodgeconjecture`.
