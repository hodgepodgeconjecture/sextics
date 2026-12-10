# Norm lines: a new divisor and a zero primitive cylinder

Research checkpoint, 2026-11-30. This investigation supplies an exact
norm-line seed outside the previously screened divisors, then identifies
a structural obstruction to using its ordinary curve-family cylinder.
It does not supply a target primitive or a Lean certificate.

## Exact new geometry

Use the norm companion `Y: u^3=C` and `beta=(5/7)B` from
[the norm-conic note](norm-conic-route.md). In homogeneous line coordinates
S,T, write

\[
X_0=S,\quad Y_2=T,\quad
X_1=p_0S+p_1T,\quad Y_0=p_2S+p_3T,\quad Y_1=p_4S+p_5T,
\]

\[
u=u_0S^2+u_1ST+u_2T^2.
\]

The identity `u^3=C|line` gives seven equations in nine variables. A
verified point modulo 11 is

\[
(p_0,p_1,p_2,p_3,p_4,p_5,u_0,u_1,u_2)
=(1,2,0,6,3,9,3,8,7).
\]

The first seven Jacobian columns have determinant 9. Thus the local
norm-line parameter space is a smooth surface, with u1,u2 as free
parameters. Its tangent basis is recorded in the JSON. At S=1,T=5 the
two parameter directions give base-coordinate derivatives

\[
\begin{pmatrix}7&10\\5&5\\10&3\end{pmatrix}
\quad\text{in }(X_1,Y_0,Y_1),
\]

whose first two rows have determinant 7. The line-coordinate derivative
has Y2-component one. Pointed evaluation therefore has rank three.

The exact defining equations, the incidence minor, and the evaluation
minor are units at this prime. Formal lifting gives a characteristic-zero
component with two-dimensional parameter space and three-dimensional
image in Y. Its finite lifts to the splitting cover and X also have
three-dimensional images: genuine candidate divisors.

At the chosen point,

\[
(X_0,X_1,Y_0,Y_1,Y_2;u;w;v)=(1,0,8,4,5;9;2;10)\pmod {11},
\]

\[
C=3,\quad \beta=4,\quad \Delta=4,\quad H_7=4.
\]

The point is outside `C7*Delta7*H7=0`, and the original sextic has a
simple w-root there. Thus this new divisor locus is not merely one of
the old norm, discriminant, or projection-critical divisors in disguise.

## Smooth elliptic exchange curves

On this line, modulo 11,

\[
u=3S^2+8ST+7T^2,\qquad
\beta=7S^3+4S^2T+8T^3.
\]

The sextic `Delta=beta²-4u³`, in ascending powers of T with S=1, has
coefficients

\[
(7,6,3,5,8,4,1).
\]

Its resultant with its derivative is 10, hence it is squarefree.
The corresponding characteristic-zero open family has six simple
branch points. The splitting curve has genus four, its transposition
quotient `z³-3uz+beta=0` is a smooth plane cubic, and its discriminant
double cover has genus two. The standard S3 representation occurs with
multiplicity two in H1 of the splitting curve. Its exchange quotient
therefore retains a rank-two H1 piece.

The displayed elliptic curve has ten F11-points, with Frobenius trace
two. It is not a j=0 curve: over F11 every smooth j=0 model
`y²=x³+b` has twelve points, since the cube map is a bijection of F11.
This observation is only about the displayed reduction; no global
isotriviality classification is asserted.

## The target deformation lifts, rather than giving an obstruction

The fixed target is `A=X0³ Y0³`. For the family `F-s*A`, the norm
incidence becomes `u³-C+s*A=0`. At the seed, the seven source
coefficients are

\[
(0,0,0,7,0,0,0).
\]

Keeping u1,u2 fixed, a solution of the actual normal equations is

\[
\partial_s(p_0,p_1,p_2,p_3,p_4,p_5,u_0,u_1,u_2)
=(8,1,4,3,6,4,5,0,0)\pmod {11}.
\]

It satisfies `J*motion+source=0` exactly. The base velocity at T=5 is
`(2,8,4,0)`, and the image normal covector is `(6,5,1,4)`; their pairing
is one. That nonzero normal motion means the divisor moves. It is **not**
a nonzero obstruction to extending the curve: the source obstruction is
zero because the lift exists.

The invertible incidence minor extends this to an actual formal
deformation, and it works for arbitrary variations of the seven
restricted C-coefficients. Thus it would be wrong to invoke a
curve-family normal-pairing criterion using this normal velocity as if
it were a nonzero connecting class. The relevant distinction is explained
in [Chapter 4, curve families and the parity of deformations](../../docs/04-known-locus-and-frontier.md).

## Why the ordinary cylinder is zero on the target

There is a stronger argument, independent of the modular seed. For a
norm line L in the five-coordinate base, let P(L) be the plane spanned
by L and the w-axis in P5. The entire lifted curve cycle is

\[
X\cap P(L),\qquad
w^6+\beta_3(S,T)w^3+u_2(S,T)^3=0.
\]

Normalization changes its singularities, but not its pushed-forward
fundamental cycle. Thus the curve correspondence over a parameter
surface is a family of **whole plane sections**.

Let `j:X -> P5`. For any primitive class alpha in H4(X), `j_*alpha=0`:
H6(P5) is one-dimensional and its pairing is `integral_X alpha*h²=0`.
The plane-section correspondence is the refined intersection with X of
the ambient plane incidence. By the correspondence projection formula,
its cylinder pullback on alpha factors through `j_*alpha`, and is zero.
The transpose cylinder has zero primitive image as well. Restricting
the parameter family, taking a finite base change, or normalizing the
curves does not change this cycle-level factorization.

The protected source is genuinely nonzero in the primitive (3,1) piece:
the coefficient of `X0³Y0³` is zero in every one of the 36 polynomials
`Z_j * partial_i F`, whereas it is one in A. Since F has degree six,
those products span the degree-six Jacobian ideal. Hence A is not in
that ideal; Griffiths's graded residue description for the fixed smooth
sextic gives the nonzero class. The script checks the monomial assertion
exactly over Q.

Therefore this ordinary parameter-surface cylinder cannot serve the
target, despite correct dimension, smooth elliptic exchange fibers, and
the right representation in their H1.

The same warning applies to the **whole** norm-conic lifted curves:
they are intersections of X with the quadric cones over the base
conics in their P3 spans. The corresponding full-curve cylinders also
factor through the ambient Gysin map. This does not invalidate the
generically finite cover or the rational-current equations constructed
earlier. Those are different constructions, not cylinder surjectivity
claims.

## What is not excluded

The complete Gysin image of H2 of a resolved three-dimensional divisor
can be larger than the image of H2 of its parameter surface. In particular,
classes involving H1 of the fibers and variation in the surface need
not come from base pullback. This investigation has **not** computed
that larger image or excluded every use of the divisor.

There is a further useful conditional check. Suppose a smooth projective
norm-line parameter surface S is finite over its Grassmannian image,
let U be the pulled-back rank-two tautological bundle, and suppose the
total exchange cubic in `P_S(U + O)` has rational singularities. The
relative cubic exact sequence gives

\[
\pi_*\mathcal O_Z=\mathcal O_S,\qquad
R^1\pi_*\mathcal O_Z=\det U.
\]

The inverse of det U is ample, so Serre duality and Kodaira vanishing
give `H1(S,det U)=0`; also `H0(S,det U)=0`. Leray then gives
`H2(Z,O_Z)=H2(S,O_S)`. Rational singularities retain this equality on
a resolution. In that situation all holomorphic two-forms come from
the base, and the preceding zero-cylinder calculation rules out serving
our (3,1) target through that resolved divisor.

These global smoothness, finiteness, and rational-singularity hypotheses
have **not** been verified for the fixed surface. Passing to a resolution
of S only gives a big and nef Plucker bundle, and singular fibers require
their own analysis. A local incidence rank does not establish these
global hypotheses. Any attempt to rescue the line-locus route must
identify and compute the missing cohomology, not merely repeat the
character or dominance checks.

## Practical next gate

Before constructing another curve family, ask whether the **selected
curve cycle** is an entire ambient complete intersection, and whether
the target deformation actually obstructs its extension. For a cylinder
approach, a new route needs a nonambient selected component or a genuine
nonzero normal pairing. Artificially freezing parameters cannot create
an intrinsic obstruction. For the existing rational-current approach,
the explicitly displayed discriminant-free remainder remains the actual
integration problem.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_line_locus.py
```

Dependencies are SymPy, PyYAML, NumPy, and python-flint. The deterministic
search inspects a vectorized batch and returns the second incidence
candidate (sample index 8333). Discovery is followed by exact checks:
seven original-polynomial evaluations, all 63 Jacobian derivatives via
finite differences modulo 121, the minors, branch resultant, original
sextic root, and the target-deformation lift.

The geometric interpretation uses the project sources linked above,
Griffiths's residue description, the correspondence projection formula,
and the standard relative cubic sequence. Calculations and exposition
were developed with OpenAI Codex assistance for `hodgepodgeconjecture`.
No target certificate is claimed.
