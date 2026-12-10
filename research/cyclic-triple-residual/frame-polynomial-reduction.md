# A constructive current subtraction leaving a polynomial source

Continuation of [the fixed-cubic model](fixed-cubic-frame.md), 2026-11-30.
Prepared by OpenAI Codex for `hodgepodgeconjecture`. This note advances
the [previous continuation map](RESEARCH_STATUS_2026-11-30.md): there is
now an explicit partial current, not only a change of presentation.
The remaining current equation and the protected target are unsolved.

## Results and limits

1. The last apparent anchor determinant pole in the framed density
   cancels on incidence. Its numerator can be chosen polynomial.
2. An explicit polynomial normal operator gives a rational tangent
   current whose divergence removes the higher Jacobian denominators
   from the source. The remaining form is a polynomial times the
   Poincare residue form.
3. Two natural source-factor choices cannot cancel the remainder by a
   constant blend. A larger 110-parameter family of projected affine
   currents also fails, with a full-rank characteristic-zero certificate.
   The central symmetry extends this exclusion to all projected fields
   whose coefficient field has total polynomial degree at most three.

The positive identities are written algebraic arguments with symbolic,
rational, modular, and finite-jet checks. They are not Lean-formalized.
The two exclusions concern specified families only. Neither proves
nonexactness of the remaining form or nonexistence of a target certificate.

## Polynomial density: the anchor pole disappears

Keep Z0=S^3+9S^2T+4ST^2+10T^3 and Delta0=-24340. Let
F_s=7(H-sA), where H is the unchanged weighted quotient and A=X0^3 Y0^3.
Let Q_s be its seven binary-sextic coefficients. For the five framed
linear forms L_i=u_i S+v_i T, put

\[
\mathcal C=
 [F_{Y0},F_{X0},F_{Y2},F_{X1},F_{Y1},S^2F_Z,STF_Z,T^2F_Z]_5.
\]

The subscript 5 means the six coefficients of each binary quintic.
All derivatives here are derivatives of F_s before substituting the
linear forms and fixed cubic. This specifies a six-by-eight polynomial
matrix, including its source deformation.

The two derivatives of F_s along the line give

\[
\mathcal C\mathcal R=
 [\partial_S F_s,\partial_T F_s]_5,
\]

where the first five rows of the eight-by-two matrix R are the pairs
(u_i,v_i), in the stated column order, and the last three are
(3,9), (18,8), (4,30). In particular C R=0 on incidence.
This is checked coefficient by coefficient as a polynomial identity,
before imposing Q_s=0.

Let D be the minor retaining columns 0,1,2,5,6,7, and set

\[
\mathcal K=\mathcal C_{\{0,1,2,3,4,7\}},\qquad P=\det\mathcal K.
\]

The relation minor in rows 5,6 is the nonzero constant
c=3*8-9*18=-138. The relation minor in rows 3,4 is p=det(X1,Y1).
Solving the two constant-minor relations and taking determinants gives

\[
\boxed{D=pP/c\quad\text{on incidence}.}
\]

This division uses a constant, not a new function-field denominator.
One can also retain an explicit ideal certificate: if E=C R and
B=-C_ret R_ret R_{5,6}^{-1}, then columns 5,6 of C equal
B+E R_{5,6}^{-1}. Expanding the relevant determinant in these two
columns makes D-pP/c a sum of terms containing a coefficient of E,
hence an element of (Q_s).

Under normalization by the anchor matrix, the quintic coefficient space
has determinant p^(-15), and the quadratic column basis contributes p^3.
Thus the previous six-by-six normalized minor N_s satisfies
det(N_s)=p^(-12)D. The identity from the previous checkpoint becomes

\[
\boxed{\eta_s/\Delta_0^{5/6}
 =-21(D/p)\Omega_s=(7/46)P(s)\Omega_s.}
\]

Here P(s) denotes P evaluated in the deformed equations. Omega_s is the
framed Poincare residue form. Subsequent formulas write partial_s P for
the partial derivative with respect to s.

Consequently the density has a polynomial numerator on the smooth
affine complete-intersection locus. The 1/m in a local expression
Omega=dx1 wedge dx2 wedge dx3/m is a coordinate representation of this
residue form, not evidence of an intrinsic pole wherever that one minor
vanishes. No smooth compactification or extension across singularities
is asserted.

## An explicit polynomial normal operator

Write A7=7A as a binary sextic. Define two six-vectors of quintic
coefficients

\[
a_S=\tfrac16[\partial_S A7]_5,\qquad
a_T=\tfrac16[\partial_T A7]_5,
\quad u_S=\operatorname{adj}(\mathcal K)a_S,
\quad u_T=\operatorname{adj}(\mathcal K)a_T.
\]

Euler's binary-sextic identity gives

\[
\sum_{i=0}^4 F_i\big(S(u_S)_i+T(u_T)_i\big)
 +F_ZT^2\big(S(u_S)_5+T(u_T)_5\big)=P A7.
\]

The auxiliary cubic motion
zeta=T^2(S(u_S)_5+T(u_T)_5) can be removed by reparametrizing the line.
The constant linear map

\[
\mathcal O(B)=Z_{0,S}(B_{00}S+B_{01}T)
                +Z_{0,T}(B_{10}S+B_{11}T)
\]

has determinant -3 Delta0=73020, so put B=O^(-1)(zeta). This introduces
only rational constants. Subtract the corresponding line-coordinate
motion from each ordinary linear form:

\[
V(L_i)=S(u_S)_i+T(u_T)_i-(u_i,v_i)B(S,T)^t.
\]

V is a polynomial vector field in the ten framed coefficients. If M_B
is the infinitesimal Sym6 action of B on sextic coefficients, then,
as a polynomial identity in the ambient space,

\[
\boxed{J V=P\mathbf A-M_B Q,\qquad
       \operatorname{tr}M_B=21\operatorname{tr}B.}
\]

Here J is the seven-by-ten coefficient Jacobian and bold A is the
seven-vector of A7 coefficients. The identity follows from the preceding
Euler identity minus the line-coordinate derivative of F_s. The program
checks the exact target binding, the constant orbit inverse, and the
normal identity at rational and modular points. The proof does not infer
a generic polynomial identity from those point checks.

This construction is linear in the seven source coefficients. Write
V=L bold A, with L a specified polynomial ten-by-seven matrix. On
incidence, J L=P I7. Since P is nonzero at the checked smooth seed,
it is a nonzero function on the selected component.

## The explicit partial current and remaining equation

Define the polynomial

\[
\boxed{R=\partial_s P+\operatorname{div}V+21\operatorname{tr}B.}
\]

Let W be the rational source normal obtained by fixing the three free
coordinates and solving J W=bold A. Then T=V-PW is tangent to incidence.
The residue variation formula gives

\[
\boxed{\beta/\Delta_0^{5/6}
   ={7\over138}\big(R\Omega-d(\iota_T\Omega)\big),}
\]

where beta is the full source three-form from the fixed-cubic checkpoint.
One direct verification uses the conormal trace. On incidence,
T(Q)=-M_B Q, so
div_Omega T=div(T)+tr(M_B). Meanwhile the derivative of P Omega along
the actual deformation lift is
(partial_s P+W(P)+P div(W)) Omega. Substituting T=V-PW proves the
displayed identity, including the sign and the trace correction.

Equivalently, the total vector field (V,P) is tangent to the total family
up to -M_B Q. Its divergence relative to the total residue volume is R.
This is also a way to derive the formula without treating an off-diagonal
equation change as an ordinary scalar denominator change.

In free coordinates x=(va,u2,v2), Omega=dx1 wedge dx2 wedge dx3/m.
The constructed partial current has coefficients

\[
C_i^{\mathrm{partial}}=-{7\over138}\,{V(x_i)\over m}.
\]

There is no W term here because W fixes these coordinates. The remaining
task is to construct a rational tangent vector field U with

\[
\boxed{\operatorname{div}_{\Omega}U=R.}
\]

Such U completes the source current via
C_i=(7/138)(U(x_i)-V(x_i))/m, followed by the already described character
descent. Polynomial U would suffice, but no claim that polynomial U is
necessary is made. Degree upper bounds for the displayed expressions are
deg(P)<=28, deg(V)<=32, and deg(R)<=31. These are expression bounds,
not a degree bound on an unknown solution.

At the prime-13 seed, P=7, m=8, partial_s P=7, div(V)=3,
and 21 tr(B)=5. Thus R=2. Removing the fixed algebraic constant, the
original source coefficient is 6; the extracted exact contribution is 7
and the remainder is 12, whose sum is 6 modulo 13. A nonzero value of R
does not imply that R Omega is nonexact.

## Tests of specific ways to finish the current

First, A7 can be split as S a5+T b5 either by factoring X0 or by factoring
Y0. These replace the Euler split above by

\[
(a5,b5)=(u_{X0},v_{X0})7X0^2Y0^3
\quad\text{or}\quad
(u_{Y0},v_{Y0})7X0^3Y0^2.
\]

The Euler split is their average. Both give valid partial currents, but
their polynomial remainders cannot cancel by a constant linear combination.
At two smooth Hensel lifts differing by 13 in the free coordinate va,
their residue values modulo 13^4 form the matrix

\[
\begin{pmatrix}10041&24166\\17347&20045\end{pmatrix}.
\]

Its determinant is 13234 modulo 28561, of 13-adic valuation one. The
unit incidence minor ensures both points lift on the same smooth formal
branch. The nonzero determinant therefore proves the stated independence
in characteristic zero; it is not a lone Cartier obstruction. Variable
mixing coefficients are not excluded, since their derivatives create
additional terms.

Second, define the polynomial scaled tangent projection

\[
\Pi=P I_{10}-LJ.
\]

J Pi=0 on incidence. We tested U=Pi l for **every affine ambient vector
field l**: ten constant entries and one hundred linear coefficients.
This is a geometrically specified 110-parameter family with all three
tangent components available. It is not the space of all polynomial
currents of degree at most 32.

With arbitrary rational coefficients this projection loses no currents:
J U=0 implies Pi U=P U, hence U=Pi(U/P). The restriction in the test is
the affine coefficient field l, not the tangent projection itself.

The exact local incidence jet through total degree seven has 120
coefficients in the three free parameters. The 120-by-110 divergence
matrix has rank 110 modulo 13. Adding the source column R increases the
rank to 111. A nonzero augmented minor on this smooth lifted branch
excludes a characteristic-zero constant-coefficient solution in the
specified family, including coefficients with bad denominators at 13:
the coefficient matrix has only 110 columns, whereas the augmented matrix
has rank at least 111 in characteristic zero.

The JSON report contains the entire finite matrix, a nonzero coefficient
minor, and a dual functional annihilating all candidate columns but taking
value one on the source. This permits independent rank replay. The result
alone does not exclude nonlinear or rational l, other polynomial tangent
generators, or a different geometric construction.

There is a useful exact strengthening. The central stabilizer element
omega I, with omega^3=1, multiplies all ten framed coefficients by omega.
The incidence equations have degrees 0,3,6 and hence grade zero modulo
three. The five ordinary gradient columns of K have grade two; the
cubic-gradient column has grade zero. Consequently

\[
\operatorname{grade}(P)=1,\quad
\operatorname{grade}(L)=2,\quad
\operatorname{grade}(\Pi)=1,\quad
\operatorname{grade}(R)=1.
\]

These claims follow directly from the adjugate construction and are
checked at the polynomial-column level without expanding giant minors.
For a homogeneous coefficient field l_k of degree k,
div_Omega(Pi l_k) has grade k modulo three: differentiation lowers the
grade by one, including the conormal trace term. The coordinate ring
preserves the three eigenspaces, since Q has grade zero.

For applying this grading on our selected component, component stability
must also be checked. Over algebraic constants the cubic stabilizer is
C3 x S3, with the first factor the scalar matrices. The already proved
connected sixth-root discriminant cover is the quotient by the determinant
kernel C3 inside S3. Thus the stabilizer H of a geometric component of
the framed cover maps onto the full determinant group C6. Its order is
six or eighteen. If it is six, this surjection is an isomorphism, so H
is cyclic. Its order-three subgroup must be the scalar C3: a nontrivial
three-cycle in S3 does not commute with an element projecting to a
transposition. If H has order eighteen the assertion is immediate.
In either case the central scalar C3 preserves the selected component.
This uses [the Kummer degree result](incidence-irreducibility.md), not an
unproved claim that the whole framed cover is connected.

If any polynomial l of total degree at most three solved the equation,
its grade-one part would therefore solve it by itself. That part is
exactly its linear homogeneous part, already excluded by the 110-column
rank test. Thus the exclusion extends to the entire family

\[
\boxed{U=\Pi l,\qquad\deg(l_i)\le3\quad\text{for all ten entries}.}
\]

This is not an exclusion of all polynomial tangent currents of a given
degree, and it does not restrict rational coefficient fields. Degree
four is the next polynomial coefficient degree that can contribute.
There are 7,150 homogeneous quartic coefficients before further symmetry
reduction, so blindly expanding the affine screen is not the recommended
next computation. A more structured syzygy or covariant construction is
needed to make that search informative.

We also enumerated the full 18-element fixed-cubic stabilizer modulo 13
and evaluated the character projection of R Omega at the seed. The correct
coefficient weight is det(g), because Omega has determinant character
-16 and the target has character 1. Every weighted orbit value is 2,
so the projected remainder is still 2 modulo 13. Thus finite averaging
does not simply annihilate this remainder. This is a nonzero-form check,
not a nonexactness proof. The smooth cubic-orbit Jacobian and order
prime to 13 permit the stabilizer and seed to lift unramified.

## Checks, reproduction, and continuation

```sh
python3 research/cyclic-triple-residual/frame_polynomial_reduction.py
python3 research/cyclic-triple-residual/frame_source_splittings.py
python3 research/cyclic-triple-residual/frame_projected_current_probe.py --degree 7
python3 research/cyclic-triple-residual/frame_character_projection.py
python3 research/cyclic-triple-residual/frame_projected_current_probe.py --degree 8 --check-prefix research/cyclic-triple-residual/frame-projected-current-degree7.json --output /tmp/frame-degree8-replay.json
```

Dependencies are SymPy, PyYAML, and NumPy. The reports are
[polynomial reduction](frame-polynomial-reduction.json),
[source splittings](frame-source-splittings.json),
[projected currents](frame-projected-current-degree7.json), and
[character projection](frame-character-projection.json).
The source binding reads the protected instance directly and checks F,
A, and q. The independent rational ambient check has P=-32278805750.

The jet calculation checks all seven incidence equations, J L=P I,
tangency of every projection column, and jet multiplication against an
independent exponent convolution. It additionally computes each candidate's
divergence directly in the three free coordinates and checks the actual
source-minus-current identity there through total degree six. This check
is independent of the ambient conormal-trace formula used to build the
linear system. A degree-eight replay reproduced every degree-seven
coefficient and checked these intrinsic identities through degree seven.
Independent FLINT replay confirmed ranks 110 and 111, the nonzero
coefficient-minor determinant 9 modulo 13, and the dual source value 1.
All checks pass. No paid compute or protected Lean target verification
was used.

The next useful construction should address the polynomial class R Omega:
for example, polynomial tangent syzygies beyond projected affine fields,
or a justified de Rham reduction on a specified smooth affine open.
Blindly increasing degrees is not a complete exactness test. A failure on
one affine open would still not rule out a rational current with new pole
divisors. Do not transfer the earlier scalar degree bound to this problem.

Nor should the naive homogenization be assumed to be a smooth projective
complete intersection: boundary and rank-degenerate frames need their own
analysis. No global Hodge-vanishing or rationality conclusion follows from
the new polynomial expression alone.

The construction uses adjugates, binary Euler identities, the infinitesimal
GL2 action, and the standard conormal-trace identity for residue volumes.
It builds on the companion incidence seed of `rbajaj5`, `benediamond`'s
isotrivial elliptic interpretation, and the source and formal work credited
in [the original research account](README.md#fixed-inputs-and-prior-work).
The new specialization, partial current, and computations were prepared
by OpenAI Codex. Existing files are preserved; PRs and discussion posts
remain subject to the contributor's review.
