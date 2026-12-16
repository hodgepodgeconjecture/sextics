# An explicit current equation after exchange transport

This continues [the norm-conic construction](norm-conic-route.md).
The target is still exactly `cyclic-triple-residual`, `q=1`,
`A=X0^3*Y0^3`. This note supplies the transported source and connection,
not a solution of the resulting equation.

## The cubic field and its trace-free basis

On the exchange quotient put

\[
G=z^3-3uz+\beta=0,\quad \beta=(5/7)B,\quad
\Delta=\beta^2-4u^3,\quad
E=(z,\ z^2-2u).
\]

The three-dimensional cubic field splits as its constant summand plus
the two-dimensional trace-free span of E. Newton sums give
`Tr(z)=0` and `Tr(z²)=6u`. All calculations below are over a rational
function field; Delta is inverted, not presumed constant.

An explicit inverse and residue identity are

\[
\frac1{G_z}=-\frac{2uz^2+\beta z-4u^2}{3\Delta},\qquad
\frac z{G_z}=-\frac{2u^2z+\beta(z^2-2u)}{3\Delta}.
\]

They are identities modulo G. For a derivation D of the base field,

\[
D(E)=E M_D,\qquad M_D=D(u)M_u+D(\beta)M_\beta,
\]

where

\[
M_u=\frac1\Delta
\begin{pmatrix}-2u^2&-2u\beta\\-\beta&-4u^2\end{pmatrix},\qquad
M_\beta=\frac1{3\Delta}
\begin{pmatrix}\beta&4u^2\\2u&2\beta\end{pmatrix}.
\]

Consequently `D(E*c)=E*(D(c)+M_D*c)` for a column c.
The script verifies the curvature identity

\[
\partial_uM_\beta-\partial_\beta M_u+[M_u,M_\beta]=0.
\]

It also checks `tr(M_D)=D(Delta)/(2 Delta)`. Along a simple discriminant
point with beta nonzero, the residue eigenvalues are 0 and 1/2, as
expected for the two eigenvalues of a transposition. This is a rank-two
connection on **functions in the cubic field**. It is not a claim that
the genus-4 curve has rank-two H1; that H1 has rank eight.

## Source transport without differentiating the whole conic family

Let x1,...,x4 be local coordinates of the pointed conic incidence, with
base evaluation Jacobian J, so

\[
\mathrm{dbase}=J\,dx_1\wedge\cdots\wedge dx_4.
\]

Here `dbase` is the four-coordinate volume on the affine projective
base chart. The exchange trace of the original simple residue is

\[
-\frac{Jz}{u^2G_z}\,dx_1\wedge\cdots\wedge dx_4.
\]

For a general scalar rho the normal derivative of `rho*z/G_z` is

\[
\rho_s\frac z{G_z}
+\rho\frac{3\beta_s(z^2+u)-18u u_s z}{G_z^3}.
\]

To transport the actual source, use the original family `F-s*A`. On the
exchange model this replaces C by `C-s*A` and leaves B fixed. Choose the
normal identification holding the four original base coordinates fixed.
Then

\[
u_s=-\frac{A}{3u^2},\qquad \beta_s=0,\qquad
\rho=-\frac J{u^2},\qquad
\rho_s=-\frac{2JA}{3u^5}.
\]

J appears here only when the already transported form is pulled back to
the conic chart. It is **not** necessary to compute a normal derivative
of J by moving that chart. A different normal identification changes
the de Rham representative by the usual exact Lie-derivative term.

Reducing the result in E gives the explicit source column

\[
\boxed{
c=\frac{2AJ}{9u^5\Delta^2}
\begin{pmatrix}
u^2(\beta^2-10u^3)\\
\beta(\beta^2-7u^3)
\end{pmatrix}.}
\]

The transported top form is `E*c*dx1 wedge ... wedge dx4`.
This calculation uses the actual A, not an arbitrary replacement
deformation chosen for a convenient character.

There is a separate check on the original sextic roots, avoiding the
connection calculation altogether. Set `u=wv`, `beta=-w³-v³`. With
`F_w=3w²(w³-v³)` and its swapped version, the trace of the double-pole
representative at fixed base is

\[
-A\left(\frac{F_{ww}}{F_w^3}+\frac{F_{vv}}{F_v^3}\right)\mathrm{dbase}.
\]

Substituting these values in the boxed expression with J=1 agrees
identically as a rational function in w,v. The sign agrees with
`d/ds (1/(F-s*A))=A/(F-s*A)^2` and differentiation of the simple residue
`1/F_w` at fixed base. Both routes are implemented as exact symbolic
identities.

## The precise rational equation still to solve

Let K be the function field of the three-dimensional conic component.
It need not be a purely transcendental field: the incidence parameters
are algebraic over a separating three-coordinate chart. After adjoining
a conic coordinate r, choose four commuting separating derivations D_i
on K(r). They extend uniquely to the cubic field. Put

\[
M_i=D_i(u)M_u+D_i(\beta)M_\beta.
\]

For columns `v_i in K(r)^2`, a candidate rational three-form is

\[
\gamma=\sum_{i=1}^4(-1)^{i-1}E v_i\,
dx_1\wedge\cdots\widehat{dx_i}\cdots\wedge dx_4.
\]

Its differential is the required source exactly when

\[
\boxed{\quad\sum_{i=1}^4(D_i v_i+M_i v_i)=c.\quad}
\]

This equation includes all three family directions and the curve
direction. Solving only its curve-direction specialization is not an
equivalent test. At present no four rational columns solving it are
known in this work.

Why this would suffice: the exchange-projector identity in the preceding
note reconstructs the residual representation from its exchange images.
Exactness commutes with finite-field traces in characteristic zero, and
the conic evaluation is generically finite. A rational primitive upstairs
can therefore be traced and reconstructed to a primitive for the original
target class. Turning that result into the protected certificate,
including the de Rham/certificate bridge and Lean replay, would remain
part of a complete submission.

The immediate research question is whether this two-component divergence
equation has a useful structural primitive, for example one controlled
by the nodal-conic boundary. The existence of the conic family and the
flatness of M do not imply such a primitive. No finite-dimensional ansatz
is being asserted complete.

## Reproduction and attribution

```sh
python research/cyclic-triple-residual/norm_exchange_connection.py
```

The output is `norm-exchange-connection.json`; SymPy is the only
third-party dependency. All checks are rational identities, including
both independent derivations of the transported source.

This note builds on the project sources and prior mathematical work
credited in [the geometric checkpoint](norm-conic-route.md), with the
standard algebraic Gauss--Manin interpretation of differentiating
residues. The explicit calculations were developed with OpenAI Codex
assistance for `hodgepodgeconjecture`. No new Lean certificate or solved
target is claimed.
