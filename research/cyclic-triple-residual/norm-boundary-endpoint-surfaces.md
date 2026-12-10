# Endpoint normalization and an exceptional surface with two holomorphic two-forms

Research checkpoint, 2026-12-01. This continues
[the genus-34 boundary calculation](norm-boundary-normalization.md).
The six s=0 preimages in that calculation now have smooth normalization
charts and rational exchange singularities. At infinity, a different
weighted chart produces an exceptional surface with H2,0 of dimension
two, **after** accounting for its finite chart quotient.

This is not a target certificate or a nonzero Gysin computation. The
surface is contracted to a point of the original sextic; extension of
its forms to the resolved divisor remains open.

## 1. The six zero endpoints are locally resolved

Keep k=5/7 and r6=-1. Near a point with V3=1, use the two coefficients
of Y0 as normalization coordinates s,t. Write

\[
\begin{aligned}
 X_0&=st^2ES+s^2t^3GT,\\
 X_1&=(r+t^6Q)T+st^5PS,\\
 Y_0&=sS+tT,\quad Y_1=S,\quad Y_2=T,\\
 u&=(V+s^5t^{11}U)S^2+s^2tMST+st^2NT^2,
 \qquad V^3=1+s^6.
\end{aligned}
\]

The seven coefficients of u3-C are divisible by the respective
monomials

\[
s^5t^{11},\quad s^2t,\quad st^2,\quad s^2t^3,
\quad s^2t^4,\quad st^5,\quad t^6.
\]

After division, their values at s=t=0 are

\[
\begin{aligned}
&3V^2U-kE^3P, &&3V^2M, &&3V^2N-krE,\\
&-krG, &&3VN^2-15, &&-6-6r^5P, &&-1-6r^5Q.
\end{aligned}
\]

The Jacobian in (U,M,E,G,N,P,Q) is 1944*k2*r12*V5*N.
For each V3=1 there are two solutions N2=5/V, and the determinant
is nonzero. These are two smooth normalization charts to all orders,
with coordinates s,t; the differential of the map to incidence has
rank two because Y0=sS+tT.

On t=0, the genus-34 coordinate is h=2*s9+V5*N. At the endpoint
h2=5, matching all six preimages over s=0. The formulas therefore
close the previously identified boundary branches, rather than
introducing unrelated formal branches.

The limiting exchange cubic is z3-3*V*S2*z, a union of three distinct
lines with just one singular point. At that point, its total-space
quadratic part is k*r*S*t, with nonzero Hessian minor -(k*r)2.
The cubic on the transverse kernel is z3. Thus both normalization
branches have an A2 exchange singularity, and the rest of the fiber
is smooth. This settles the six s=0 endpoints for every r. The
remaining endpoint count for this family is 18 per r: twelve over
v=0 and six over infinity. The following calculation extracts one
new exceptional component at infinity, but does not complete all
those endpoint resolutions.

## 2. A weighted infinity chart

At infinity, use Y0=S and write Y1 as the small coordinate. Introduce

\[
\begin{aligned}
X_0&=\epsilon^4 ES+\epsilon^9 GT,\\
X_1&=(r+\epsilon^{30}Q)T+\epsilon^{25}PS,\\
Y_0&=S,\quad Y_1=\epsilon^2S+\epsilon^7BT,\quad Y_2=T,\\
u&=(V+\epsilon^{24}U)S^2+\epsilon^{14}MST
       +\epsilon^{10}NT^2,\qquad V^3=1+\epsilon^{12}.
\end{aligned}
\]

Here B is a chart coefficient, not the fixed base polynomial used
elsewhere in the research notes. The seven exact incidence orders are
(24,14,10,15,20,25,30). Their initial equations include

\[
\begin{aligned}
&3V^2U=E^6,\quad 3V^2M=krE^3,\quad 3V^2N=kE(E+r),\\
&(2E+r)G+E(E+3r)B=0,\\
&3VN^2=k\{G^2+(2E+3r)GB+3rEB^2\}.
\end{aligned}
\]

The two remaining equations solve P,Q. In particular the last one is
N3-k*r*G*B3-6*r5*Q=0; its mixed term must be retained.
The report contains the full system and its nonzero generic Jacobian.

Let

\[
c(E)=3E^3+2rE^2+6r^2E+6r^3.
\]

On epsilon=0, where V3=1, elimination gives

\[
G=-\frac{E(E+3r)}{2E+r}B,\qquad
B^2=W(E):=-\frac{kE(E+r)^2(2E+r)^2}{3c(E)}.
\]

The four odd-order branch values of this double cover are E=0 and
the three roots of c. They are distinct, so its smooth completion has
genus one. This is an **auxiliary** boundary curve, before descent.

At the pointed exchange cusp, substitute S=epsilon5 R and z=epsilon4 Z.
The initial exchange equation is

\[
Z^3+krR^2+krBR=0.
\]

It is a smooth elliptic plane cubic when B is nonzero. Its square
completion is

\[
Y^2=-4pZ^3+p^2B^2,\qquad Y=2pR+pB,\quad p=kr.
\]

The old relative differential dS/(3z2-3u) has epsilon order -3.
Consequently the generator on this good-reduction elliptic model is
epsilon3 times the naive generator. The generic Hodge-line correction
has multiplicity three here, compared with multiplicity one in the
earlier rational-elliptic boundary chart.

## 3. Descend the chart quotient before counting forms

The actual coordinates are unchanged by

\[
(\epsilon,B,G,P)\longmapsto(-\epsilon,-B,-G,-P).
\]

On the exchange exceptional surface this also sends R,Y to -R,-Y,
while fixing E,Z. Counting forms on the auxiliary genus-one base
without this quotient would be incorrect.

The invariant coordinates x=(-4p)*Z/B2 and y=(-4p)*Y/B3 give the
descended equation over the E-line

\[
y^2=x^3+\frac{16p^4}{W(E)^2}.
\]

Clearing the finite poles by the Weierstrass coordinate scaling
associated with E(E+r)(2E+r) gives the global minimal model

\[
\boxed{\quad y^2=x^3+
144k^2r^4 E^4(E+r)^2(2E+r)^2c(E)^2.\quad}
\]

The coefficient has degree fourteen, viewed as a section of O_P1(18).
Its orders are four at E=0, two at E=-r and E=-r/2, two at each of
the three simple roots of c, and four at infinity. All are less than
six, so the j=0 Weierstrass model is minimal everywhere. Its fibers
are two IV* and five IV, its Euler number is 36, and its Hodge line
is O_P1(3). Thus

\[
\chi(O)=3,\qquad h^{1,0}=0,\qquad h^{2,0}=2.
\]

The holomorphic two-forms are represented by

\[
dE\wedge\frac{dx}{y},\qquad
E\,dE\wedge\frac{dx}{y}.
\]

This computation concerns the smooth projective model of the displayed
exceptional surface. It does not resolve the surrounding threefold at
all special E-values.

## 4. An independent product calculation gives the same two forms

The last coefficient is a square g(E)2, where

\[
g(E)=12kr^2E^2(E+r)(2E+r)c(E).
\]

The cyclic curve c0^3=g(E) has six finite branch values and one at
infinity. Its smooth projective genus is five. A holomorphic
differential basis is

\[
\frac{dE}{c_0},\quad \frac{E\,dE}{c_0},\qquad
\frac{E\,dE}{c_0^2},\quad
\frac{E^2\,dE}{c_0^2},\quad
\frac{E^3\,dE}{c_0^2}.
\]

The first two have cubic character omega2, the last three omega.
The pullback surface becomes the product with the fixed elliptic
curve Y2=X3+1 under x=c0^2 X, y=c0^3 Y. The deck action is
(c0,X,Y) -> (omega*c0,omega*X,Y). Its invariant holomorphic
two-forms pair the elliptic differential of character omega with
the first two curve differentials. The invariant dimension is
therefore two, independently confirming the minimal-model calculation.

## 5. Why this is not yet support for the protected class

Pointed evaluation contracts the exceptional surface to

\[
[X_0:X_1:X_2:Y_0:Y_1:Y_2]=[0:r:0:0:0:1]
\]

on the original X. Nonzero H2,0 on this surface is not a proof that
the full resolved threefold has new global holomorphic two-forms,
or that its Gysin image contains the protected (3,1) class. Both
extension and the actual correspondence map still need calculation.

The actual target deformation also passes a necessary check. For
F-lambda*A with A=X0^3*Y0^3, its restricted binary coefficients have
epsilon orders (12,17,22,27), with the other three coefficients zero.
Set

\[
V^3=1+\epsilon^{12}-\lambda\epsilon^{12}E^3.
\]

This absorbs the S6 source into the etale root coordinate. All seven
divided initial incidence equations are then unchanged. Hence the
generic boundary construction deforms with the target; a nonzero
normal obstruction has not been obtained here. At the pointed
exceptional surface the numerator itself has epsilon order 42,
which is only a valuation fact, not a Gysin vanishing theorem.

This is nevertheless a useful change in the research problem. The
earlier displayed exceptional surfaces had no H2,0. This one has an
explicit two-dimensional space, and a pole-order-three Hodge correction.
An argument excluding the norm-line route must now account for its
extension and boundary maps. An argument using it must prove that a
global form survives and that its Gysin image serves the exact source.

## Checks, failed guesses, and credit

```sh
python research/cyclic-triple-residual/norm_boundary_zero_endpoint.py
python research/cyclic-triple-residual/norm_boundary_infinity_surface.py
```

Both scripts read the protected instance and check characteristic-zero
polynomial identities. Reports are
[the zero endpoint](norm-boundary-zero-endpoint.json) and
[the infinity surface](norm-boundary-infinity-surface.json).
Their optional --output arguments create new paths exclusively.

Exact divisibility caught two mistakes during derivation: using
s4*t for the zero-chart u1 coefficient fails because the S5*T equation
contains -k*E*P*s2*t7; the correct factor is s2*t. The infinity chart's
T6 equation also contains -k*r*G*B3. Both terms are included in the
final original-polynomial checks. The finite quotient is checked on
the unscaled coordinates, not assumed from the elliptic equation alone.

The elliptic-surface facts use Kodaira's classification and Miranda's
[Weierstrass theory](https://www.math.colostate.edu/~miranda/preprints/weierstrassfibrations.pdf).
The cyclic-product computation is the standard isotrivial elliptic
surface construction, with Riemann--Hurwitz and invariant forms. Prior
project and norm-line work is credited in the linked preceding notes.
The new charts, descent, and exact audits were developed with OpenAI
Codex assistance for `hodgepodgeconjecture`. No Lean target proof or
protected verifier run is claimed.
