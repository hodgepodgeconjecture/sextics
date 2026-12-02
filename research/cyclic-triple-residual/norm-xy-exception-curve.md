# The affine zero-endpoint exceptional curves

Research checkpoint, 2026-12-01. This continues the zero-crossing
charts in [the generic cancellation audit](norm-remaining-cancellations.md).
The displayed affine exceptional locus can now be described completely:
it is a disjoint affine line and the normalization of a plane quintic
with two nodes, with nine points deleted. The latter curve has genus
four. Every finite point of this initial model is smooth, and all 36
final residue forms are regular above it.

This closes the affine part of this particular weighted chart. It does
not close its missing projective points, other weighted charts, other
cancellation endpoints, the global residue map, or the target proof.

## 1. Keep the full exceptional parameter

The previous crossing calculation set tau=0 after dividing the norm
equations. Keep tau instead, and set

\[
\lambda=\frac{9\tau}{k^2r^2},\qquad M=V\eta,\quad N=V\nu,
\qquad E=\frac{3\eta}{kr},\quad V^3=1.
\]

Writing

\[
c=\nu+\eta^2-3\eta-\lambda\eta^3,\qquad G=\frac{3c}{kr},
\]

five of the seven initial equations solve linearly for U,E,G,H,Q.
The two remaining equations are

\[
f=\eta^3+6\eta\nu-9\eta-9c
       -3\lambda\eta^3-9\lambda\eta^2c=0,
\]

\[
g=\nu^2+\eta^2\nu-\eta-3c
       -3\lambda\eta^2c-3\lambda\eta c^2=0.
\]

The script substitutes these formulas into all seven original divided
equations, using the unchanged protected sextic through the preceding
zero-chart computation.

The component eta=nu=0 exists for every finite lambda. Its Jacobian
in eta,nu has determinant 18, so it is a smooth affine line. The
resultant Res_nu(f,g) is eta times a polynomial of degree nine in
eta; the latter has constant term 162 at eta=0. Thus the affine
line is disjoint from the other finite component.

At lambda=0 that degree-nine polynomial drops to degree five. The
six finite solutions seen in the crossing chart were therefore not
the whole projective exceptional curve. Four additional solutions
approach infinity there. This is a concrete reason the previous
checkpoint did not mark the full endpoint resolution complete.

## 2. A plane quintic with exactly two nodes

For eta nonzero introduce the auxiliary curve coordinate

\[
\delta=3\lambda\eta^2-2\eta+3,\qquad
\lambda=\frac{\delta+2\eta-3}{3\eta^2}.
\]

This delta is unrelated to the Plucker section d used in the residue
basis. The script names eta,delta as u,d for its polynomial calculations.
After this substitution the nonconstant resultant is the quintic

\[
\begin{aligned}
P={}&\delta^4\eta+\delta^3\eta^2+8\delta^3\eta+2\delta^3
 -2\delta^2\eta^3+14\delta^2\eta^2+19\delta^2\eta\\
&+2\delta\eta^4-30\delta\eta^3+112\delta\eta^2-60\delta\eta\\
&-\eta^5+23\eta^4-172\eta^3+456\eta^2-396\eta+108.
\end{aligned}
\]

The exact Groebner basis of its affine singular ideal (P,P_eta,P_delta)
is

\[
(\delta,\ \eta^2-10\eta+6).
\]

At those two points, the Hessian determinant is congruent to
-304*(23eta-48), which is nonzero modulo eta2-10eta+6. They are
ordinary nodes. The degree-five homogeneous part is

\[
\eta(\delta^4+\delta^3\eta-2\delta^2\eta^2
                   +2\delta\eta^3-\eta^4).
\]

The quartic at eta=1 has discriminant -475. Its four infinity points
are smooth, as is [delta:eta]=[1:0], where the eta derivative of the
leading form is one. There are no other singularities.

The quintic is geometrically irreducible. It is reduced, since its
singular locus is finite. A reducible degree-five curve would have
at least four intersections between a component and its complement
by Bezout. Two ordinary nodes provide at most two such intersections,
and there are no other singularities. Its normalization consequently
has genus

\[
\frac{(5-1)(5-2)}2-2=4.
\]

## 3. The original incidence separates the nodes

After the coordinate change, the first equation reads

\[
f=\delta^2\eta+\delta\eta^2+5\delta\eta-3\delta\nu
            -\eta(\eta^2-10\eta+6).
\]

Away from delta=0 it determines nu uniquely. At each plane node,
the eta derivative of f is congruent to -2*(5eta-6), a unit. The
quadratic equation for nu has nonzero discriminant; its numerator
is congruent to 4*(23eta-48) modulo eta2-10eta+6. Keeping nu thus
separates the two branches of each node and gives a smooth spatial
curve at all four lifted points.

The only other affine point of P on delta=0 is eta=3. There f=45,
so it has no finite nu lift; nu has a pole there. No singular point
of the finite original (eta,nu,lambda) curve remains. Together with
the affine-line calculation, this proves that the entire displayed
affine initial curve is smooth.

The five eliminated equations have unit linear coefficients. Hence
the full divided incidence has rank seven at every finite initial
point when a local coordinate on this curve is chosen. The weighted
strict transform of the norm surface is smooth along this whole
affine exceptional locus, not just at the six tau=0 crossings.

The exchange is uniformly transversely A2 there, by the previous
calculation: its quadratic is kr*s*S and its kernel cubic is z3.
The final numerator divisibilities are unchanged. They cancel the
canonical factor s^-29*tau^-4 with minimum remaining orders (14,1)
or (9,1). Therefore all 36 forms are regular everywhere above this
displayed affine initial locus, including ramification of its
projection to the lambda line.

## 4. The remaining points are explicit

The genus-four normalization is missing exactly the following nine
points when eta,nu,lambda are required to be finite:

| Count | Lambda | Location |
| --- | --- | --- |
| 4 | 0 | eta=infinity; delta/eta is a root of c4+c3-2c2+2c-1; nu has a pole |
| 1 | 1/9 | eta=3, delta=0; nu has a simple pole |
| 3 | infinity | eta=0, delta3=-54; lambda has pole order two |
| 1 | infinity | [delta:eta]=[1:0]; lambda has pole order three |

The affine-line component has one further missing point at lambda
infinity. The node preimages are included in the finite model, not
additional missing points.

For verification, P at eta=0 is 2*(delta3+54), and P at delta=0 is
-(eta-3)*(eta2-10eta+6)2. At the fifth infinity point, write
delta=1/z. The equation gives eta=-2z+..., so
lambda=1/(12z3)+... . Its total pole degree is 2+2+2+3=9, agreeing
with the degree-nine resultant. The four other infinity points are
simple zeros of lambda, accounting for the degree drop at lambda=0.

These locations tell the next weighted-chart calculation where to
look. Regularity on this affine model does not prove regularity
after extracting components at those points. They, the rational
component's infinity, and the other cancellation-family endpoints
remain open. No global residue sequence or target Gysin conclusion
has been drawn.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_xy_exception_curve.py
```

The script first replays the protected zero-chart identities, then
checks the resultant, exact singular ideal, Hessians, infinity points,
node separation, and missing-point list. The
[report](norm-xy-exception-curve.json) records the formulas and
verification data. Output paths are created exclusively.

The geometric reasoning uses normalization, the implicit function
theorem, Bezout's theorem, the plane-curve genus formula, and
adjunction. Earlier work is credited in the linked boundary notes.
This continuation was developed with OpenAI Codex assistance for
`hodgepodgeconjecture`. It is exact symbolic computation and written
geometry; no new Lean target proof or protected verifier run is claimed.
