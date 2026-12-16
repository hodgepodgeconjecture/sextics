# Finite coordinate-line completion and the first remote endpoint

Research checkpoint, 2026-12-01, following
[the 23-dimensional target test](norm-target-character-residue-test.md).
Two further parts of its ambient pole audit are now checked.

First, every finite singular elliptic fiber on the displayed
coordinate-line component is a transverse ordinary node. The ordinary
exchange blowup is smooth there. This covers all 378 such fibers per r,
or 2268 across the six r values, without another exceptional component.
The 54 finite normalization-branch points per r are controlled as well.

Second, the Hc=+2 branch at V=0 has an exact crossing chart and a new
rational parameter component. Its exceptional elliptic surface is
birational to a product with P1 and has pg=0. All 72 existing numerator
forms are regular on that new component. Its other three ends remain
to be checked, as do the Hc=-2 branch and l=infinity. There is still
no complete global residue theorem, target Gysin calculation, or Lean
certificate.

## A cubic defined over the genus-one base

The actual coordinate-line exchange cubic descends to the curve
Q(theta,n)=0 from the preceding note, not merely at the level of its
Jacobian. In its affine T=1 chart set W=l3*Z/V. The resulting equation,
after division by l3, is

\[
F_D=\theta Z^3-3(Y^2+2\theta Y+n\theta)Z
       +k(Y+1)^3+\widehat B Y+\widehat A=0.
\]

Here Bhat=3n+12theta-15 and
Ahat=8theta2-36theta+25+(12theta-9)n. The substitution is exact because
l6=theta*V3. Projection from a T=0 point on this descended cubic
independently reproduces the previously computed I and J.

## Exact nodes and ambient smoothness

Work over the reduced algebra Q[theta]/P21, using the same squarefree
degree-21 polynomial as the discriminant calculation. The reduced
discriminant is linear in n; its n-coefficient is a unit modulo P21.
Thus n is an explicit rational function of theta on the nodal locus.

Put B=3k(Y+1)2+Bhat and D=6(Y+theta). The equation F_Y=0 gives
Z=B/D. The other equations reduce to

\[
\begin{aligned}
p_1&=\theta B^2-D^2(Y^2+2\theta Y+n\theta),\\
p_2&=-2(Y^2+2\theta Y+n\theta)B
      +D\{k(Y+1)^3+\widehat B Y+\widehat A\}.
\end{aligned}
\]

Their subresultants have degrees 4,3,2,1,0 in Y. The final constant
vanishes on P21; the linear subresultant has a unit leading coefficient
there. It gives the unique Y-coordinate, and Z=B/D gives the node.
The script verifies, with exact polynomial remainders, all four
identities Q=F_D=F_Y=F_Z=0. It also verifies that every denominator is
coprime to P21.

Two further exact gcds are decisive:

\[
\det\operatorname{Hess}_{Y,Z}(F_D)\ne0,\qquad
F_{D,\theta}Q_n-F_{D,n}Q_\theta\ne0
\quad\text{at every node}.
\]

Q_n is a unit as well. The second expression is Q_n times the
derivative along the base curve. Thus each singularity is an ordinary
node and its smoothing parameter has a nonzero derivative. The cases
Y+theta=0 and T=0 are separately excluded: the former fails F_Y=0,
and the latter has three distinct roots because
P21 is coprime to theta*(196-25theta).

The C-to-D cover is unramified at P21. In the ordinary exchange
blowup, the equation restricts at h=0 to this cubic family. At a node,
its base partial derivative is a unit, so the total threefold is
smooth by the Jacobian criterion. This conclusion uses the actual
equation and a nonzero derivative, not just a Kodaira fiber label.

At Hc=0 the norm normalization switches to n as a base coordinate.
The branch polynomial 4*(1-theta)3+5 is squarefree and disjoint from
the elliptic discriminant and remote endpoints. The exchange fiber
there is smooth. Consequently none of these finite points introduces
an additional exceptional divisor, residue block, or pole of our forms.

## The good V=0 crossing

At V=0, l6=-1 and Hc is either +2 or -2. On the plus branch n stays
finite and tends to 2. Rescale the preceding chart by

\[
h_{old}=V^3t,\quad M_{old}=M/V^2,\quad N_{old}=N/V^2,
\quad A_{old}=A/V^6,\quad B_{old}=B/V^3,
\quad H_{old}=H/V^6,\quad Q_{old}=Q/V^6.
\]

The resulting line and norm are

\[
\begin{aligned}
X&=lS+l^2V^3tT,\\
x&=l^{11}V^9t^5HS+(r+l^{12}V^{12}t^6Q)T,\\
a&=l^5V^3t^2BS+l^6V^3t^3AT,\\
u&=VS^2+l^7VtMST+l^8V^4t^2NT^2,
\end{aligned}
\]

with y=T,b=S. This time solve V3=C0 for l, whose derivative is
-6l5 at V=0. Dividing by 3V2 would create a spurious pole.
The other six equations divide exactly by
l^(6+j)*V^d_j*t^j, where d_j=(3,3,3,6,9,12). Their initial equations
give

\[
A=\frac{M^3}{kr},\quad
B=-\frac{M^2(3+tM/r)}{kr},\quad N=M,\quad H=Q=0,
\]

and the remaining relation is

\[
t^2M^3+3rtM^2+3r^2M-6r^2=0.
\]

It is rational. Set

\[
\xi=1+\frac{tM}{r},\qquad
t=\frac{r(\xi^3-1)}6,\qquad
M=\frac6{\xi^2+\xi+1}.
\]

The normal determinant is

\[
J=-\frac{291600r^{12}\xi^2}{49(\xi^2+\xi+1)^2},\qquad
\frac{dt}{J}=-\frac{49(\xi^2+\xi+1)^2}{583200r^{11}}\,d\xi.
\]

The zero at xi=0 reflects ramification of t. An independent normal
Jacobian, with M free and t dependent, is a unit there; dM/dxi=-6.
Thus this is not an unresolved singular point. Every finite xi with
xi2+xi+1 nonzero has a smooth normal chart.

The ambient determinant is V35*l51*t19. After the six monomial
divisions its canonical factor is 1/(V*l6*t2), before the two normal
Jacobian units. The root elimination contributes no V pole.

## The new surface has no holomorphic two-forms

Blow up (V,S,z) ordinarily. At V=0, with S=VR,z=VZ, the exceptional
cubic is

\[
Z^3+k(lR)^3+3tM(lR)Z-(tM)^3=0.
\]

Since tM=r*(xi-1), scaling Z and lR by tM identifies its generic
fiber with the fixed smooth elliptic curve

\[
z^3+ku^3+3uz-1=0.
\]

Smoothness is elementary: an affine critical point has u=-z2 and
either z=0, where the cubic is -1, or z3=-1/k, where its value is
(1-k)/k=2/5. At infinity the three projective partials do not vanish
simultaneously. Its base is the rational xi-line, so the smooth
projective surface is birational to P1 times this elliptic curve and
has pg=0.

At xi=1, equivalently t=0, this component meets the original
coordinate-line surface. After the first blowup, every term has
degree at least three in (t,R,Z). At V=0 the tangent cone is

\[
Z^3+k(lR)^3+6t(lR)Z-8t^3=0,
\]

the same smooth projective elliptic cubic. A second ordinary blowup
resolves this cone; its smooth tangent cubic persists in a neighborhood.
Both exchange blowups have discrepancy -1.

The three older numerator families have coefficient bounds
(13,9),(7,4),(8,1) in (V,t) before these blowups, and hence
(12,8),(6,3),(7,0) afterwards. All 18 new target numerators have
minimum bound (2,0) before and (1,-1) afterwards. The only logarithmic
pole is the intended old coordinate-line divisor; the new V=0
component has none. The 23-dimensional target residue test is unchanged.

## The remaining ends and reproducibility

This controls the plus-branch proper-boundary crossing and every finite
point of its new rational component except the two roots of
xi2+xi+1. The latter two points and xi=infinity need further charts.
The minus V=0 branch, l=infinity, and the independent old boundary gaps
also remain. In particular, do not call the entire original endpoint
resolution complete merely because its proper-boundary crossing is.

| Check | Source | Report | Independent replay |
| --- | --- | --- | --- |
| Finite nodes and branch points | [source](norm_coordinate_finite_completion.py) | [report](norm-coordinate-finite-completion.json) | [replay](norm-coordinate-finite-completion-replay.json) |
| Good V=0 crossing and new component | [source](norm_coordinate_good_v_end.py) | [report](norm-coordinate-good-v-end.json) | [replay](norm-coordinate-good-v-end-replay.json) |

Run either source with Python. SymPy and PyYAML are the only external
dependencies. Each optional --output creates a nonexistent file. The
reports bind the protected target and unchanged prior inputs. Exact
subresultants, rational polynomial remainders, Jacobians, discrepancies,
and numerator valuations are independently replayed.

These calculations use the Jacobian criterion, normalization, Poincare
residues, ordinary blowup adjunction, and birational invariance of
holomorphic forms. Prior elliptic-surface and invariant-theory sources
are credited in [the preceding note](norm-coordinate-line-boundary.md).
The new calculations and exposition were developed with OpenAI Codex
assistance for hodgepodgeconjecture. No Lean target proof, target
verifier run, PR, discussion post, or paid compute is claimed.
