# The shared junction: an elliptic component and the genus-25 attachment

Research checkpoint, 2026-12-02. This follows the
[new-family normalizations](norm-new-family-normalizations.md) at their
six shared projective endpoints. Three original-polynomial charts identify
a rational component, an elliptic component, and a second rational
component. The genus-25 infinity attachment is controlled. Other
component intersections and complementary weighted charts remain open;
**this is not a complete resolution of the junction**.

The elliptic component gives eighteen boundary surfaces birational to
products of elliptic curves. Their protected-character H2,0 block has
dimension three. All 72 existing forms are regular at their generic
points. These are intrinsic boundary forms, not constructed extensions
to the threefold or a positive cylinder for the protected A.

## 1. Exact local setup

Keep the protected (F,q,A), with q=1 and A=X0^3*Y0^3. Write
(X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7. At the junction choose x=S,y=T:

\[
(X,x,y,a,b)=(0,S,T,rS,0),\qquad r^6=-1,\qquad u=vT^2,
\quad v^3=1.
\]

There are six line centers and three norm choices at each. The limiting
exchange cubic is the smooth elliptic curve

\[
E_0:\quad z^3-3vT^2z+krS^2T=0.
\]

Its smoothness follows directly from its partial derivatives. Since all
exceptional base curves below contract to this fixed line and norm,
the limiting exchange family on them is constant. Normalizations of
these boundary surfaces are therefore birational to the product of the
corresponding exceptional curve with E0. Further singular attachment
points are not settled by this observation alone.

The driver imports the exact protected C and beta, verifies the instance
hash, and divides all seven full incidence coefficients. It does not
substitute a simplified sextic for the target.

## 2. First extraction: two repeated axes and a rational component

Use

\[
\begin{aligned}
X&=t^2pS+t^5qT,&x&=S,&y&=T,\\
a&=rS+t^6hT,&b&=tS+t^4dT,\\
u&=t^{15}US^2+t^{18}MST+(v+t^{24}N)T^2.
\end{aligned}
\]

The coefficient division orders are (0,6,9,12,15,18,24). Five initial
equations eliminate r locally, h,U,M,N with unit coefficients. After
removing the common unit kr, the two remaining equations are

\[
\begin{aligned}
A&=r^2qd+(3p^2+2p)q+2p^2d=0,\\
B&=(3p+1)q^2+4pqd+p^2d^2=0.
\end{aligned}
\]

Their reduced support is the p axis q=d=0, the d axis p=q=0, and a
rational component. Both axes remain repeated in this initial model:
the residual Jacobian has rank one at their generic points. They cannot
be called resolved rational exceptional curves at this stage.

Away from the axes set L=r^2*d+p*(3p+2). Eliminating q=-2p^2*d/L gives

\[
(r^2d+p(3p-2))^2=12p^2(1-p).
\]

A parameter lambda gives

\[
p=1-\lambda^2/12,\quad
 d=\frac{p(\lambda-3p+2)}{r^2},\quad
 q=-\frac{2pd}{\lambda+4}.
\]

On the open where p*d*(lambda+4) is nonzero this is an isomorphism with
an open rational curve, and the strict transform is smooth there.
Its compact normalization is P1. Its product with E0 has pg=0.

The exceptional support in the complementary weighted plane b_S=0
has equations q*(r^2*d+3p^2)=0 and p*(3q^2+p*d^2)=0. There are four
weighted-projective support points: the p, q, and d axes, and the point
with p nonzero, d=-3p^2/r^2, q^2=-3p^5/r^4. This accounts for the support
outside the first affine chart, but does not resolve its quotient germs.

## 3. The repeated p axis normalizes to an elliptic curve

Refine the chart to

\[
\begin{aligned}
X&=t^2pS+t^8qT,&a&=rS+t^6hT,&b&=tS+t^7dT,\\
u&=t^{24}US^2+t^{30}MST+(v+t^{36}N)T^2.
\end{aligned}
\]

The other coordinates remain x=S,y=T. The seven division orders are
(0,6,12,18,24,30,36). The first nontrivial equation gives

\[
h=-\frac{kp^2(p+1)}{6r^4}.
\]

Eliminate q with the next equation and put delta=d/r. Up to a recorded
nonzero rational factor, the remaining initial equation is

\[
\begin{aligned}
Q(p,\delta)={}&21168(9p^2-8)\delta^2
 +15120p^2(p+1)^2\delta\\
&-25p^4(p+1)^3(117p^2+156p+61)=0.
\end{aligned}
\]

Its discriminant is

\[
2116800p^4(p+1)^3(3p+2)^2(117p^2-95).
\]

Writing A=21168*(9p^2-8), B=15120*p^2*(p+1)^2, the substitution

\[
W=\frac{2A\delta+B}{840\sqrt3\,p^2(p+1)(3p+2)}
\]

gives the compact normalization

\[
E_1:\quad W^2=(p+1)(117p^2-95).
\]

The cubic on the right has distinct roots. Thus E1 has genus one,
not zero. The normal determinant of the seven divided equations is
-972*r^10*v^6 times the determinant of the two residual derivatives in
(q,d). It is a unit at a generic point of E1. The simple branch points
over p=+/-sqrt(95/117) are smooth after changing the boundary parameter.

The factor (3p+2)^2 is only a bad projection in (p,delta). At p=-2/3,
the equation previously used to solve q instead solves d with a unit
coefficient. The remaining polynomial in q has nonzero discriminant;
the report verifies this directly. Its two points are separated and
smooth in the full incidence model.

At the eighteen centers (r,v), the compact boundary surfaces from this
component are birational to E1 times E0. Each has pg=1. This describes
the component itself, not additional surfaces that might appear when
resolving its still-unexamined intersections.

## 4. The genus-25 infinity attachment is a uniform cusp

The attachment is p=-1, q=d=h=U=M=N=0. It is an exact family in the
full equations, with

\[
r^6+1+t^6+t^{12}-kr^3t^3=0.
\]

Indeed substituting (X,x,y,a,b)=(-t^2S,S,T,rS,tS) gives C=T^6 plus this
polynomial times S^6. Its r derivative is a unit at t=0. This is the
infinity end of the genus-25 family, not a spurious initial solution.

At t=0 put g=p+1. The quadratic part of Q is 21168*delta^2 and its
pure g cubic coefficient is -550. After eliminating the six independent
normal equations, the remaining surface equation therefore has a unit
square in one transverse direction. For t nonzero, the previously
proved genus-25 calculation gives a transverse ordinary cusp along the
exact attachment curve. The vanishing gradient and rank-one quadratic
identities extend to t=0. Completing the square with parameters leaves
g^3 times a unit; the nonzero cubic coefficient above verifies that the
unit persists at t=0.

Thus the germ is a uniform ordinary cusp. Its normalization is smooth
with local coordinates (t,tau), where g is tau^2 times a unit. The
genus-25 boundary is tau=0 and the exceptional elliptic component is
t=0; they meet transversely. E0 is smooth, so the normalized exchange
threefold is smooth there too. No additional exceptional surface is
needed at this attachment.

This controls the six genus-25 infinity attachments, for all three norm
choices, using the previous generic cusp theorem plus the exact new
center and jet. It does not control every other point above the same
original six junctions.

## 5. The repeated d axis has a rational quotient

For the other repeated axis use the cover chart

\[
\begin{aligned}
X&=t^7pS+t^{16}qT,&a&=rS+t^{15}hT,&b&=t^2S+t^8dT,\\
u&=t^{36}US^2+t^{42}MST+(v+t^{48}N)T^2.
\end{aligned}
\]

The division orders are (0,15,24,30,36,42,48). On d nonzero the initial
solution is

\[
p^2=-28d/r,\quad h=-kdp/(6r^2),\quad q=35d/r^3,\quad
U=5d^4/v^2,\quad M=2d^5/v^2,\quad N=d^6/(3v^2).
\]

The full normal determinant is a nonzero monomial in r,d,p,v, as recorded
in the report. The deck action (t,p,h) maps to (-t,-p,-h), with all
other displayed parameters fixed. It fixes every original line and
norm coefficient. Generically it exchanges the two signs of p freely;
there are not two separate normalization components.

The compact exceptional curve of the cover is rational, and its quotient
is rational as well. The deck action fixes the exchange coordinates, so
the quotient boundary surface is birational to P1 times E0 and has pg=0.
The points d=0 and infinity, including their attachments, remain open.

## 6. Every existing form is regular on these three controlled loci

The exact ambient determinants have orders 74,113,173 in the three
charts. Subtracting the seven equation orders gives canonical orders
-10,-13,-22. The normal determinants are units on the stated normalized
open loci; changing a ramified boundary parameter does not change the
normal order.

| Chart | First old 18 | Second old 18 | Old K3 18 | Coordinate 18 |
| --- | ---: | ---: | ---: | ---: |
| First rational component | 20 | 19 | 20 | 8 |
| Elliptic component | 35 | 31 | 26 | 5 |
| d-axis cover | 44 | 45 | 50 | 29 |

Entries are minimum lower bounds for the three-form orders, computed
from all 72 polynomial numerators, including the final repaired indices.
All are positive. There is no added component residue on these surfaces
for these forms. The known genus-25 component retains the zero-residue
pole subtraction proved previously.

The pg=1 elliptic-product surfaces are vertical boundary surfaces in the
model over the resolved norm base. They must not be confused with
exceptional surfaces of a resolution of the exchange space after that
base resolution. The exchange is smooth at the generic points here.
Neither their positive pg nor the absence of residues from our existing
forms proves that their holomorphic forms extend globally.

## 7. The new intrinsic target block has dimension three

The complete G18 calculation includes the parameter and fiber actions.
For ambient weights (gX,gx,gw,gy,ga,0), p and delta are invariant, as is
W and the differential dp/W on E1. The component labels r,v have weights
ga-gx and 2gw-2gy. In the x=S,y=T frame the elliptic differential dS/G_z
has weight gx+gy-2gw.

Use r^i*v^j, 0<=i<=5 and 0<=j<=2, for functions on the eighteen labels.
Evaluating the full characters gives exactly the three protected
holomorphic two-forms with label powers

\[
(i,j)=(1,0),(3,0),(5,0).
\]

They multiply dp/W wedge dS/G_z. This counts the entire H2,0 of these
product surfaces, since each has dimension one. It is separate from the
five-dimensional intrinsic block on the genus-25 surface. No claim is
made that either block extends to H2,0 of the resolved threefold or maps
nontrivially to the protected class.

## 8. Remaining points and the next calculation

The first rational curve still needs lambda=+/-sqrt(12), where it
reaches the common origin; lambda=-2+/-2sqrt(2), where it meets the
repeated p-axis component; and lambda=-4,infinity in the complementary
weighted charts. The elliptic component still needs p=0, its infinity,
and its points at delta=infinity over 9p^2=8. The d-axis quotient still
needs d=0,infinity. Several entries describe the same intersections;
transition maps, rather than separate endpoint counts, should identify them.

The next concrete task is the common origin p=q=d=0 and its matching to
the p=0 points of E1 and the d=0 endpoint. The other complementary
weighted-chart points must then be covered. Only after those checks can
the whole original junction be called resolved. The broader global
coverage gaps and positive supported-class construction are unchanged.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_shared_junction.py
```

The [report](norm-shared-junction.json) saves all original-polynomial
initial equations, determinants, center solutions, pole bounds,
character signatures and explicit scope limits. These exact CAS checks
and the written local arguments are not Lean kernel verification.
Protected files are unchanged; no paid compute was used.

The framework is classical weighted blowup, normalization, adjunction,
Poincare residue, and the Morse lemma with parameters. For the adjunction
and residue background see the Stacks Project
[Tag 0E9Z](https://stacks.math.columbia.edu/tag/0E9Z) and
[Tag 0FMU](https://stacks.math.columbia.edu/tag/0FMU).
The target-specific calculations build on the linked research checkpoints
and were prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
