# Quadratic pairs without a distinguished root

There is a surface of actual curves realizing the $2+2$ case of the [orbit test](cyclic-quartic-orbits.md). On [reflection I](cyclic-reflection-surfaces.md) the projected curves have genus two, the incident curves upstairs have genus 55, and the two-form trace of $A=Ux^3$ is nonzero. In fact the trace on this surface has rank 60 on the $\gamma$-invariant sextic inputs. Removing the two extra monomials is obstructed. The [integral calculation](cyclic-quartic-double-unitary.md) tests the entire unitary orbit of this reduction on the exact member.

## The section and the two covers

Use $U=u^3$, $W=w^3$, $R=uw$, $C=R^3$, $k=5/7$. Put $b=x+y$, $z=x-y$, $Z=z^2$. With $F_*$ normalized as in the [quartic transfer](cyclic-quartic-pairs.md), put
$$
 E=R x(vx^2+T^3),\qquad F_I=F_*+kE=U^2+W^2+k\ell U+M,
$$
$$
\begin{aligned}
 \ell&=T^3+v(b^2-Z)/4,\\
 M&=v^6+T^6+(b^6+15b^4Z+15b^2Z^2+Z^3)/32\\
 &\quad + k\left((R^2+vT^3)(b^2-Z)/4+
 R\left(v(b^3+3bZ)/4+T^3 b\right)\right).
\end{aligned}
$$
This is smooth by reduction at five. Write $a=s/t$ for the pair parameter and
$$
 d=s^2-t^2,\qquad D=(st)^2(s^2+t^2).
$$
Take binary forms $(v,T,b,Z,B,H)$ of degrees $(3,3,3,6,4,7)$ on the parameter line. Require
$$
 R=stB,\qquad \ell-dH=0,\qquad M-DB^3+k^2(st)^2 H^2=0. \tag{1}
$$
These are 29 scalar equations on 32 coefficients. Divide by weighted scaling with weights $(1,1,1,2,2,3)$. The parameter is fixed by the pair, so there is no source frame group on this line. Here is a point modulo five, with entries in order of increasing exponent of $t$.

~~~text
v  1 2 3 1
T  2 1 1 4
b  1 2 3 2
Z  4 0 3 0 3 0 3
B  1 0 0 0 1
H  1 4 3 1 4 4 2 2
~~~

One way to find it is to require $DB^3-3Z^3$ to be a sum of three scaled sixth powers of cubics. The positions $5i+j$ for $0\le i,j\le 3$ give a symmetric matrix over the prime field. Require vanishing at the three missing positions $4,9,14$, rank three and a presentation with weights $1,1,3$. Then test the first equation of (1). Only verification of the displayed point is needed.

The differential $J$ of (1) on sections has rank 29 modulo five. Fixing the three free coefficients in a unit minor gives algebraic characteristic-zero lifts by the étale implicit function theorem. We get a smooth surface after scaling. All assertions below can be made at such a lift and on an open of its component, with algebraic constants embedded in $\mathbb C$.

The double cover $\pi:\Gamma\to\mathbb P^1$ with equation $z^2=Z$ has genus two. The three cubics $v,T,b$ have no common zero and span dimension three. They map the line birationally to a plane cubic, since three is prime and the image is not a line. The projected curve with coordinates $(v,T,x,y,R)$ therefore recovers $a$ and the point of $\Gamma$ generically. Over this field the two factors of $U^2 F_I$ with $W=C/U$ are
$$
 U^2+ks^2HU+s^4t^2B^3,\qquad U^2-kt^2HU+t^4s^2B^3.
$$
After removing squares their discriminants are
$$
 \Delta_1=k^2H^2-4t^2 B^3,\qquad \Delta_2=k^2H^2-4s^2 B^3 .
$$

Both have 14 simple roots. Indeed $B,Z$ are squarefree and coprime modulo five, $H$ is a unit at the roots of $B$, and all three are units on the axes. At each root of $B$ use $B$ as local coordinate in a trivialization, rescale it by $5^{2/3}$ and divide by $25$. The residual equation is a cubic with nonzero constant and three simple roots. At the remaining double root of the reduction use $t$ for $\Delta_1$ or $s$ for $\Delta_2$, rescale by five and obtain a separable quadratic. These account for the degree and avoid $Z=0$. The discriminants have no common zero since $B$ is a unit at $s^2=t^2$ and $B=0$ is impossible there or at a discriminant root. Their square classes stay independent on $\Gamma$, by the disjoint simple branch divisors. In particular neither quadratic has a rational root there.

For the first pair let
$$
 h+h'=-kH,\qquad hh'=t^2B^3,\qquad U=s^2h,\quad W=st h'.
$$
Here $h$ has degree seven. The compositum of the two double covers given by $Z,\Delta_1$ has genus 17, since there are 20 disjoint branch values with contribution two each in degree four. Normalize it in $u^3=s^2h$, with $u$ in degree three, and put $w=R/u$. The cubic cover ramifies at all four points over $s=0$ and the two points over $t=0$ with $h$ of order two. At a zero of $B$ the vanishing sheet has order three. There are no other contributions. This proves connectedness, and
$$
 2g-2=3(2\cdot17-2)+6\cdot2=108.
$$
Both $u,w$ extend, as is also seen from their cubes. The construction varies in smooth families locally on the surface. The double branch divisors stay simple and disjoint, and at the specified zeros the cubic normalization is locally the normalization of a monomial times a unit with unchanged exponent. We use the resulting smooth-source maps to $F_I$, allowing collisions in their images.

## The normal bundle in the space of pairs

For a general $\gamma$-invariant sextic near this one normalize the coefficients of $U^2,W^2$ by rescaling $u,w$. The remaining terms are $LU+NW+M$, with $L,N,M$ of weights $3,3,6$ in $(v,T,b,z,R)$, where $R$ has weight two. Introduce $H_1,H_2$ by
$$
 sH_1+tH_2=L/k,\qquad tH_1+sH_2=N/k,\qquad
 M-DB^3-k^2stH_1H_2=0,\qquad R=stB. \tag{2}
$$
In the weighted fibers over the line, $B$ has weight two and twist $-2$ on the line, and $H_1,H_2$ have weight three and twist $-1$. The four base rows have weight one and twist zero. We use the open where some weight-one row is nonzero. Write $Y$ for this chart of pairs. Indeed with $j_i=kH_i$ the two factors are
$$
 Q=U^2+s j_1U+aC,\qquad Q'=U^2+t j_2U+C/a,
$$
$$
 U^2F=Q Q'+U^2G,\qquad G=M-(a+a^{-1})C-stj_1j_2 .
$$
At $F_I$ the second linear equation gives $H_1=sH$, $H_2=-tH$ everywhere, including at $d=0$. The quotient by the reflection replaces $z$ by $Z$ and recovers (1).

Let $\mathcal N$ be the normal bundle of the section of this quotient. With $\mathcal O(i)$ on the parameter line put
$$
 \mathcal V=\mathcal O(3)^3\oplus\mathcal O(6)\oplus\mathcal O(4)\oplus\mathcal O(7),
 \qquad \mathcal W=\mathcal O(9)\oplus\mathcal O(18).
$$
The sheaf differential from $\mathcal V$ to $\mathcal W$ is onto by surjectivity on sections and global generation of the target. Its kernel modulo the weighted Euler line is $\mathcal N$, of rank three and degree $-1$. In (2) the extra equation just replaces $\mathcal O(7)$ by the kernel of $\mathcal O(8)^2\to\mathcal O(9)$ given by $(t,s)$. Write $J_i$ for the map on sections after twisting both bundles by $i$.

The ranks of $J_0,J_{-1}$ are 29 and 26, the latter on 26 columns. Thus $h^0(\mathcal N)=2$ and $h^0(\mathcal N(-1))=0$, giving
$$
 \mathcal N=\mathcal O^2\oplus\mathcal O(-1).
$$
The section is transverse to $Z=0$. The inverse image $\Gamma$ is smooth in a smooth open of $Y$, and flat base change of the regular embedding gives its normal bundle $\pi^*\mathcal N$. Since $\pi_*\mathcal O_\Gamma=\mathcal O\oplus\mathcal O(-3)$, it has just the two sections already integrated by (1). Thus the full local Hilbert space in this chart is a smooth surface at fixed $F_I$. This allows the abstract genus-two curve, the map to the line and the section bundle to vary. A deformation of the embedded curve as a map into the chart is still an embedding locally in the deformation space.

## The trace test

For a sextic variation only its reflection-odd part
$$
 z(S+UP+WQ_0)
$$
is needed. Here $S,P,Q_0$ have weights $5,2,2$ in $v,T,b,Z,R$. The trace on the two motions, up to a common nonzero factor, is the class of
$$
 \boxed{\left(0,\ d S + kH\left(2(st)^2 P-st(s^2+t^2)Q_0\right)\right)
        \quad\text{in }\operatorname{coker} J_{-1}.} \tag{3}
$$
The second entry has binary degree 17. This cokernel is a line.

First, the infinitesimal normal obstruction in the odd summand for (2) is in $H^1(\mathcal N(-3))$. It is the boundary of the variation of the three rows, after factoring out $z$. This follows from the normal sequences, or by taking local solutions to the linearized equations and subtracting them. Even variations give zero in $H^1(\mathcal N)$. Multiplication by $d$ takes the odd class to $H^1(\mathcal N(-1))=\operatorname{coker}J_{-1}$. Now the first two rows can be eliminated without poles by the adjugate of their matrix. Equivalently differentiate $dG$ with respect to $M,L,N$ in the direction $S,P,Q_0$ at $L=kdH,N=0$. The resulting polynomial is (3), up to the overall sign of the boundary.

Here is why this particular projection of the obstruction computes the two-form on the surface. Trace the holomorphic four-form of the sextic along incidence with the chosen pair, including all three cyclic lifts. On $v=1$ the change from $(u,w)$ to $(U,R)$ has determinant $3U$. As in the [pair identity](cyclic-quartic-pairs.md#the-six-pairs), the sum of $U_i/(U^2F)'(U_i)$ over the chosen roots equals $1/(aG_a)$. The proof by differentiating $Q Q'+U^2G$ works unchanged with $N$ present, since $Q$ still has constant term $aC$. Thus the traced form, up to a constant, is
$$
 \operatorname{Res}_{G=0}\frac{(da/a)\wedge dR\wedge dT\wedge db\wedge dz}{G}.
$$
On $t=1$, $R=aB$ cancels the apparent pole at $a=0$. The other chart works the same way. Reintroducing the two linear equations in (2) multiplies their complete-intersection residue by the determinant $d$. Consequently along $\Gamma$ the traced form corresponds to $d$ under
$$
 K_Y|_\Gamma=K_\Gamma\otimes\det(\pi^*\mathcal N)^\vee
             \simeq \pi^*\mathcal O(2).
$$
Equivalently replacing $dz$ by $dZ/(2z)$ gives the adjunction differential $da/(2z)$ on the cover. The odd factor $z$ in the normal class cancels this denominator. Wedging with a basis of the two motions gives the isomorphism from $H^1(\mathcal N(-1))$ to $H^1(\det\mathcal N(-1))=H^1(K_{\mathbb P^1})$ by the splitting above. The trace on this last line is nonzero.

### Compatibility at ramification

For detail, the trace of the four-form can be taken before forming the Kodaira–Spencer boundary. Work locally analytically over a disk of sextic variations with smooth total space near these curves. The incidence closure is finite over the pair chart. In a weight-one trivialization both $u^3$ and $w^3$ satisfy monic equations, with products of their two values $aC,C/a$ and sums $-skH_1,-tkH_1$, respectively. Their coefficients extend because $R=stB$. Use the closure of the generic sheets.

A regular differential on the source of a finite correspondence traces to a regular differential on a smooth base. One can normalize and check in codimension one. After unramified extension a transverse parameter pulls back to a power $q^e$ of a uniformizer. A differential using $dq$ can introduce at most $q^{1-e}$ in the coefficient downstairs, and summing conjugates removes all negative powers in this range. Regularity in codimension one suffices on the smooth base. The same argument applies to absolute differentials on the total space.

In particular, choose local absolute four-form lifts of the relative volume on the family of sextics. On sufficiently small opens in the pair chart use disjoint neighborhoods of the finitely many image points to choose the lifts on all sheets. Trace them. These are regular lifts of the traced relative form. Their differences are $d\epsilon$ wedged with the traces of the three-form differences after removing $d\epsilon$, for disk coordinate $\epsilon$. Restrict to the central curve family. The same traces on that family are obtained by using the smooth incident curves, since this holds over the dense simple-root open and both sides are regular. This proves compatibility of the boundary cocycles, including at the axes and the branching points. Evaluating the three-forms on the motions and a curve tangent gives the [curve-family pairing](../../docs/03-geometric-support.md#32-curve-correspondences-and-fibrations). Equivalently the boundary of the volume is contraction with the Kodaira–Spencer class, so the normal obstruction calculation above computes that pairing. This argument requires no simultaneous smooth normalization of the incidence for arbitrary ambient variations.

## The protected numerator and the return direction

Set $\alpha=(3b^2+Z)/8$. The odd parts of $A$ and $E$ are respectively $zU\alpha$ and $zR(v\alpha+T^3/2)$. Divide the first test column by $2k$ in characteristic zero before reduction. The two degree-17 entries to test are
$$
 (st)^2H\alpha,\qquad d\,stB(v\alpha+T^3/2).
$$
Each increases the rank from 26 to 27 modulo five. This proves a nonzero trace for the stated source on $F_I$. It also obstructs the direction $-kE$ back to $F_*$. In the pencil the total tangent space to the pair Hilbert germ therefore still has dimension two. It already contains a smooth two-dimensional fiber, hence the germ equals that fiber, excluding ramified escape there. This last assertion concerns the pair chart. The nonzero trace for $E$ also prevents an ordinary first-order lift of the incident smooth-source map in that direction, by naturality of the Kodaira–Spencer obstruction modulo curve tangents.

## Rank on the whole surface

There are 180 $\gamma$-invariant sextic coefficients, including the two normalized above. Of these 66 are odd, with $50,8,8$ columns of types $S,P,Q_0$. Evaluate (3) along one formal arc on the section space. Divide the $P,Q_0$ columns by $k$ before reducing. The 60 coefficients of orders 0 through 59 have rank **60** modulo five. The six zero columns in the reduction correspond to $z i^5$ and $z^5 i$ for $i=v,T,b$.

The [arc replay](cyclic_quartic_double_span.py) fixes three free digits per positive order, solves by a right inverse of $J_0$ and verifies both equations through order 59. It lifts a generator of the left kernel of $J_{-1}$ by the same procedure and checks the full product is zero. Both lifts work over the unramified coefficient ring starting at the characteristic-zero point by the unit minors. Thus the minor proves linear independence in characteristic zero on the formal neighborhood. Equivalently the corresponding regular trace sections are independent on the algebraic surface. A choice of motion basis or of generator of a line changes all columns by the same unit along the arc.

The six odd infinitesimal coordinate changes mixing $z$ with $v,T,b$ give independent Jacobian directions, as seen already at the Fermat reduction. They and the even directions have zero trace. Hence the rank is exactly 60. By the residue description these 60 dimensions exhaust the reflection-invariant part of the $\gamma$-invariant primitive $(3,1)$ space. The reflection reverses the volume, so its invariant forms use odd numerators. In particular this one cylinder detects that entire part. Equivalently its transpose supplies the part by divisor support, using the nondegenerate pairing with conjugates on a smooth projective model of the parameter surface.

### Where the surface persists

In the $\gamma$-invariant coefficient space the local locus preserving a two-dimensional pair Hilbert germ here is exactly the locus preserving this reflection up to changes of the four base coordinates.

Indeed eliminate the relative Hilbert equations with independent linear parts in the curve variables. The completed ring is a quotient of the ambient power series ring with two extra curve parameters. All remaining equations vanish at the central ambient point as series in the two parameters. For the full surface to persist these series must vanish identically in the two parameters, so take the ideal of their coefficients in the ambient ring. Equivalently this tests a full formal surface over an ambient arc. A tangent to this locus must lift every central curve to first order and hence annihilate (3) everywhere. Thus the codimension of its tangent space is at least 60.

Conversely all even variations admit the family by surjectivity on sections in the expanded equations (2). The extra linear row on sections is surjective with the kernel described above. Moving the reflection by the six coordinate changes adds six independent odd directions. This supplies a smooth germ of dimension $114+6=120$ in the locus, reaching the tangent bound. Equality follows by formal smooth coordinates. This does not classify other components of the space of curves, or surfaces with a different limiting curve.

## Replay

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_double.py"
python "$d/cyclic_quartic_double_span.py"
~~~

The [seed check](cyclic_quartic_double.py) also compares $7F_I-5E$ with the protected record coefficient by coefficient. The [unitary calculation](cyclic-quartic-double-unitary.md) concerns $F_*$ itself. These calculations and the geometric arguments have not been formalized in Lean.
