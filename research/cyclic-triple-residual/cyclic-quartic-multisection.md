# A genus-28 multisection with nonzero transferred pairing

The [section bound](cyclic-quartic-six.md) leaves multisections open. Here is a positive control with two actual motions. It also gives a local obstruction that applies even when one deforms the multisection without requiring it to come from a single quartic root.

Use [reflection surface I](cyclic-reflection-surfaces.md), the [pair correspondence](cyclic-quartic-pairs.md), $k=5/7$ and
$$
 E=uwx(vx^2+T^3),\qquad F_{\rm I}=F_*+kE,\qquad F_\tau=F_{\rm I}-\tau kE .
$$
The protected member is at $\tau=1$. On $F_{\rm I}$ we obtain a smooth normalized source of genus 28, degree 18 over the pair parameter $a$, with nonzero incidence trace on $A=u^3x^3$. At the indicated characteristic-zero lifts its local family of maps in this pencil is a smooth surface supported over $\tau=0$ after removing source isomorphisms and common scaling. We allow the smooth source, the base map and the map to the parameter line to vary. This is a local statement at those lifts. No conclusion about all multisections at $\tau=1$ follows.

## The cubic of the other roots

On the source line of the cyclic quotient denote the four sextic rows by $v,T,x,y$ and the other rows of degrees $2,4,6$ by $U,L_0,D$. The original source has $z^3=D$, $u=z^2 U$, $w=z L_0$. Put
$$
 B=u^3=D^2 U^3,\quad W=w^3=D L_0^3,\quad R=DUL_0,\quad
 J=T^3+vxy,\quad K=kJ,\quad X=DU^3,\quad Y=L_0^3 .
$$
In this note $B$ is a distinguished root and $K$ is the coefficient called $L$ in the pair equation. Put $C=R^3=BW$. For the ambient coefficient $M$ use the formula in that equation with the additional term $(1-\tau)kRx(vx^2+T^3)$. At $\tau=0$,
$$
 P(q)=(q-B)\big(q^3+(B+K)q^2-W^2q-BW^2\big).
$$
Choosing a second root $q=aW$ gives the bidegree $(18,3)$ equation on two projective lines
$$
             (a^2-1)(W a+B)+K a^2=0 .                         \tag{1}
$$
In particular this chooses the three pairs containing $B$. Its normalization is denoted by $\pi:\Sigma\to\mathbb P^1$ over the first line. The four base rows and $R$ on $\Sigma$ are pulled back by $\pi$.

## Choice of lifts

All finite tests below are in the [replay](cyclic_quartic_multisection.js). Use the first seed of the degree-eighteen calculation with the orthogonal change of reflection I. In the chart $(1,t)$ its last three rows are $U=t,L_0=1+t^2+t^4,D=t+t^5$ with the indicated homogeneous degrees. Over the field of five:

* $D$ has six simple roots. $L_0$ is squarefree and coprime to $D,U$. The common zeros of $D,J$ are exactly $0,\infty$, simple there.
* $X,Y$ are coprime. $X+Y$ is squarefree. $X-Y$ has double roots at $1,-1$ and its other roots are simple. Their product is coprime to $RJx(vx^2+T^3)$.
* The four sextics define an immersion. Two minors of their homogeneous derivative matrix have no common zero. At $t=1$ the two wedges of $v$ with $T,x$ relative to that value have just the indicated point as common zero, with multiplicity one. Thus the map is birational onto its image. These tests persist at the lifts.

In the reflection-fixed chart there are 24 inputs and 19 independent equations, with differential of rank 19. To get $J$ nonzero at the roots of $D$ in characteristic zero, append the change of $J$ at the moving root $0$. This is $\delta J(0)-\delta D(0)$ since $D'(0)=J'(0)=1$ at five. The rank becomes 20. Infinity is handled by reflection. We can therefore choose unramified lifts with the desired nonvanishing, even just by choosing one free digit and applying Hensel. The paired-motion test from reflection I persists by its unit minors.

We also need $U$ nonzero at those roots. The analogous change $\delta U(0)-\delta D(0)$ does not raise rank. However, appending the column for the inhomogeneous term $F_{\rm I}/5$ at the integer representatives of the seed, with zero in the extra slot, raises it to 20. Here one evaluates the Fermat powers modulo 25 and the mixed part with coefficient $1/7$ modulo five. Thus setting the first change of $U$ at the moving root to zero is impossible. This proves coprimality at the lift. The free choices can be made algebraic by taking algebraic parameters in the Hensel chart.

## Ramification, genus and degree

The discriminant in $a$ divided by $D^2$ is the binary form of degree 60
$$
 Y^2(B+K)^2+4D^2Y^4+4U^3(B+K)^3-27D^2Y^2X^2
                       +18D Y^2 X(B+K).
$$
At five this is $4D^2(X^2-Y^2)^2$. Each root away from $D$ has multiplicity two or four. In a local parameter at such a residue root the term linear in $K$ has coefficient $D X(12X^2+20Y^2)$, a unit, and $J$ is a unit. The constant contribution from the lifted square has valuation at least two. Rescale the parameter at a lift of the residue point by $5^{1/m}$ for multiplicity $m$. After division by five the reduction is a nonzero constant plus a nonzero multiple of the $m$th power. Thus all these roots separate.

At a lifted root $t_0$ of $D$ rescale the local coordinate $D$ by $K(t_0)\ne0$. On this scale $K/K(t_0)$ reduces to one since $k$ has positive valuation. Dividing by $K(t_0)^2$ gives $Y^2+4Y^4 z^2$ in the scaled variable $z$. This has two distinct nonzero roots. Thus there are 60 simple discriminant points off $D$.

There is no vertical component since $D,J$ are coprime at the lift and $X,Y$ are coprime. Over each root of $D$, equation (1) has an ordinary node at $a=0$, with tangent polynomial $K a^2-YDa-U^3D^2$. Its two slopes are distinct and nonzero by the unit $Y$ and coprimality just proved. The point at infinity there is simple over the first line. Away from $D$, simple discriminant gives smoothness with simple ramification, including the projective chart at infinity. Reducibility would require components of positive degrees over the first line adding to three. Their intersection number would be at least 18, impossible with just the six ordinary nodes. Thus $\Sigma$ is connected and has genus $17\cdot2-6=28$. Equivalently $\pi$ has degree three with 60 simple branch points. The degree over $a$ is 18, with total ramification degree 90. The base projection is birational on the first line, so the map recording the base and $a$ is birational onto its image.

## The actual pairing

Use the finite projection $f$ of the fourfold to the weighted base $(v,T,x,y,R)$ of weights $(1,1,1,1,2)$. Its coordinates have no simultaneous zero on the fourfold. On the open where a weight-one coordinate is nonzero it is finite flat of degree 12, by the quartic and the three choices of the lift or by flatness over a smooth base. The base curves here avoid the complementary point.

Let $\Phi$ be the base curve from the first line and $\mathcal C$ the original degree-eighteen curve upstairs. Apply reverse pair incidence to $\Sigma$ and lift by all three choices of the cyclic quotient. As cycles on the fourfold this gives
$$
                 3\mathcal C+(f^*\Phi-\mathcal C)
                         =2\mathcal C+f^*\Phi .
$$
This follows at the generic points by counting the three occurrences of the distinguished root and one occurrence of every other root. Take closures of the dominating curves. The full pullback term has zero two-form trace. Indeed it comes from the family of all base maps with four sextic rows and one degree-twelve row, with the sextics basepoint free. This is an open of an affine space of coefficients. The finite flat pullback of the universal parametrized curve gives a correspondence there. Its trace extends over a smooth projective rational compactification by closing the cycle, and the compactification has no holomorphic two-forms. Restriction agrees with the family trace by flat pullback and pushforward, or equivalently by restricting the correspondence on the open. Consequently the trace of the lifted incidence is twice the original nonzero trace on the two motions. In particular one has a genuine two-dimensional family of multisections.

## A divisor of 24 collisions

Define the binary form
$$
                 H=2X^2+K U^3-2Y^2,\qquad
                 D^2 H=2B^2+KB-2W^2 .
$$
It has degree 24. At its roots, $B$ occurs twice in the quartic, and $D,U,L_0,J$ are units by reduction. The root has multiplicity exactly two by the second derivative of $P$ at $B$ modulo five. The other two roots are distinct and different from $B$. Indeed two double roots would force $K=0$ by the vanishing linear coefficient and nonzero constant coefficient. These assertions also give distinct sheets of the cubic on the scheme cut out by $H$, after an étale extension. We use the full length 24, without assuming the zeros of $H$ simple.

For an infinitesimal change of a map to the pair cover in the pencil, take the two sheets over $H$ that pair $B$ with either of the other two distinct roots. Their $a$ values are nonzero, finite and different from $\pm1$ by (1). The two quadratic factors of the quartic each vanish at $B$ modulo $H$ on each of these sheets. Differentiate the factorization at the fixed root value $B$. It follows that $\delta P(B)=0$ modulo $H$. After division by $B^2$ this requires
$$
               \delta M+B\,\delta K+6W^2\delta R/R=0
                         \pmod H,                              \tag{2}
$$
including the ambient coefficient change in $\delta M$. This is an equation on the projected motion. The spatial part kills both homogeneous derivatives of the base curve modulo $H$ by the original equation and $P'(B)=0$ there.

## Why the projected motion descends

Let $N$ be the normal bundle of the immersed first line in the weighted base. The homogeneous derivative matrix of $(v,T,x,y,R)$ gives the exact sequence
$$
 0\longrightarrow \mathcal O(1)^2
 \longrightarrow \mathcal O(6)^4\oplus\mathcal O(12)
 \longrightarrow N\longrightarrow 0 .
$$
Indeed Euler contraction gives six times the weighted radial row, and the other direction is the tangent to the source. We have
$$
              \pi_*\mathcal O_\Sigma=
              \mathcal O\oplus\mathcal O(-18)\oplus\mathcal O(-12)
$$
with generators $1,Wa,B/(Da)$, respectively. Off $DW=0$ this follows from the monic cubic, using
$$
                 B/(Da)=(W a^2+(B+K)a-W)/D .
$$
Over $L_0=0$ we have $B+K$ a unit and the two finite roots are distinct and nonzero. The value $Wa$ separates the point at infinity and the last generator separates the finite roots. Over $D=0$ the two branches through the node have different nonzero slopes in $a/D$, so $B/(Da)=DU^3/a$ separates them, and $Wa$ again separates the infinite point. This proves the claimed basis on the normalization.

The projection of a first-order map of a varying smooth source has a canonical normal component in $H^0(\Sigma,\pi^* N)$. Local choices of source trivializations differ by tangent vectors and hence do not change this component. We claim the spatial part of (2) induces an injection on
$$
             H^0(N(-12))\longrightarrow H^0(\mathcal O_H(24)).
$$
It is a map to the indicated twist since the unshifted variation has degree 36. To check it, multiply by the unit $U$ on $H$ and reduce at five. Up to scalar the equation on the five coordinate changes has row
$$
                 (U v^5,U T^5,U x^5,U y^5,D L_0^5).
$$
The test is on the affine chart $(1,t)$, where $H$ has degree 24 also after reduction. Trivialize line bundles there.

For details, twist the normal sequence by $-12$. A section is represented by one scalar in the last row and two Laurent polynomials with terms $t^{-1},\ldots,t^{-10}$ representing $H^1(\mathcal O(-11))^2$. Multiply these by the two derivative columns. The coefficients of $t^{-1},\ldots,t^{-5}$ of each of the first four products after summing must vanish, the usual condition in $H^1(\mathcal O(-6))^4$. Use the nonnegative powers of the products as the local lift and add the scalar in the fifth row. A simultaneous change of sign of the Laurent representatives just changes the choice of convention. The 20 conditions have rank 19 on the 21 inputs. Appending the 24 remainders from (2) gives rank **21**. These ranks are checked directly in the replay. Injectivity follows also in characteristic zero by the full minor, with $H$ and the row lifted before taking the remainders. It implies $H^0(N(-18))=0$ as well. Indeed multiplication of any such section by homogeneous sextics gives sections of $N(-12)$, and the combined rank 19 on the first 20 conditions bounds $h^0(N(-12))$ by two. A single nonzero section of $N(-18)$ would give seven independent ones.

Thus the normal motion is the sum of a motion from the first line and a section of $N(-12)$ multiplied by $B/(Da)$. Subtract (2) on the two sheets just described. The ambient term and the descended motion cancel, and the difference of the two values of $B/(Da)$ is a unit on $H$. Injectivity kills the extra section.

The remaining normal section lifts to changes of the five rows on the line since $H^1(\mathcal O(1))=0$. After that change the map factors to first order through a deformation of $\pi$. Locally the difference is a tangent motion of the immersed line, which determines the change of the parameter uniquely by immersion. These local changes therefore glue, allowing the given deformation of the source. This is the step allowing the original projection to deform without assuming a trigonal presentation in advance.

## The six marked roots and the last obstruction

All roots of $R$ are simple at the chosen lift. Thus a first-order deformation of this row splits as $R'=D'U'L_0'$ of the same degrees by coprimality. Write $B'=(D')^2(U')^3,W'=D'(L_0')^3$ and compute the infinitesimal residual $\rho$ of
$$
                         (B')^2+(W')^2+K' B'+M' .
$$
It has degree 36 and is divisible by $H$ by (2). Indeed taking the $B$ variation at fixed $R$ adds a multiple of $2B^2+KB-2W^2$ at the collisions. This statement concerns the base rows after descent.

At the two simple zeros of $a$ over each root of $D$ we impose the equation that $R$ vanish on the zero divisor of $a$ locally. This holds for every actual deformation by the pole of $G=M-(a+1/a)R^3+K^2/(a-1/a)^2$. For the local dimension statement one may impose it before taking tangents: on the open of simple zeros it is a closed condition that holds on every reduced family. We make no assertion about infinitesimal maps defined by an unsaturated equation alone. Since $\pi$ is étale there and $R'$ has a simple zero, $a$ and the pullback of $D'$ generate the same local ideal, also to first order. The pair identity now gives divisibility of $M'$ by $(D')^2$ on those branches. This descends to the base by étaleness. The other three terms in the residual are already divisible by $(D')^2$, so $D^2$ divides $\rho$.

Consequently $\rho$ is a scalar multiple of $D^2 H$. Changing the splitting by scaling $U'$ and inversely scaling $L_0'$ changes the residual by an arbitrary such multiple, since its derivative is $3D^2 H$. We have recovered an actual first-order solution of the original degree-eighteen binary equation with the same ambient motion.

Conversely the distinguished-root construction determines the pair map uniquely from those rows locally up to isomorphism of the source. For the infinitesimal version, the generic factor in (1) continues to hold once the residual is killed: the complementary factor is a unit at the generic point of this component. Extend the cubic identity across the source by schematic density. The deformed cubic has the same simultaneous normalization, obtained by separating the two branches using $a/D'$ at each node. The preceding simple-zero condition makes the source map factor through this separation. The resulting map to the normalized cubic reduces to an isomorphism, hence is an isomorphism over the dual numbers by flatness. This also shows that deformations of the source without a change of the descended rows give no additional tangents.

At the seed the full binary map differential has rank 36 in 37 rows. Adding the column for $R x(vx^2+T^3)$ raises the rank to **37**. These are the two final tests in the replay. The full rank persists at the lift, and the binary rank is still 36 by the two actual motions and the five frames of reflection I. In characteristic zero multiplication of the added column by $-k$ does not change the rank. Thus the transverse parameter $\tau$ cannot move to first order. The remaining tangent dimension modulo frames is at most $43-36-5=2$. Frame changes of the original binary parametrization give isomorphic pair maps. The nonzero trace supplies the two independent actual motions.

The local dimension is therefore two and the germ with the indicated incidence conditions is smooth. Equivalently one can apply the dimension and tangent argument to the reduced germ of maps with smooth source. The two-dimensional subfamily at $\tau=0$ fills this germ, so there is also no ramified branch leaving the central member there. The result does not address other lifts, degenerations of the source, or an unrelated family that reaches the protected member.

~~~sh
node research/cyclic-triple-residual/cyclic_quartic_multisection.js
~~~

The existence and nonzero seed trace also use the [reflection replay](cyclic_reflection_surfaces.py). The finite tests here use no external packages.
