# An exceptional curve is necessary for either small twist

**Restriction for review on the fixed member.** Write $\mathcal M$ for the [threefold of unframed weighted lines](cyclic-prym-delta.md) with Plücker class $H$, and $\Delta$ for the discriminant of its binary cubic $Z$. Form the incidence $\mathcal S$ by marking a **double** root on the full weighted line scheme. In a line coordinate $t$ its two additional equations are
$$
                           Z(t)=Z'(t)=0 .
$$
We regard as bad the points where this scheme is not smooth of dimension two. Use only the locus $Z\not\equiv0$ in defining bad points.

A nonconstant elliptic map from either row of the [small-field table](cyclic-prym-root-fields.md#what-to-try-at-the-smallest-degrees) requires a curve of bad points of $\mathcal S$ over $\mathcal M$. More is necessary. Over such a curve a resolution of the corresponding finite cover of $\mathcal M$ must have an exceptional divisor with a general fiber component mapping **nonconstantly** to $E\colon y^2=x^3+1$. In the quadratic case use the cover ordering all three roots. In the cubic case use the cover marking one root and adjoining a cube root of $\Delta$. Normalize and resolve, also resolving the maps to the marked roots. Equivalently, for this necessary condition the indicated fiber curve must have $E$ as an isogeny factor of its Jacobian.

This restricts every pair of fields of degrees below 720 with one below 360 over the spatial sextic that could contribute to the [wedge criterion](cyclic-prym-wedge.md). The bad locus does contain curves, as shown below. Existence of a bad curve or a local elliptic quotient alone would not give the desired global map or its nonzero pairing. Prepared with OpenAI Codex assistance.

## The covers

In a basis beginning with the marked root, write the coefficients of $Z$ as $(0,q_1,q_2,q_3)$. The normalization of the [root calculation](cyclic-prym-root-lines.md#normalization-at-the-mark) gives
$$
      C=\frac{4q_1q_3-q_2^2}{4q_1^4}
        =-\frac{\Delta}{4q_1^6},\qquad \Delta=q_1^2(q_2^2-4q_1q_3).  \tag{1}
$$
Thus both twists use the same discriminant, independent of the mark up to sixth powers. Ordering the roots gives the quadratic extension of the single-mark field, while the cubic extension is the pullback of $\sqrt[3]{\Delta}$ from the unmarked field. The permutation action on the ordered cover is the full $S_3$. Indeed the connected [frame field](frame-cover-connectivity.md) orders the three roots and has degree eighteen over the line field. An ordering determines the projective transformation, leaving at most three choices of scale. Alternatively the same degrees follow from the [root incidence](cyclic-prym-root-lines.md) and the three choices of mark on a squarefree cubic.

The elliptic map in the quadratic row changes by $[-1]$ under the transposition of the two remaining roots. The map in the cubic row changes by a nonidentity automorphism of order three under its cyclic group. These identities hold on the field and on equivariant resolutions. Fixed points of a nonidentity group automorphism of $E$ form a finite set.

## What happens above good points

At a general point of each discriminant surface, $\mathcal M$ is smooth and $\Delta$ has order one, by [the norm computation](cyclic-prym-delta.md#from-the-hypersurface-to-the-weighted-line-scheme). The same local description holds at **any** point with a double and a simple root where $\mathcal S$ is smooth of dimension two. Indeed $Z''$ is a unit at the mark, so $Z'=0$ eliminates the mark, and the remaining equation is the discriminant up to a unit. This follows also by separating the simple root and completing the square in the other factor. Independence of the nine equations in the eleven variables of the line, cubic and mark implies independence of the original seven line equations.

At a triple root we can remove the quadratic coefficient locally and write the monic cubic as $t^3+p t+q$. At the marked triple point the two additional differentials are $dq,dp$. Thus smoothness of dimension two forces the unmarked space to be smooth with $p,q$ part of a regular coordinate system. In these coordinates $\Delta$ is $-4p^3-27q^2$ up to a unit. The ordered cover here is smooth, by using two ordered roots and the third equal to the negative of their sum. At a single collision it is given by the ordinary square root of a parameter. In either case a rational map to an abelian variety extends across this smooth cover by the extension theorem for such maps.

For the cubic row first pass to the single-mark cover. At a double and a simple root, $\Delta$ has order one if the simple root is marked, and two in a smooth local parameter if a colliding root is marked. The normalized cube root is smooth and totally ramified in either case. At a good triple point put $q=-t^3-pt$ for the chosen root $t$. Then
$$
           \Delta=-(p+3t^2)^2(4p+3t^2).
$$
In a transverse smooth surface with $u=p+3t^2$ the local cover is therefore the normalization of
$$
                       r^3=u^2(9t^2-4u)                              \tag{2}
$$
up to a unit, which can be removed locally. For general fibers over the triple curve we can extend the residue field to an algebraic closure.

Blow up the origin in the base of (2). In the chart $u=tv$ the right side is $t^3v^2(9t-4v)$. Blow up the remaining intersection at $t=v=0$. The two exceptional multiplicities are three and six. The two strict branches are then disjoint and meet the second exceptional at distinct points, away from the first exceptional. After removing cube factors the normalized cover is smooth, since the remaining branches have multiplicity one or two and are disjoint. The first exceptional splits geometrically into three rational curves. The second has a connected cyclic cover of degree three ramified at only two points, again rational by Riemann–Hurwitz. Thus every fiber curve above the general point of this triple curve is contracted by any map to $E$. The conclusion holds on other resolutions by taking a common resolution of the transverse surfaces. Further point blowups have rational exceptional curves.

In particular over a curve whose generic point is good, every exceptional surface above that curve has zero intersection with the product of $H$ and the pullback of a positive class from $E$. Indeed intersecting with a general multiple of $H$ there gives only fibers, and the elliptic map is constant on each fiber component. Surfaces over points give zero already against $H$. The [zero cubics](cyclic-prym-delta.md#only-finitely-many-zero-cubics) have image dimension zero. All arguments apply after passing to a common equivariant smooth projective model.

## The cubic and the sign

Use a positive invariant area class on $E$. For a map $e$ to $E$ denote its pullback by $F_e$. A nonconstant map on either resolution satisfies
$$
                               H^2 F_e>0,                             \tag{3}
$$
since the map to $\mathcal M$ is generically finite and the pullback of a positive representative of a multiple of $H$ is positive definite on a dense open. Equivalently use the positive degree of the image of a general fiber.

For the cubic row every component above the generic point of a discriminant surface is fixed pointwise by the cyclic group, by the order-one and order-two descriptions above. The elliptic map is constant there. Intersect the pullback of $\Delta$ with $H F_e$. The result is $6H^2 F_e>0$, so some component contributes positively. It must lie over a curve with a nonconstant map on a general fiber component. By the local analysis this requires a bad curve as claimed.

The same argument works on the ordered cover for an elliptic map changing by sign under every permutation. Each component above a general collision is fixed by the transposition of those roots. In the quadratic row take the signed elliptic sum over all permutations of the given map. If it is nonconstant this proves the result. If it is constant there remains a standard representation case.

## The standard representation

Write the three maps as $e_{12},e_{23},e_{31}$ by labeling the transposed pair $1,2$ and using cyclic translation of labels. Extend to reversed pairs by negation. These maps are permuted according to the ordered indices under $S_3$. Write $\gamma_{ij}=e_{ij}^*\eta$ for a fixed nonzero invariant differential on $E$. If the signed sum is constant then
$$
           \gamma_{12}+\gamma_{23}+\gamma_{31}=0,
      \qquad \gamma_{ij}=\alpha_i-\alpha_j,\qquad
           \alpha_i=\tfrac13\sum_{j\ne i}\gamma_{ij}.
$$
Thus $\sum\alpha_i=0$ and the $\alpha_i$ are permuted. Nonconstancy of the starting map forces all $\alpha_i$ to be nonzero.

On an equivariant resolution let $P_i$ be the hyperplane class pulled back from the spatial point of root $i$. These three maps dominate the spatial sextic by [the marked-root calculation](cyclic-prym-root-lines.md#recovering-the-selected-frame-and-the-volume). Let $D_{ij}$ be the effective divisor of the wedge of the two root vectors in the spatial rank-two bundle. Let $\Lambda$ be the zero divisor of the scalar left by removing the three linear factors of the cubic. Then
$$
              D_{ij}\sim P_i+P_j-H,\qquad
              \Lambda\sim 3H-P_1-P_2-P_3.                             \tag{4}
$$
Indeed each root line subbundle has class $-P_i$ and the spatial determinant has class $-H$. The map from a spatial vector to its wedge with root $i$ has coefficient line of class $P_i-H$. Their product is a nowhere zero family of binary cubics up to this line twist, also at collisions. Dividing the given cubic by it leaves a regular scalar with precisely the stated class. Thus $\Lambda$ is supported over the zero cubics and $H\Lambda$ is numerically zero.

For a holomorphic one-form $a$ define the nonnegative Hermitian quadratic form
$$
                   I_j(a)=\int H P_j\,\mathrm i\,a\wedge\bar a .
$$
It is strictly positive for a nonzero $a$ by generic finiteness of both maps defining $H$ and $P_j$. Set $A=I_1(\alpha_1)>0$ and $B=I_1(\alpha_2-\alpha_3)$. The two vectors in these expressions are orthogonal for $I_1$ under the transposition fixing 1. From $2(\alpha_1-\alpha_2)=3\alpha_1-(\alpha_2-\alpha_3)$ and the permutation symmetry we get
$$
  I_1(\gamma_{12})=I_2(\gamma_{12})=(9A+B)/4,\qquad I_3(\gamma_{12})=B .
$$
Consequently (4) gives the strict inequality
$$
       \boxed{\quad
           \int H D_{12}\,\mathrm i\,\gamma_{12}\wedge\bar\gamma_{12}
                =\frac{2I_1(\gamma_{12})+2I_2(\gamma_{12})-I_3(\gamma_{12})}{3}
                =3A>0 .\quad}                                        \tag{5}
$$

Each component of $D_{12}$ above a general discriminant surface is fixed by the transposition $(12)$, so $e_{12}$ is constant on it. All other components project to curves or points. Equation (5) therefore forces a component above a curve with a fiber mapping nonconstantly to $E$. This finishes the proof. Omitting the exceptional components of the coincidence divisor in (5) would not be justified by generic reducedness alone.

## A curve where smoothness actually fails

Take $\rho^6=-1$ and $k=5/7$. In spatial order $(u,v,x,y,w)$ use
$$
       (t,1,\rho,0,\lambda t),\qquad Z=q t^3,\qquad
             1+\lambda^6+kq+q^2=0,\quad q\ne0 .
$$
This is a curve of weighted lines by direct substitution and belongs to the [selected component](cyclic-prym-delta.md#no-extra-component-of-the-line-scheme). Mark $t=0$. In the chart $v=1,u=t$ the affine linear functions $x,y,w$ and the four coefficients of $Z$ are the ten line coordinates. The differential of coefficient two of $Z^2+LZ+M$ is zero. In fact the $x$ partial on the line is constant, the $w$ partial a multiple of $t^5$, and both the $y$ and $Z$ partials are divisible by $t^3$. Thus even before adding the two mark equations the line Jacobian has rank at most six. The marked double-root incidence is bad along this curve. Its transverse exceptional curves must be examined separately.

## Verification and remaining test

The [two finite checks](cyclic-prym-delta.md#replay) certify the inputs on discriminant surfaces and zero cubics. The cover, resolution and intersection arguments here require review. One way to locate the remaining bad curves is to cut the image of the bad locus by a Plücker hyperplane. The projective closure must include limits of any putative bad curve, with care at $Z=0$. A second option is to find a bad curve and check the elliptic quotient of its transverse exceptional curves, then whether the quotient comes from a global map. The local model (2) explains why an ordinary family of triple roots does not by itself suffice.
