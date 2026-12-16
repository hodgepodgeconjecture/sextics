# A product from the fixed cubic and the role of mixed poles

**Result for review.** The [fixed cubic frame](fixed-cubic-frame.md) gives a second elliptic product test at the [protected member](../../data/cyclic-triple-residual/instance.rec). The threefold form in the new test is the frame volume times the **middle coefficient of the binary quadratic $vx$**. Both factors of this three-form are explicit in (1)–(2). The product problem still allows poles mixing the threefold and the elliptic curve.

The [three spatial currents](fixed-cubic-frame.md#an-explicit-source-for-ordinary-three-variable-divergence) for the original degree-six numerator have no solution, even with arbitrary rational poles on the frame threefold. This follows from the compact trace of the quadratic, the [fixed-member rank argument](cyclic-prym-single.md#the-projected-rank) and character averaging. It leaves the new field test and the protected certificate open.

This builds on the isotrivial elliptic interpretation credited to `benediamond`, the companion incidence seed of `rbajaj5` and the fixed-frame and transport calculations [credited here](fixed-cubic-frame.md#next-construction-obligation). The argument and [replay](cyclic_prym_frame_product.py) were prepared with OpenAI Codex assistance.

## A normalized frame

In the coordinates $\mathbf x=(u,v,x,y,w)$ put
$$
 L=k(u^3+uyw+vxy),\qquad M=\sum_{i=1}^5 x_i^6+k(u^3vxy+u^2xyw^2+uvy^3w),\qquad k=5/7 .
$$
Thus $X$ is the sextic $F=T^6+T^3 L+M=0$. Use a frame $h(t)=h_0+t h_1$ of five linear forms with $h_0,h_1$ independent, and set
$$
                 Z=9(1+t^3),\qquad Z^2+Z L(h)+M(h)=0 .
$$
Take the seven coefficient equations in the ten frame entries. Use a smooth projective model $B$ of the three-dimensional component through the seed below. On an étale chart with coordinates $b_1,b_2,b_3$, write $h_{b_j}=\partial_{b_j}h$ and define
$$
 C=2Z+L(h),\qquad
 D=\det[h,h_t,h_{b_1},h_{b_2},h_{b_3}],\qquad
 \tau=D/C,\qquad \sigma=\tau\,db_1\wedge db_2\wedge db_3 .            \tag{1}
$$
Work where $C$ is cubic with simple roots disjoint from those of $Z$. At a zero of $C$, the five columns of this determinant are annihilated by the nonzero vector of spatial partials of $F$, evaluated at $T^3=Z$. Indeed the three parameter derivatives are annihilated identically, and the first two columns pair to $-3Z C,-Z'C$ respectively. The spatial gradient is nonzero here since $F_T=0$ and $X$ is smooth. The degree of $D$ is at most three by subtracting $t h_t$ from $h$, so $\tau$ is independent of $t$.

On $E\colon U^3=1+t^3$ put $\eta=dt/U^2$. Evaluation on the fixed elliptic product is
$$
           e\colon B\times E\dashrightarrow X,\qquad
                (h,t,U)\longmapsto (h(t),T=9^{1/3}U).
$$
It is a morphism on a dense open of $B$ times **all** of $E$. The simple-pole volume on $X$ pulls back by the residue formula to a nonzero constant times $\sigma\wedge\eta$, since $F_T=3T^2 C$. This also proves dominance and generic finiteness by the seed below. The form $\sigma$ extends holomorphically by resolving evaluation and pushing the pullback of the volume to the smooth product.

Define the second threefold form by
$$
 \boxed{\qquad
       \Omega=([t] (vx)(h(t)))\sigma=(v_0x_1+v_1x_0)\sigma .
       \qquad}                                                       \tag{2}
$$
Here $v_i,x_i$ denote entries of $h_i$ in the indicated coordinates. This form is nonzero by the same seed, and is holomorphic by the compact trace below.

### A seed on the fixed member

Modulo 13 take
$$
 h_0=(12,1,8,3,10),\qquad h_1=(7,2,11,12,10).
$$
This is the [previous seed](fixed-cubic-frame.md#exact-checks-and-what-they-establish) under the linear substitution $(S,R)=(1+2t,3-t)$ in its binary variables. Order the entries $u_0,u_1,v_0,v_1,\ldots,w_0,w_1$ and the equations by ascending power of $t$ without clearing 7. The first seven columns have minor 11. Taking $b_1,b_2,b_3$ to be the remaining entries gives
$$
 C=6t^3+4t^2+6t,\qquad D=4C,\qquad [t] (vx)(h(t))=1 .
$$
The cubic is separable and coprime to $Z$. Fix lifts of the free entries and lift the dependent ones by the nonsingular system. This gives an algebraic characteristic-zero point since the lifted solution with free entries fixed is isolated. The conditions are open and the free entries are étale coordinates there.

## The field test

The [quadratic multiplier test](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates) asks for exactness of $(vx/T^2)\Omega_X$ on the function field. This is preserved and reflected by the generically finite evaluation, by ordinary trace. Its pullback is proportional to
$$
           \sigma\wedge (vx)(h(t))\frac{dt}{U^4}.
$$
On $E$ one has $d(t/U)=dt/U^4$ and $d(-1/U)=t^2dt/U^4$. The spatial coefficients times $\sigma$ are closed by dimension, so these two terms are absolutely exact. For $\lambda^3=-4$, put
$$
        X_E=\frac{\lambda}{U-t},\qquad Y_E=\sqrt{-3}\,\frac{U+t}{U-t} .
$$
This is a birational change to $Y_E^2=1+X_E^3$ since it recovers $U-t,U+t$. The identities
$$
  \frac{dX_E}{Y_E}=\frac{\lambda}{\sqrt{-3}}\eta,\qquad
 \frac{\sqrt{-3}}{\lambda^2}\frac{X_E\,dX_E}{Y_E}+\frac{t\,dt}{U^4}
          =d(t+U+t^2/U)
$$
show that the new test is precisely
$$
             \boxed{\quad \Omega\wedge X_E\,dX_E/Y_E
                \text{ is exact on the field of } B\times E .\quad}  \tag{3}
$$
This proves equivalence by direct calculation on the fixed member. The [simple moving pole construction](cyclic-prym-elliptic-poles.md) and the [surface pencil criterion](cyclic-prym-area.md) apply with this $\Omega$ and no auxiliary pencil parameter.

## Compact trace of the same quadratic

Let $A$ denote the correspondence from $B\times E$ to $X$ given by the graph closure of evaluation, and $A^t$ its transpose. On the open product where evaluation is defined, $A^t$ is ordinary pullback. On compact models it is computed by pullback and pushforward along a resolved graph. Use a primitive cube root $\omega$. The rotation $U\mapsto\omega U$ corresponds to $T\mapsto\omega T$ by the graph itself. Consequently for the class
$$
                   \gamma=[T(2T^3+L)vx]_X\in V^{3,1}
$$
one has
$$
              A^t\gamma\in H^{3,0}(B)\otimes H^{0,1}(E).
$$
Indeed the numerator with the volume has eigenvalue $\omega^2$, which on $E$ occurs only on $H^{0,1}$. The class is of type $(3,1)$ by the [box calculation](cyclic-prym-dual.md). We claim that pairing the elliptic factor with $\eta$ gives a nonzero constant times (2) **as a form**.

Use the [double-pole Čech trace](cyclic-prym-fano.md#the-trace-of-one-conjugate-symbol). Take the coordinate normal lifts in $T$ off $F_T=0$ and in a spatial coordinate $x_i$ with $F_i\ne0$ near each point of $F_T=0$ on the elliptic fiber. For the latter let
$$
       Q_i=\det[h,e_i,h_{b_1},h_{b_2},h_{b_3}]
$$
with $e_i$ the coordinate vector. The two contractions with the projective volume leave $Q_i$ up to common sign, after wedging with $\eta$ and removing the base volume. Thus the Serre trace on the elliptic curve sums the residues at $F_T=0$ of
$$
        \frac{T(2T^3+L)(vx)(h)Q_i}{F_T F_i}\,\eta
           =\frac{(vx)(h)Q_i}{3T F_i}\,\frac{dt}{U^2}.
$$
At $C=0$ this is regular. At each zero $t_0$ of $Z$, the covector $(Q_i)$ annihilates $h,h_{b_1},h_{b_2},h_{b_3}$ and evaluates to $D$ on $h_t$. The spatial gradient annihilates the same columns and evaluates to $-Z'C$ on $h_t$. Since $D\ne0$ there, $Q_i/F_i=-\tau/Z'$ for every allowed $i$. Using $3U^2dU=Z' dt/9$, the sum is a fixed nonzero factor times
$$
  \tau\sum_{Z(t_0)=0}\frac{(vx)(h(t_0))}{Z'(t_0)^2}
                  =-\frac{\tau}{3\cdot9^2}[t] (vx)(h(t)).
$$
There are no further zeros of $F_T$ at infinity in homogeneous coordinates. The trace is the restriction of the compact pushforward along $B\times E\to B$, hence holomorphic on $B$. This proves the claim and the holomorphic extension of (2).

## Why an entire spatial current cannot suffice

Use the rational sector projector $\pi_V$ of the [fixed proof](cyclic-prym-fixed.md) and consider
$$
                      P=\pi_V A A^t\pi_V .
$$
It has **full rank 67 on $V^{3,1}$**. First it has nonzero rank there, since the pairing of $P\gamma$ with $\bar\gamma$ is the pairing of $A^t\gamma$ with its conjugate and this is nonzero by the compact trace. Here the $V$ projector is self-adjoint and the graph is real on Betti cohomology. The product pairing is nonzero by positivity on top forms and the elliptic pairing.

For the full rank, the [projected-rank argument](cyclic-prym-single.md#the-projected-rank) applies also with this rational self-correspondence image included among the constructed subspaces. To make the use explicit, take the component and graph over a number field and include this image, its group and Galois conjugates and the same finite sums and intersections. The maps of comparison still commute with the graph pullbacks, pushforwards and projectors. The image is stable under the diagonal group since the two signs are scalar characters there and the graph intertwines the $T$ action. For any such stable subspace of $V$ the span of its finite Galois orbit has ordered first Hodge dimensions $(0,0)$ or $(41,26)$ by the same split and inert tests, which use only the ambient $V$ and the stability of that span. For a stable subspace of minimal positive total dimension on $(3,1)$ each conjugate either contributes zero or its full ordered pair when added to previous conjugates, by minimality applied to the intersection. Since the conjugates preserve the ordered pair and $41,26$ are coprime, its total is 67. This proves the assertion for $P$.

Now let $0\ne\alpha\in V^{3,1}$ have $T$ eigenvalue $\omega$. Then
$$
                 A^t\alpha=\delta\otimes[\eta],\qquad
                       \delta\in H^{2,1}(B).
$$
The class $\delta$ cannot vanish on any dense open of $B$. If it did, it would be a sum of Gysin images from $H^{1,0}(S)$ for smooth projective resolutions of boundary surfaces $S$, by the compact support weight sequence and strictness. Applying $\pi_V A$ would express $P\alpha$ as an image from products $S\times E$ of forms in $H^{1,0}(S)\otimes H^{1,0}(E)$. Every such image is zero. Indeed the [elliptic character averaging](cyclic-prym-cm.md#a-product-obstruction-without-varying-k) works with any smooth projective surface $S$ in place of the curve there. Precompose with the algebraic projector to $H^1(E)$, so only the displayed part of $H^{2,0}(S\times E)$ remains. Each of the two rational averages against the order-three rotation of $T$ takes the holomorphic image into just one sign. Each average is a rational algebraic correspondence of bidegree $(1,1)$ from the threefold, so its projected rank must be zero or 67 by the [single-support theorem](cyclic-prym-single.md). A single sign has dimension at most 41. This would give $P\alpha=0$, a contradiction.

### The earlier protected source

Take $\alpha=[u^3x^3]_X$ and use the deformation $F-\epsilon u^3 x^3$ to compute it by differentiation of the simple-pole volume. This class is nonzero by the fixed box basis, has the required eigenvalue and belongs to $V$. The [earlier frame current](fixed-cubic-frame.md#an-explicit-source-for-ordinary-three-variable-divergence) represents a nonzero constant times $\delta$ on the spatial open. Here is the identification.

Normalize the line as in the earlier calculation, using $v=1$, $y=q$ and the endpoint at $q=0$ with $(u,x,w)=(K,\xi,L_0)$ and $T^3=z$. The $2\times2$ matrix $R$ of the $v,y$ rows of the fixed frame has determinant $p_0\ne0$. In these coordinates
$$
 z^2+kK^3z+K^6+1+\xi^6+L_0^6-\epsilon K^3\xi^3=0,\qquad
 \xi_z=-(2z+kK^3)J_\epsilon,\qquad
 J_\epsilon=(6\xi^5-3\epsilon K^3\xi^2)^{-1}.
$$
Use the endpoint coordinates $K,L_0,z$ on the spatial threefold, which are étale on the [normalized chart](fixed-cubic-frame.md). At the displayed seed the endpoint is $(K,\xi,L_0,z)=(1,4,2,1)$ and the Jacobian of $(K,L_0,z)$ in $(b_1,b_2,b_3)$ is 12 modulo 13. The earlier and present fixed cubics differ by a constant linear change of frame since both have distinct roots. They give the same component by [frame connectivity](frame-cover-connectivity.md) and the explicit seed change above.

In the simple-pole volume formula at $q=0$, the factor $\xi_z$ cancels $2z+kK^3$ in $F_T$, so the pullback on the product is a constant times
$$
          J_\epsilon\,dK\wedge dL_0\wedge dz\wedge dq/T_{\rm norm}^2 .
$$
The computation at one point determines the full fiber differential since it is holomorphic on the elliptic fiber. With the relative elliptic differential in a fixed frame one has $dq/T_{\rm norm}^2=p_0\,dt/T^2$ by fractional linear substitution. If $r^6$ is the discriminant of the normalized cubic, $p_0$ equals a fixed nonzero constant divided by $r$ by discriminant covariance. Thus the spatial coefficient is precisely the [transported density](fixed-cubic-frame.md#the-source-density-is-not-the-bare-residue-form) up to constant.

Shrink to a smooth spatial open where the frame equations for this deformation are étale over the free coordinates and $\epsilon$, and retain the **whole** fixed elliptic curve. Gauss–Manin differentiation commutes with evaluation pullback there. Equivalently take the lift of $\partial_\epsilon$ at fixed spatial parameters in the étale chart, keeping the elliptic factor unchanged. Changing the lift adds an exact form by Cartan's formula. Differentiating at zero therefore gives the earlier three-form $\beta$ times $\eta$ in cohomology up to a fixed nonzero scalar, including the explicit derivative of $J_\epsilon$. The class on this product is the restriction of $A^t\alpha$. Since $[\eta]\ne0$, exactness of $\beta$ on a spatial open contradicts the preceding result by Künneth. This rules out even arbitrary rational spatial currents, with no pole-degree bound.

### Cubic multipliers

For any nonzero constant combination $G$ of the eight [cubic multipliers](cyclic-prym-dual.md), the analogous test for the product is the exactness of
$$
                \big(G(h_0)+G(h_1)\big)\sigma\wedge\eta .
$$
Indeed $(G/T^3)\Omega_X$ pulls back up to constant to $G(h(t))\sigma\wedge dt/U^5$. The identities
$$
  d(t/U^2)=(1-t^3)dt/U^5,\qquad d(-1/(2U^2))=t^2dt/U^5,
        \qquad d(t^2/(2U^2))=t\,dt/U^5
$$
and $(1+t^3)dt/U^5=\eta$ give the formula. The spatial factor by itself cannot be exact. In fact the associated double-pole class belongs to the sign of $\alpha$ above. The multiplier calculation holds over a spatial open times the elliptic curve with the three zeros of $U$ removed. Its nonzero elliptic class stays nonzero there, so the same Künneth argument applies. This is another place where mixed poles remain essential.

## Replay

Use Python 3.10 or later with SymPy.
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_frame_product.py
~~~
Expect the elliptic identities, the minor 11 and scalar 4 modulo 13, the middle coefficient 1, endpoint Jacobian 12 and the endpoint identities. For the independent rank calculations use the [single-support replay](cyclic-prym-single.md#reproduction). The geometric steps require mathematical review. No successful mixed pole or Lean proof is supplied.
