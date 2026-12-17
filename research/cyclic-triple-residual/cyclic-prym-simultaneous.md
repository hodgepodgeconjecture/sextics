# Four elliptic coordinates and three tests on surfaces

**Construction for review on the fixed complex fourfold.** Put several of the [elliptic frames](cyclic-prym-frame-product.md) over the **same point** of $X$. There are 120 underlying weighted lines. Any four distinct elliptic coordinates give a generically finite map to a fourth power of the fixed elliptic curve. We compute the relative degrees, including the bad cubics. On using all linear combinations of these coordinates in the construction below, there are just **three surface period tests**, (3)–(4). Passing any one suffices for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). We do not know if any passes.

In particular, two different marks can be used to move the surface while a third line supplies the protected form. The computation (8) finds a nonzero leading product in this construction and the term preventing a direct contraction from being closed. The [replay](cyclic_prym_simultaneous.py) checks the degrees and local calculations. Prepared with OpenAI Codex assistance.

## Simultaneous coordinates

Choose an ordering of the 120 unframed lines and one frame on each at the generic point of $X$. Use a smooth projective model $Y$ of the splitting field, resolving the maps to all the [evaluation graphs](cyclic-prym-frame-mark.md). Write $f:Y\to X$ for the common point and
$$
                   r_i:Y\to B,\qquad g_i:Y\to E
$$
for the $i$-th frame and elliptic mark. On the normalized cubic $E$ use a nonzero invariant differential $\eta$. Write
$$
 \eta_i=g_i^*\eta,\quad \Omega_i=r_i^*\Omega,\qquad
 \Omega=(v_0x_1+v_1x_0)\sigma,\qquad
 \gamma=[T(2T^3+L)vx]_X .
$$
By the compact frame identity, **on this one fourfold** we have
$$
           f^*\gamma=c\,\Omega_i\wedge\bar\eta_i
                  \quad\text{for every } i,\qquad c\ne0 .             \tag{1}
$$
In particular the equality holds in compact cohomology, including over indeterminacies. Changes of frame at a fixed line multiply $\eta_i$ by a sixth root of unity. They multiply $\Omega_i$ by the same factor by (1) and injectivity from the product $B\times E$.

The permutation and differential phases include the full group $\mu_6^{120}\rtimes S_{120}$. Indeed, over a general point of $T=0$, evaluation on the unframed incidence is étale by the [root calculation](cyclic-prym-root-lines.md). The roots on each line are distinct and the frame torsors are étale too. Choose at this point the same reference root $(S,R_1,U)=(1,-1,0)$ on each copy of $E$. The frames with this choice form the degree-six torsors of that calculation, with the full simultaneous group by its monodromy result. On writing $t=T$ in the chart $v=1$, the first derivative of the elliptic parameter is proportional to $1/a_i$ by the formula below. Thus these torsors act faithfully on the differential phases. Monodromy along the open of $T=0$ is a subgroup of monodromy on the ambient étale open, proving the assertion. We do not need the full group on the translations of the frames.

### Rank at the common root

Use the [root normalization](cyclic-prym-root-lines.md#normalization-at-the-mark) on the cone $M(b)=0$. For each line take
$$
    Z(b+z d_i)=z+C_i z^3,\qquad
          a_i^6=(8748 C_i)^{-1},\qquad
    G_i=\frac{P(d_i)}{3C_i}-P(b),\qquad P=vx .
$$
Use $b_v=1$ for the local section. Let $s_i$ be an analytic primitive of $\eta_i$ zero at the reference root, scaled by the same constant for each $i$. In coordinates consisting of $t$ and three spatial coordinates on $X$,
$$
                    s_i=t/a_i+O(t^4).                              \tag{2}
$$
Indeed in frame coordinates the marked point has $S=a_i,R_1=-a_i$ at $t=0$, and $U=t/9^{1/3}$. The uniformizer $U/S$ has nonzero derivative there. The spatial lifts and frames depend on $t^3$, and the elliptic primitive in that uniformizer is linear to order three by the order-three rotation.

Here is an étale witness in characteristic 13. Take $b=(1,1,4,11,4)$, in spatial order $u,v,x,y,w$. The six equations on each line are the evaluations of $F$ with spatial coordinates $b+z d_i$ and $T^3=z+C_i z^3$ at $z=1,\ldots,6$, minus the value at zero. Together with $M(b)=0$ they give the whole degree-six identity.

| $i$ | $d_i$ | $C_i$ | determinant in $(d_i,C_i)$ |
|---:|---|---:|---:|
| 1 | $(2,1,4,9,4)$ | 2 | 4 |
| 2 | $(5,4,1,6,1)$ | 1 | 10 |
| 3 | $(1,12,2,10,1)$ | 12 | 1 |
| 4 | $(1,9,3,3,9)$ | 3 | 11 |

The five rows $dM_b,dv,d\log(a_i/a_1)$ for $i=2,3,4$ have determinant **11**. For the last three rows use $-d\log C_i/6$ for $d\log a_i$, differentiating the six difference equations in the ambient $b$. Adding multiples of $dM_b$ has no effect. The replay uses coefficient rows and converts the determinants using the evaluation matrix.

Since $M_w=3$ at the point and the other minors are units, we can lift fixing $b_u,b_x,b_y$ and then vary these three freely. Also $L(b)$ and the $C_i$ are units. The nonvanishing therefore holds on the ordered branches over the generic point of the spatial sextic in characteristic zero. By (2) the leading coefficient of $\bigwedge_{i=1}^4\eta_i$ at order three in $t$ is nonzero. This proves the assertion about any four by permutation. In particular each pair of distinct coordinates gives a dominant map to $E^2$.

## A construction on a surface over two elliptic parameters

Use the holomorphic top forms $H_{ik}=\Omega_i\wedge\eta_k$. Test in $H^2(Y,\omega_Y)$ the following three products, or their negatives:
$$
 \boxed{\quad
      D_{ik;jl}=H_{ik}\wedge\bar\eta_j\wedge\bar\eta_l,\qquad
      (i,k;j,l)=(1,3;2,3),\ (1,1;2,3),\ (1,4;2,3).
      \quad}                                                        \tag{3}
$$
Any nonzero product suffices. Indeed by duality there is a holomorphic two-form $\theta$ on $Y$ with
$$
         \int_Y\Omega_i\wedge\eta_k\wedge\bar\eta_j
                         \wedge\bar\eta_l\wedge\bar\theta\ne0 .
$$
We can polarize the two indices $k,l$ to use $\alpha\wedge\bar\alpha$ instead of $\eta_k\wedge\bar\eta_l$, with $\alpha$ pulled back by a map $g:Y\to E$. To see this use $g_k,g_l,g_k+g_l,g_k+\omega g_l$, where $\omega$ is a nonreal cube root acting on the invariant differential. Their classes span the required two diagonal and two cross products. Integrating along $g$ now gives a nonzero pairing of $\Omega_i$ with $\eta_j\wedge\theta$ on a smooth general fiber component. Here $\alpha\wedge\bar\alpha$ represents a nonzero multiple of the point class from the base. That component maps dominantly and generically finitely to $B$ by $r_i$, since $\Omega_i$ restricts nontrivially. The [wedge criterion](cyclic-prym-wedge.md) applies.

Conversely these three tests exhaust precisely this construction with $\theta$ from $Y$, all $i$, and arbitrary elliptic sums of the $g_j$ for the one-form and for cutting out the smooth fiber, using the sum of pairings over the whole fiber. Expand the sums. A repeated index $j=l$ is zero, and $j=i$ or $l=i$ gives zero by (1), since $f^*\gamma$ annihilates every $\bar\eta_l$. Permute the remaining indices and interchange $j,l$ up to sign. This gives (3). Equivalently all three may be tested on a model of the compositum of just the indicated three or four framed sheets, since further pullback is injective. The first product uses the fiber of $g_3$ directly. For this product one can even take two-forms intrinsic to the general fiber if the whole cohomology class $\Omega_1\wedge\bar\eta_2$ is tested by restriction. Indeed the restriction is invariant under monodromy, the invariant pairing in complementary degrees on the smooth fiber is perfect by polarization and hard Lefschetz, and invariant cycles lift from $Y$.

### The period version

Fix one row of (3) and take the smooth generic surface $S$ of $(g_j,g_l)$ over $K=\mathbb C(E^2)$, keeping all components. Define
$$
     w=\left[\frac{H_{ik}}{\eta_j\wedge\eta_l}\right]\in H^2_{\rm dR}(S/K).
$$
Take the two commuting derivatives $\nabla_1,\nabla_2$ of the Gauss–Manin connection dual to the invariant coordinates. With $n=\dim_K H^2_{\rm dR}(S/K)$ the test is
$$
 \boxed{\quad
   D_{ik;jl}\ne0\quad\Longleftrightarrow\quad
      w\notin\operatorname{span}_K
      \{\nabla_1^a\nabla_2^b w:1\le a+b\le n\}.
       \quad}                                                       \tag{4}
$$
Indeed for each global holomorphic two-form $\theta$ the period of $w$ against $\bar\theta$ is constant. The pushforward of $H_{ik}\wedge\bar\theta$ to the compact base is a closed current of type $(2,0)$, hence a holomorphic top form. It is therefore a constant times the product of invariant differentials, with coefficient the period on the smooth open. Thus a nonzero pairing gives an invariant functional killing all the positive derivatives.

In reverse, the positive derivative spaces stabilize by order $n$, since equality at consecutive steps gives stability under both derivatives. If $w$ survives, the quotient generated by its image is a trivial connection of rank one. On shrinking the smooth base open we get a functional on the subsystem generated by $w$. It extends to an invariant functional on all the cohomology by semisimplicity. Use the surface pairing and global invariant cycles to represent it by a class on $Y$. Only the $(0,2)$ part pairs with the relative two-form, giving the required $\bar\theta$ as above. These are the same semisimplicity and invariant cycle theorems as in the [one-variable period test](cyclic-prym-mark-fiber.md#the-fixed-input-and-its-minimal-operator), applied over a smooth base of dimension two. One can use a resolution of the total space and the smooth proper family on a nonempty open throughout.

## Degrees of the moving marks

On a general fiber curve of $r_i$, using all components, one has
$$
   \boxed{\quad
     \frac{\deg g_j}{\deg g_i}=\frac{863}{119}\quad(j\ne i).
        \quad}                                                      \tag{5}
$$
The denominator on the left equals the degree of $Y\to B\times E$ by the $i$-th frame. This also gives the ratio of squared top-form norms $\|H_{ij}\|^2/\|H_{ii}\|^2$, by integrating first on the curve. Thus the map $(r_i,g_j)$ is dominant even with the mark taken from a different frame.

Here are intersection details. Use the unframed [threefold of lines](cyclic-prym-delta.md), denoted $\mathcal M$, with tautological two-plane $\mathcal U$ and Plücker class $H$. Write $h$ for the point hyperplane class, including on the [unframed universal cubic](cyclic-prym-frame-mark.md#the-compact-evaluation) $\mathcal U_X$ with evaluation $e_0$ to $X$. On each marked line the quotient function
$$
        z=\frac{108\,(\det\operatorname{Hess} Z(q)/36)^3}
                      {\Delta\, T^6}
          =\frac{-4S^3R_1^3}{(S^3+R_1^3)^2}                         \tag{6}
$$
has degree 18 on $E$, as is also seen from its three poles of order six. This uses the [binary cubic formula](cyclic-prym-frame-mark.md#formulas-without-solving-for-the-frame). On $\mathcal U_X$ its pole cycle is $\operatorname{div}\Delta+6\operatorname{div}T$ in codimension one. Over the general line at a zero of $T$ the Hessian determinant is nonzero. At a general point above a discriminant surface the cubic has a double and a simple root, so this determinant is nonzero at the general mark there too. More special lines contribute no divisors, by the [discriminant calculation](cyclic-prym-delta.md) and the fiber dimension one. These orders can equivalently be taken on the normalization and pushed down.

We have
$$
         (e_0)_*[\operatorname{div}\Delta]=4464h,\qquad
         (e_0)_*[\operatorname{div}T]=120h
$$
as divisor classes. For the first, integrate against $h^3$. Forgetting $T$ has degree three over $\mathbb P(\mathcal U)$, and $\Delta$ has class $6H$. The result before dividing by $\int_X h^4=6$ is
$$
        3\int_{\mathcal M}6H(H^2-c_2(\mathcal U))=3\cdot8928 .
$$
For an independent computation let $u,v$ be the Chern roots of $\mathcal U^\vee$ over $\operatorname{Gr}(2,5)$. Compactify the cubic coefficients by projective lines in $\mathcal O\oplus\operatorname{Sym}^3\mathcal U^\vee$ and write $h'$ for the dual tautological class there. The seven equations give the top Chern class
$$
                       \prod_{a=0}^6(2h'+a u+(6-a)v)
$$
by the expected dimension and absence of points at infinity. Pushing to the Grassmannian gives $240(u^3+v^3)+1488(u^2v+uv^2)$ by the projective bundle formula. Multiply by $6(u+v)(u^2+uv+v^2)$ and integrate by extracting $[u^4 v^3]$ after multiplication by $u-v$, by the Schur formula. This gives 8928. The second pushforward follows from the generic degree 120, and the divisor classes on $X$ are determined by degree by Lefschetz.

A general framed elliptic curve on $X$ avoids any prescribed codimension-two closed set. Indeed evaluation is étale along the whole curve over a general frame, by the nowhere vanishing volume on that fiber in the [product calculation](cyclic-prym-frame-product.md#a-normalized-frame). Thus the inverse image of the closed set there cannot dominate $B$. We may in particular avoid the images of the base locus in (6) and where the proper generically finite evaluations are not finite. There is also a direct way to read the degrees on the splitting cover. If $N=\deg f$, then
$$
                f_*\sum_j g_j^*[\mathrm{pt}]
                          =\frac{N}{18}(4464+6\cdot120)h .
$$
In fact $18[\mathrm{pt}]$ is the pole divisor class in (6), and each map $Y\to\mathcal U_X$ forgetting a specified frame has degree $N/120$. Away from the exceptional images this is an equality of pole cycles before taking classes. The sum of the pole cycles upstairs is invariant, hence equals the pullback of its averaged pushforward on the finite locus, by the ramification index formula for divisors. On the general curve of $r_i$ it follows that $\sum_j\deg g_j/\deg g_i=3(4464+720)/18=864$, using degree three on $X$. The 119 other degrees are the same by symmetry. In detail one may permute labels fixing $i$, with a possible frame change of that label inducing an automorphism of $B$, which preserves the general degree. This gives (5).

## A correction to find on the three-line cover

Use $(i,j,l)=(1,2,3)$ and the slice $g_3$ constant. On the field let $w_2$ differentiate along the second framed curve with respect to $s_2$, keeping its frame fixed. Try the two-form
$$
             \theta_0=\left.\iota_{w_2}\Omega_1\right|_{s_3=s}.
$$
Both differentials and the contraction are algebraic, with the local primitive used to write the slice near zero. On the cone over the spatial sextic use the field $D b=d_2-d_1$, with $\mu$ the contraction of the residue four-form by Euler as in the [difference calculation](cyclic-prym-root-pair.md#divergence-at-the-root). With a fixed normalization of $\Omega$ the leading terms on the chart $b_v=1$ are
$$
   \begin{aligned}
         \theta_0&=3s^2 a_3^2(a_2/a_1)G_1\,\iota_D\mu+O(s^5),\\
         \frac{ds_2\wedge\theta_0}{\Omega_1|_{s_3=s}}
                  &=3s^3 a_3^3 D\log(a_3/a_2)+O(s^6).
   \end{aligned}                                                     \tag{7}
$$
Indeed take $t$ and the three independent spatial coordinates of the rank calculation. Normalize each line tangent $W_i$ by $W_i t=1$. Since $t^3=(z+C_i z^3)/(1+z d_{iv})^3$, its spatial part begins at order two with $3t^2$ times the projection of $d_i-d_{iv} b$ to those coordinates. Also $w_2=(a_2+O(t^3))W_2$. By the [root volume formula](cyclic-prym-root-lines.md#recovering-the-selected-frame-and-the-volume), $\Omega_1$ is the contraction of $dt\wedge\mu$ by $W_1$ times $G_1/a_1+O(t^3)$, using the spatial chart to extend $\mu$. Substitute $t=s a_3+O(s^4)$ from (2) and take the difference of the two spatial tangents. The Euler part disappears in $\iota_D\mu$. This gives the first formula, and $ds_2=s\,d(a_3/a_2)+O(s^4)$ on the slice gives the second.

The factor of $\iota_D\mu$ apart from $3s^2$ has weight four. Thus by the cone divergence formula the leading exterior derivative is $3s^2\mu$ times
$$
      a_3^2(a_2/a_1)\big(DG_1+G_1 D\log(a_3^2 a_2/a_1)\big).
$$
At the same lifted seed the following values are reduced modulo 13:
$$
   \begin{aligned}
    (D\log a_1,D\log a_2,D\log a_3,DG_1,G_1)&=(8,8,11,1,1),\\
      3D\log(a_3/a_2)&=9,\\
      DG_1+G_1 D\log(a_3^2a_2/a_1)&=10 .
   \end{aligned}                                                     \tag{8}
$$
The motion is nonzero but $\theta_0$ is not closed. To keep the same product one could seek a rational one-form $\lambda$ on the slice with $d\theta_0=ds_2\wedge d\lambda$ and use $\theta_0+ds_2\wedge\lambda$. This would still require a trace or pairing test. In particular nonzero pointwise motion alone does not decide (3).

## Replay

Use the dependencies of the [root calculation](cyclic-prym-root-lines.md#replay). From the repository root run

~~~sh
d=research/cyclic-triple-residual
for t in root_lines frame_product frame_mark simultaneous; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

For the prior geometric inputs also see the [discriminant replay](cyclic-prym-delta.md#replay). The calculations concern the specified prime, the Chern number and the index choices. The geometric arguments, lifting, cohomology and use of the group require review. No Picard–Fuchs rank in (4) is asserted.
