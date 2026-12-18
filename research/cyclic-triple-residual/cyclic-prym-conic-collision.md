# Specializing the full conic period to pairs of lines

**Construction for review over $\mathbb C$ on the fixed sextic.** The two moving [conic marks](cyclic-prym-conic-marks.md) give a period test on a fourfold. Two collisions recover both coefficients of that test. In the absence of an ordinary conic cylinder contributing on $X$, only **two distinct framed lines through a common point with a common mark** are needed in the collision sum. On each such component the two line periods are **equal**, so their sum doubles the individual contribution. This uses the compact trace, including its boundary.

There is also a separate test on just one such component with no extension condition on the two-form and no ordinary conic hypothesis. The [replay](cyclic_prym_conic_collision.py) gives a component with nonzero relative two-form for this construction. A nonzero **invariant period** of that form would give the [protected certificate](../../data/cyclic-triple-residual/instance.rec), hence the [full wave relation](cyclic-prym-wave.md#the-moving-term). It has not been established. Prepared with OpenAI Codex assistance.

## The two coefficients

Use the notation of the [conic correspondence](cyclic-prym-conic-marks.md#a-fourfold-of-conics), writing $+,-$ for its two endpoints. Take the component there, the new one specified below, or any component with the same open conditions and independent elliptic marks. Finite covers are allowed. On a smooth projective model $N$ resolve the maps
$$
       g=(g_+,g_-):N\to E^2,\qquad f_+, f_-:N\to X,\qquad
       E\colon U^3=1+r^3,\qquad \eta=dr/U^2 .
$$
Write $\eta_\pm=g_\pm^*\eta$. Take $\gamma=[T(2T^3+L)vx]_X$ and use the normalization $J^*\gamma=\Psi\otimes[\bar\eta]$ for the cycle of the family in $N\times E\times X$. Thus $\Psi$ is holomorphic of degree three. For any holomorphic two-form $\theta$ on $N$ put
$$
        g_*(\Psi\wedge\bar\theta)
             =A\,\mathrm{pr}_1^*\eta+B\,\mathrm{pr}_2^*\eta
                           \quad\text{in }H^{1,0}(E^2).
$$
Test (9) of the conic note for at least one endpoint is positive precisely if, for some $\theta$, $(A,B)\ne(0,0)$. Indeed pair with the two invariant differentials and the product of their conjugates, using the projection formula.

Let $\tau$ rotate $U$ by $\omega$ of order three, so $\tau^*\eta=\omega\eta$. Use the same letter for rotation of $T$ on $X$. Write
$$
    \Delta_j=\{(e,\tau^j e):e\in E\},\qquad g^*\Delta_j=\sum_D m_{jD}D.
$$
Use the actual Cartier multiplicities and resolve each $D$ for integration. We have
$$
 \boxed{\quad
     (A+\omega^j B)\int_E\eta\wedge\bar\eta
       =\sum_D m_{jD}\int_D
                (\Psi\wedge\bar\eta_+)|_D\wedge\bar\theta|_D .
       \quad}                                                       \tag{1}
$$
This follows by inserting the class of $\Delta_j$ and $\overline{\mathrm{pr}_1^*\eta}$ in the pushforward. In particular any two different $j$ suffice. Terms over points are zero. No smoothness of $g$ over the diagonal is required.

## The only correction needed at an endpoint

We use the following alternative.

* There is a family of **ordinary smooth conics in $X$** over a surface whose cylinder sends $\gamma$ to a nonzero holomorphic two-form. This suffices by [the support theorem](cyclic-prym-single.md), or by [the intersection test](cyclic-prym-intersections.md).
* Otherwise on $N$ we have, in compact cohomology,
$$
             \boxed{\quad \Psi\wedge\bar\eta_i=2 f_i^*\gamma,
                              \qquad i=+,- .\quad}                  \tag{2}
$$
In this second case the scalar of the [full return (6)](cyclic-prym-conic-marks.md#the-full-return-on-the-sextic) is $4\deg f_i$ for a dominant endpoint. By ordinary conic we mean degree two in $\mathbb P^5$, as distinct from the spatial conic whose triple cover defines $J$.

Here are details of the alternative. First, in the second case $\gamma$ pulls back to zero on any smooth projective variety mapping to the swept locus of ordinary lines and conics on $X$. For lines the locus has dimension at most two by the [line calculation](cyclic-line-dimension.md). In fact this holds for all images of dimension at most two by type after resolving and taking a dominating cover of the source if necessary. The closure of each family of conics sweeps at most a threefold. Otherwise cut the parameter space to dimension three, still dominating $X$ by the universal curve. The smooth general conics give, after a generically finite change of base, a rational map from a product with $\mathbb P^1$ dominant on $X$, impossible by the holomorphic four-form. The cut can be made by general very ample sections on a projective closure, meeting the general fiber of evaluation in the open of smooth conics.

For a swept threefold cut to a surface in the same way. After finite extension and resolution of the base use the product of a smooth projective surface with $\mathbb P^1$ and resolve the rational evaluation. On the resulting smooth projective threefold all holomorphic two-forms come from the surface, by birational invariance and the product formula. Thus the pullback of $\gamma$ pairs to zero against **every** conjugate two-form by the cylinder hypothesis and the projection formula. The cycle pushed to the surface times $X$ is the closure of the generic family, since the resolution is integral and maps generically with degree one to this cycle. Duality proves vanishing. This carries over to any map dominating the swept threefold by using a common generically finite cover over the source and injectivity of pullback. A proper subimage again has dimension at most two.

We may replace $N$ by a smooth projective modification mapping to the Hilbert scheme of $E\times X$ via the family. This gives a flat family with integral total space and fibers of dimension one, with cycle degrees two on $E$ and six on $X$. Indeed the smooth generic curve has those degrees, and the two degrees are constant by flatness using the two line bundles. The total space is the closure of its generic fiber by flatness. The family is invariant under simultaneous rotation by closure. This modification preserves the identity to be proved, by pullback and injectivity, since the new $\Psi$ is the pullback of the old one by agreement on the good open.

Intersect with the Cartier condition that the $E$ point equals $g_i$. On the good open this gives twice the section with evaluation $f_i$, by ramification. Its entire action on $\gamma$ is $\Psi\wedge\bar\eta_i$ by the projection formula. Each additional four-dimensional component lies above a divisor in $N$ with general fiber a curve in $X$, since the family has fiber dimension one. Over the geometric generic point of such a divisor any curve in this fiber that is invariant under rotation of $X$ contributes zero by the character of $\gamma$. For an invariant curve one uses invariance of the correspondence after closure. One can first separate geometric components by finite extension of the divisor field, taking closures on a smooth model and pushing down with the degree normalization. The curves need only be invariant as cycles in $X$.

Any other such curve has three distinct translates in the **underlying limit family** in $E\times X$. This holds even if the intersection condition selects just one of them or gives unequal multiplicities. Its degree in $X$ is therefore at most two. Its action is zero by the swept-locus calculation, applied on a resolution of the correspondence component. These are all contributions, proving (2).

## Which collisions contribute

In the second case of the alternative, for each $D$ dominating $\Delta_j$ the term in (1) can be computed by the following rule. Work over a finite extension of the divisor field as necessary and divide integrals by the degree when descending. Retain only the degenerations with both of the following properties.

1. There are two different weighted lines with frames $h_1,h_2$ of spatial linear forms in $r$, normalized by $Z=1+r^3$ on both, satisfying $Z^2+L(h_i)Z+M(h_i)=0$. At the common mark $e=g_+=(c,U)$ we have
$$
          h_1(c)=h_2(c)=P,\qquad f_+=(P,U).
$$
2. Each frame varies dominantly on the threefold $B$ of [normalized frames](cyclic-prym-frame-product.md#a-normalized-frame). There one uses $9Z$, which is the same construction after constant rescaling.

Let $\Omega_i$ be the two frame three-forms pulled back to the resolved divisor, with common normalization such that evaluation on $B\times E$ pulls $\gamma$ back to $\Omega\otimes[\bar\eta]$. Thus up to one nonzero constant they are $[r]\,(vx)(h_i(r))$ times the frame volumes. Then on each retained component
$$
 \boxed{\quad
    \left.\Psi\right|_D=\Omega_1+\Omega_2,\qquad
    \Omega_1\wedge\bar\eta_+ = \Omega_2\wedge\bar\eta_+
                                 = f_+^*\gamma \text{ on }D .
       \quad}                                                       \tag{3}
$$
The second equality is in compact cohomology. In fact (3) itself holds on these components without the cylinder hypothesis. In the second case, all other components give zero integrals in (1).

### Degeneration and degree bookkeeping

Work at a general point of $D$ over a discrete valuation ring transverse to the divisor. Pass to a finite extension if needed. Put
$$
        c=(r_++r_-)/2,\quad \delta=(r_+-r_-)/4,\quad
        \epsilon=\delta^2 ,
$$
where $r_\pm$ are the $r$ coordinates of the marks. Here $c$ has general residue and $\delta$ has positive order. The smooth curve in the conic construction is obtained from $E$ by adjoining the two roots $s,t$ of
$$
                   s+t=r-c,\qquad st=\epsilon .                      \tag{4}
$$
Indeed the cover of the projective line of $r$ is quadratic with branch values $r_\pm$, unique after finite extension. The sections at $s=t=\pm\delta$ are the endpoints. The natural special curve consists of two copies of $E$ meeting at the three points over $c$. This follows by factoring the equation at $\epsilon=0$. At infinity divide $s,t$ by $r$ in (4), giving two disjoint charts there.

Resolve the total surface over the trait, including indeterminacy of evaluation to $X$. The only original singularities at the nodes have local equation $st=\pi^{2m}$ up to a unit for $m=\operatorname{ord}\delta$ and a uniformizer $\pi$. They resolve by successive point blowups with rational exceptional curves. Further point blowups resolve the map. One can take the resolution equivariant for simultaneous rotation by treating orbits together. The central fiber has two strict transforms of $E$ and trees of additional curves over points, with the paths at the three nodes connecting the two main components. The degree of the map to $X$ summed with fiber multiplicities is six, by constancy of the degree of the pulled-back line bundle on this proper flat model. The strict transforms have multiplicity one.

Each main component has a rotation-equivariant map $E\to X$. Its spatial projection factors through $r$, giving degree $d$ on $\mathbb P^1$ and consuming $3d$ in $X$. Here the spatial projection has no base point anywhere on $X$. For $d=0$ the map is constant and its point has $T=0$ by equivariance. For $d=1$ it is a frame. Indeed use the spatial linear forms for the projection. In these coordinates $T$ is a section of the pullback of $\mathcal O(1)$ transforming by $\omega$. It is a constant multiple of $U$ by the three linear coordinates on the plane cubic. The multiple could be zero, giving an ordinary line in $T=0$. Otherwise rescale to make it one.

Over the node with elliptic mark $e$ each nonconstant exceptional component has at least three translates in the total degree count, since the three nodes form a free rotation orbit. If any of these components is nonconstant, the limiting marked evaluation lies on an ordinary line or conic. Indeed the section specializes over this node, and the exceptional set over it is connected. Contracted curves between the section and a nonconstant curve have constant common image. The swept-locus argument and (2) now give zero. Otherwise the two main components and the section share one image point at this node. If any main component is constant or lies in $T=0$ we obtain $f_+^*\gamma=0$ by the character. In particular this treats the possibility of a degree-six map on just one copy of $E$.

The remaining case has two frames and no positive degree left for exceptional curves. The [compact frame identity](cyclic-prym-frame-mark.md#the-compact-evaluation) on a resolution of each frame evaluation gives the last equalities in (3). In using it one may further resolve the maps to the evaluation graphs. If either frame has image of dimension less than three these classes vanish. For the first equality in (3), the cycle on $D\times E\times X$ over the general point of $D$ is the sum of the two evaluation graphs by the same degeneration. This calculates the restriction of $J^*$ by flatness on the Hilbert model. Equivalently take the specialization of the graph cycle along the trait by proper pushforward from the resolved surface. The only components contributing to this cycle are the two main components. Both have multiplicity one. Over a dense smooth open of a cover of $D$ the cycle is therefore exactly the sum. Cup with $\eta$ and integrate over $E$. The resulting holomorphic three-forms agree everywhere by restriction to that open.

### Excluding the repeated general frame

When the two underlying lines are the same and the mark is general, the two frames must agree. The projective reparametrization preserves the three roots of $1+r^3$ and fixes $c$. Only the identity among the six possibilities can do so for general $c$. The scalar is then fixed by equality of the point with $T\ne0$.

In coordinates (4) the spatial map with $T=U$ has the form
$$
                            h=P+sQ+tR .                              \tag{5}
$$
In fact on the parameter line the pullback of $\mathcal O_r(1)$ has degree two. Its three sections, divided by the constant section in the affine $r$ chart, have basis $1,s,t$ by the two simple poles over infinity. With $T=U$ this is precisely the bundle used in the conic construction. For two surviving frames the coefficients are integral along the trait. To see it, at the generic point of the first copy the normalized spatial functions are regular since $T$ is a unit there. In $P+sQ+\epsilon R/s$ this forces all coefficients integral by independence over the residue field of $1,s,1/s$. Use the second copy for $R$. The reductions in (5) are $P+(r-c)Q$ and $P+(r-c)R$.

Write $G=7(Z^2+L Z+M)$ at $Z=1+(c+s+t)^3$, and compare the six positive pure $s$ and $t$ coefficients of $G$ after reducing by $st=\epsilon$. Their six differences vanish for $Q=R$ identically in the parameters. They are therefore a matrix times $Q-R$. At a repeated frame and $\epsilon=0$ this matrix represents
$$
          v\longmapsto s\,G_{\mathbf x}(P+sQ,1+(c+s)^3)\cdot v
$$
in degrees one through six, with the notation $G_{\mathbf x}$ for the spatial gradient. It has rank five for a general frame. Indeed a kernel vector varies the slope with the point fixed and so gives a tangent in the kernel of frame evaluation. The latter is étale on the whole elliptic curve of a general frame by the [volume calculation](cyclic-prym-frame-product.md#a-normalized-frame). For clarity, the seven frame equations give the smooth three-dimensional chart at a general frame by the unit minor there. Thus the matrix remains injective along the trait, forcing $Q=R$ even generically. This contradicts the independence of the three spatial coefficient vectors of a genuine conic. This proves the rule.

## A collision that smooths on the protected member

Take (4)–(5) as the parametrization and impose the thirteen coefficients of $G=0$ in the basis
$$
                         1,s,\ldots,s^6,t,\ldots,t^6 .
$$
This basis remains free at $\epsilon=0$, by reduction modulo the monic leading monomial $st$. At $\epsilon\ne0$ and after adjoining $\delta$, the coordinate $p=(s-\delta)/(s+\delta)$ gives
$$
             r=c+2\delta(1+p^2)/(1-p^2).
$$
Clearing $1-p^2$ in the spatial map gives a quadratic, with binary cubic in $p^2$ for the cube of $T$. Thus we use the same conic construction. This parametrization has only finite choices over the framed conic with labeled branch values, since (4) fixes the coordinate up to interchange. No identification with the component of the earlier witness is needed.

At $c=2,\ \epsilon=0$ take the following data modulo 11 in spatial order $u,v,x,y,w$.
$$
 \begin{array}{c|rrrrr}
 P&1&9&5&8&10\\
 Q&8&1&2&1&6\\
 R&3&3&8&8&7
 \end{array}
$$
The minor omitting $P_u,P_v$ from the fifteen spatial columns in displayed order is **6**. Fix lifts of the two free entries and lift at the given $c,\epsilon$ by this minor. The solution is algebraic by isolation. Varying $P_u,P_v,c,\epsilon$ gives a smooth four-dimensional chart in characteristic zero. One can also use $\delta$ instead of $\epsilon$ by base change. In this chart the two marks vary independently and have the same chosen cube root at $\delta=0$. The data give a regular family of maps there. The two spatial lines have independent columns, $Z$ and $7(2Z+L)$ are units at the node, and their zeros are simple and disjoint on each component, away from the points over infinity. These open conditions persist upon smoothing. In particular the two collections of three zeros separate on the two charts, giving six simple zeros in each collection. At both marked values the two sections are units. All spatial coefficient vectors are independent.

Put $b=(P_u,P_v,c)$ and let $P_i$ denote the three derivatives with respect to $b$. At the seed
$$
               \det[P,P_1,P_2,P_3,Q+R]=8\pmod {11}.
$$
The endpoints are $P\pm\delta(Q+R)$, with $T=U_\pm$. The determinant therefore proves both endpoint maps étale. Indeed after normalizing $T$ the scale correction to each derivative is a multiple of $P$. The radial column is transverse in this chart, since its pairing with the spatial gradient is $-3Z\cdot7(2Z+L)\ne0$. The same calculation for the central frames gives, with $D=Q,R$ respectively,
$$
         \sigma_D=\frac{\det[P,D,P_1,P_2,P_3]}{7(2Z+L(P))}
                           =1,7\pmod {11}.
$$
In taking the third derivative at fixed $r$ one subtracts $D$, leaving the determinant unchanged. These volumes show that both maps from the collision component to the frame threefold are dominant. In the order $uw,vx,vy$ the rows of
$\sigma_D [r]\,H(P+(r-c)D)$ for the three quadratics $H$ are
$$
                  (4,4,2),\qquad (1,3,0),\qquad
                \text{sum } (5,7,2) \pmod {11}.                     \tag{6}
$$
The replay also calculates the coefficient as $-3$ times the sum of $H/(3r^2)^2$ over $r^3=-1$, by the trace of multiplication. This follows by summing powers of the roots. Thus both the individual forms and the sum for $vx$ are nonzero over characteristic zero. With $\eta_\pm=(dc\pm2\,d\delta)/U^2$ at the collision, the nonzero tangential three-form in (3) also proves both $\Psi\wedge\eta_\pm$ nonzero. Indeed the curve and its evaluation depend on $\epsilon$ before taking the ordered square root, so $\Psi$ has zero $d\delta$ component there. To see this directly, the map over the smooth coefficient chart extends on both central lines, including the nodes, using the infinity charts of (4). The proper graph correspondence over that chart gives a regular three-form before base change, by closure on a smooth compactification and the same rotation argument. Consequently the full degree-four return is strictly positive here too.

## An individual test

Take just the smooth projective collision threefold from (6), adjoining $U^3=1+c^3$ and resolving. A holomorphic two-form $\theta_D$ on this threefold with
$$
             \int_D(\Omega_1+\Omega_2)\wedge\bar\eta_+
                                         \wedge\bar\theta_D\ne0       \tag{7}
$$
suffices without either the cylinder hypothesis or extension of $\theta_D$ to $N$. Indeed (3) gives twice the pullback of $\gamma$ on the threefold, so the transpose has proper support and pairs nontrivially. In particular (7) is unchanged as a nonvanishing test by keeping just one frame. Failure of the sum over all components in (1) for one $\theta$ would not exclude (7).

Over the $c$-line before adjoining $U$, take the minimal scalar operator with respect to $d/dc$ of the relative class $(\Omega_1+\Omega_2)/dc$ on the entire smooth projective generic surface. Use the normalization by the middle coefficient in (6), common to both rows. By the [one-parameter criterion](cyclic-prym-mark-fiber.md#a-scalar-test-before-cyclic-base-change), (7) holds exactly when the operator kills $(1+c^3)^{-2/3}$. For this criterion use the whole generic cubic base change. The nonzero residue sum alone does not give this solution. The goal is to construct a constant period after base change, or a different moving mark giving one.

## Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_conic_collision.py
~~~

Use Python 3.10 or later with python-flint. Expect the minor and endpoint $6,8$, volumes $1,7$ and (6). The specialization, compact cohomology and trace arguments are for review.
