# Extending the obstruction form over arbitrary flat fibers

**Variational criterion for review.** No condition on the singularities of the boundary curves is needed inside the smooth Hilbert open. A trace pairing extends the relevant holomorphic two-form there. This requires smoothness of the parameter space, including at those boundary points. It does not require the universal subscheme to be a local complete intersection over them.

Prepared with OpenAI Codex assistance. This is a deformation criterion. It does not assert that a particular Hilbert family satisfies its hypotheses.

## Statement

Let $\mathcal X\to D$ be a smooth projective family of fourfolds near $0$ on a smooth complex algebraic curve, with local parameter $t$ and a relative holomorphic volume form $\Omega_t$. Write $X=X_0$. Let $\mathcal H\to D$ be the relative Hilbert scheme with a fixed Hilbert polynomial of degree one. Assume the following.

* $U$ is a smooth open subscheme of $\mathcal H_0$ and also an open subset of a smooth projective variety $B$, with $B\setminus U$ of codimension at least two.
* The universal subscheme $\mathcal C\subset U\times X$ has smooth, purely one-dimensional fibers over a dense open $U^\circ\subset U$. On a dense open of these points, for the fiber $C\subset X$ with normal bundle $N$, the map
$$
                \bigwedge^2 H^0(C,N)\longrightarrow
                           H^0(C,\bigwedge^2 N)                         \tag{1}
$$
is surjective.

Use the closure of the universal cycle in $B\times X$ to define the cylinder map
$$
                           \Gamma\colon H^4(X)\to H^2(B).
$$
Its restriction to $U^\circ$ is pullback by evaluation followed by integration over the curves. It has Hodge bidegree $(-1,-1)$.

Trivialize the local system of degree-four cohomology near $0$. Suppose for each $n\ge1$ that the $(3,1)$ component at $0$ of the coefficient of $t^n$ in the flat coordinates of $[\Omega_t]$ has zero image under $\Gamma$. Then **$\mathcal H\to D$ is smooth at every point of $U$**. In particular the families in this open deform locally to all orders and the component containing each such point dominates the parameter curve. The conclusion is local along $U$ and gives no global product trivialization of the Hilbert family.

For the [Fermat application](cyclic-prym-obstruction.md), vanishing on a fixed space of 41 classes suffices. The principle here is Gauss–Manin detection of curvilinear obstructions as in [Clemens, *Cohomology and obstructions III*, Theorem 1.1](https://arxiv.org/abs/math/9809127). We give a direct argument for the statement above.

## The first possible failure of lifting

Write $A_j=\mathbb C[t]/(t^{j+1})$ and use a subscript $j$ for base change to $A_j$ in the infinitesimal arguments. We induct on $n\ge1$, assuming smoothness of $\mathcal H_{n-1}$ over $A_{n-1}$ on the open supported on $U$. This starts by the smoothness assumption.

For each smooth curve $C$ at $b\in U^\circ$ a lift of the Hilbert point through order $n-1$ has an obstruction
$$
                              o_b\in H^1(C,N)
$$
to embedding the deformed curve one order further in $X_n$. Locally the deformed smooth curve is given by three normal equations, and these can be lifted arbitrarily in smooth coordinates. The differences of local lifts at order $n$ form a normal Čech cocycle. Its vanishing as a class is equivalent to the existence of a lift, by adjusting the local lifts by normal sections.

At this stage $o_b$ is independent of the previous jet through $b$. Here and below one may shrink around $b$. Since $\mathcal H_{n-1}$ is smooth over $A_{n-1}$ there is a product chart over a smooth affine open $V\subset U$ through this order. Indeed lift the identity of $V$ through the successive nilpotent thickenings using smoothness and affineness. The resulting map from $V\times\operatorname{Spec}A_{n-1}$ to the open supported on $V$ is an isomorphism, by filtering the flat structure sheaves by powers of $t$ and comparing the associated graded maps.

An individual earlier jet is thus a moving parameter in $V$. Lift this parameter arbitrarily to $A_n$, possible by smoothness of $V$. The local equation lifts for the family over $V$ give the individual obstruction by pullback to this parameter. Since the differences are multiplied by $t^n$, their classes depend only on the reduction of the parameter. This also follows from the two-extension below. Thus the obstruction is independent of the chosen earlier lift, including choices made smoothly rather than algebraically in $b$.

The adjunction $\det N\simeq\omega_C$ uses $\Omega_0$. The tangent map of the universal family identifies $T_b U$ with $H^0(C,N)$. For tangent vectors $\xi,\zeta$ write $u_\xi,u_\zeta$ for the corresponding normal sections. Define
$$
           \beta_b(\xi,\zeta)
            =\operatorname{Tr}_C\big(o_b\wedge u_\xi\wedge u_\zeta\big),
                            \qquad b\in U^\circ,                       \tag{2}
$$
where $\operatorname{Tr}_C$ is the Serre trace of a class in $H^1(C,\omega_C)$. We will prove that this is a holomorphic form extending over $B$ and identify its cohomology class on $U^\circ$ up to a fixed nonzero scalar.

## An extension class on an affine parameter chart

Fix a chart $V$ as above, now allowing arbitrary fibers of the flat universal subscheme. Put $Y_j=V\times X_j$ and $Y=V\times X$. The chosen previous lift gives a flat family $\mathcal C_{n-1}\subset Y_{n-1}$ over $V\times\operatorname{Spec}A_{n-1}$. Write $\mathcal F_{n-1}$ for its structure sheaf on $Y_{n-1}$ and $\mathcal I_{n-1}$ for its ideal. Write $\mathcal F,\mathcal I$ for their central fibers on $Y$.

Let $\mathcal K$ be the ideal of $\mathcal C_{n-1}$ viewed inside $Y_n$. The exact sequence
$$
 0\longrightarrow\mathcal F\longrightarrow\mathcal K/t^n\mathcal K
  \longrightarrow\mathcal O_{Y_{n-1}}\longrightarrow\mathcal F_{n-1}
  \longrightarrow0                                                     \tag{3}
$$
is a two-extension on $Y_{n-1}$. Indeed the kernel on the left is
$t^n\mathcal O_{Y_n}/t^n\mathcal K$. Multiplication by $t^n$ identifies
$t^n\mathcal O_{Y_n}$ with $\mathcal O_Y$, and $t^n\mathcal K$ with $\mathcal I$, by flatness. We suppress pushforward from $Y$ in (3).

The extension defines
$$
       o\in\operatorname{Ext}^2_{Y_{n-1}}(\mathcal F_{n-1},\mathcal F)
                    \simeq\operatorname{Ext}^2_Y(\mathcal F,\mathcal F).
                                                                        \tag{4}
$$
The isomorphism is derived adjunction for the central closed immersion. Derived restriction of $\mathcal F_{n-1}$ is $\mathcal F$ in degree zero by flatness over $A_{n-1}$. The same applies to $\mathcal I_{n-1}$. These assertions can be checked by tensoring a free resolution of the residue field over $A_{n-1}$ with the indicated flat sheaves. The terms of (3) are flat over $V$, including $\mathcal K/t^n\mathcal K$ since it is an extension of $\mathcal I_{n-1}$ by $\mathcal F$. Thus restriction to an individual parameter preserves (3) and (4).

Here is the relation to the embedded obstruction without using any smoothness theorem for a sheaf moduli space. The first extension in (3), ending in $\mathcal I_{n-1}$, is split by a local flat embedded lift. Indeed the lifted ideal maps to $\mathcal K/t^n\mathcal K$ through its restriction $\mathcal I_{n-1}$ since its intersection with $t^n\mathcal O_{Y_n}$ equals $t^n\mathcal K$ by flatness of the lifted quotient. Conversely a splitting gives such an ideal by taking the inverse image of its image in $\mathcal K$. Its reduction is $\mathcal I_{n-1}$ and its intersection with $t^n\mathcal O_{Y_n}$ is $t^n\mathcal K$. These are the square-zero flatness criterion for the quotient, since multiplication by $t^n$ identifies its central reduction with the kernel of reduction to the previous order.

On an individual smooth curve the first extension therefore has class in
$$
 H^1(C,N)=H^1\big(X,\mathcal{H}om(\mathcal I_C,\mathcal O_C)\big)
                  \subset\operatorname{Ext}^1_X(\mathcal I_C,\mathcal O_C)
$$
given by the differences of local splittings, precisely $o_b$ up to the common sign convention. Splicing with the ideal sequence gives (4). On the local Ext sheaves the connecting morphism
$$
 \mathcal{H}om(\mathcal I_C,\mathcal O_C)
                         \longrightarrow
          \mathcal{E}xt^1_X(\mathcal O_C,\mathcal O_C)
$$
is an isomorphism since $\mathcal O_X$ is locally free and maps into $\mathcal O_C$ kill $\mathcal I_C$. Hence the class (4) on the smooth fiber is the image of $o_b$ under the edge inclusion
$$
      H^1(C,N)\hookrightarrow
               \operatorname{Ext}^2_X(\mathcal O_C,\mathcal O_C).      \tag{5}
$$
This follows directly by applying the connecting map to the cocycle of local splittings.

## The trace pairing

The structure sheaf $\mathcal F$ is perfect on the smooth variety $Y$ even for singular, nonreduced or nonpure fibers of the universal family. The Kodaira–Spencer classes
$$
           \kappa(\xi)\in\operatorname{Ext}^1_Y(\mathcal F,\mathcal F)
$$
for regular vector fields $\xi$ on $V$ are obtained from the first principal parts extension in the parameter directions by contraction with $\xi$. Equivalently, pull back the family along the infinitesimal parameter displacement $a\mapsto a+\epsilon\xi(a)$ and use the extension by the central sheaf given by multiplication by $\epsilon$. Flatness ensures exactness, and the principal parts construction makes the classes $\mathcal O(V)$-linear in $\xi$.

Using Yoneda products, take
$$
  \tfrac12\operatorname{Tr}_{\Omega_0}\left(
          o\,\big(\kappa(\xi)\kappa(\zeta)
                      -\kappa(\zeta)\kappa(\xi)\big)\right).          \tag{6}
$$
Here the trace first maps $\operatorname{Ext}^4_Y(\mathcal F,\mathcal F)$ to $H^4(Y,\mathcal O_Y)$ by evaluation of the dual of the perfect complex against itself. By affineness this cohomology is $\mathcal O(V)\otimes H^4(X,\mathcal O_X)$. Pair the last factor with $\Omega_0$ by Serre duality. The result is a regular alternating two-form on $V$. Products and the trace commute with restriction to any parameter, as can be seen from locally free resolutions and the flatness of $\mathcal F$ over $V$. No local freeness or base change theorem for families of Ext groups is required.

On a smooth fiber $C$ the local Ext algebra of $\mathcal O_C$ is $\bigwedge^\bullet N$ by the Koszul resolution of the regular immersion. Applying Hom to the resolution kills the differential, and contraction by the duals of its generators represents the degree-one classes and their exterior products. The local-to-global spectral sequence has only columns zero and one since all local Ext sheaves are supported on the curve. Its products on the associated graded are the cohomology products with this exterior product, as can also be seen by the Čech filtration on the endomorphism complex of a resolution. The component in column zero of $\kappa(\xi)$ is the normal section $u_\xi$ up to the uniform sign for first-order displacements. Indeed applying a local equation of the curve to the lifted generator $1$ of the deformed structure sheaf reads off its normal variation.

Consequently the product in (6) corresponds under
$$
            \operatorname{Ext}^4_X(\mathcal O_C,\mathcal O_C)
                            \simeq H^1(C,\det N)
$$
to $o_b\wedge u_\xi\wedge u_\zeta$, up to the uniform sign. Only the edge components of the two degree-one classes contribute, because $o$ is already in filtration one by (5).

The trace is the adjunction trace in (2). To check this, the quotient $\rho\colon\mathcal O_X\to\mathcal O_C$ induces an isomorphism
$$
             \operatorname{Ext}^4_X(\mathcal O_C,\mathcal O_X)
                      \longrightarrow
             \operatorname{Ext}^4_X(\mathcal O_C,\mathcal O_C)
$$
which is the identity on $H^1(C,\det N)$ by the top local Koszul calculation. The trace of a lifted class followed by $\rho$ is its precomposition with $\rho$, by cyclicity of trace of perfect complexes. By functorial Serre duality this last map is dual to restriction of $\Omega_0$ to the section of $K_X|_C$ in the adjunction $\omega_C=\det N\otimes K_X|_C$. This gives the usual trace on the curve, summing over components when necessary.

Thus (6) agrees with (2) on $V\cap U^\circ$ up to a fixed choice of sign. It follows by density that the forms so obtained agree on chart overlaps, with no need to glue the chosen product charts. They define a holomorphic two-form on $U$, which extends to $B$ by Hartogs. Denote it by $\beta$.

## Identifying the cohomology class

It suffices here to work on $U^\circ$. Write $p\colon M\to U^\circ$ for the smooth proper universal family there, $f\colon M\to X$ for its evaluation. We give the comparison with the flat derivative explicitly since comparisons only of pointwise obstruction classes need not identify a global cohomology class.

Choose smooth jets through order $n-1$ of the Hilbert points over the fixed differentiable base $U^\circ$, reducing to the identity. Then choose smooth jets of the points of $M$ in the lifted curves over these parameter jets, reducing to the original points. Here jets can be taken as pullbacks of holomorphic functions to smooth functions with values in $\mathbb C[t]/(t^n)$. Both choices exist globally. At each successive order the local lifts form an affine space over smooth sections of the pulled back vertical tangent bundle of the smooth morphism in question. The difference of lifts is a derivation at the reduction. Local existence follows in smooth coordinates, and a partition of unity glues the affine choices. The two smooth morphisms are the Hilbert family through the previous order and its universal curve over the smooth curve locus. The latter is smooth by flatness and smoothness of its fibers.

By evaluation, obtain jets in $\mathcal X$ through order $n-1$. Extend these through order $n$ as smooth jets in the ambient family by the same argument. They need not lie on an embedded deformation of the curves at order $n$.

These jets can be used as the pure $t$ Taylor coefficients of a smooth family of maps $f_t\colon M\to X_t$ reducing to $f$. For details, smoothly trivialize the compact ambient family near zero by Ehresmann's theorem. Starting at $f$, use the exponential map of a complete metric on $X$ and correct its argument at each order by $t^j V_j+\bar t^j\overline{V_j}$ with $V_j$ of type $(1,0)$ along $f$. At that order the residual difference on holomorphic coordinates is an arbitrary $(1,0)$ tangent vector. The differential of the exponential at zero is the identity, so this corrects exactly the required pure coefficient without changing earlier ones. This gives a family of actual smooth maps over the same small disk even when $M$ is noncompact. Mixed coefficients never enter the calculation of pure $t$ coefficients.

The smooth two-forms
$$
                          p_* f_t^*\Omega_t
$$
are closed. Their classes in flat coordinates are $\Gamma[\Omega_t]$ restricted to $U^\circ$, since the ambient trivialization identifies $f_t$ up to homotopy with $f$. Taking pure $t$ coefficients in cohomology can be checked on periods over compact cycles. The preimages of these cycles under $p$ are compact.

We claim the coefficients through order $n-1$ vanish as forms, and the order-$n$ coefficient is (2) up to a fixed nonzero scalar. Fix $b\in U^\circ$ and work on a patch of $C=p^{-1}(b)$, in holomorphic coordinates $(z,w_1,w_2,w_3)$ relative to $t$ on $\mathcal X$, where the central curve is $w=0$. A local holomorphic lift of the embedded curve through order $n$ is the graph of $w=\phi(z,t)$ modulo $t^{n+1}$. In Taylor series modulo $(\bar t,t^{n+1})$, writing $z_t,w_t$ for the coordinates of $f_t$ on this curve, we have
$$
                     w_t-\phi(z_t,t)=t^n h.
$$
Here $h$ represents a smooth normal section on the patch. On overlaps the differences of these sections, in the central normal coordinates, are the differences of the local embedded lifts up to sign. In fact two smooth jets differing first at order $n$ differ by a central tangent vector, and passage to the normal quotient removes the choice of parameter on the curve. Thus the local $\bar\partial h$ give a global normal-valued $(0,1)$ form representing $o_b$ up to sign by the Čech–Dolbeault comparison.

Evaluate $f_t^*\Omega_t$ on the vertical pair $\partial_z,\partial_{\bar z}$ and two arbitrary lifts of tangent vectors of the base. For the pure coefficients replace the second vertical vector by
$$
             \partial_{\bar z}
               -\frac{\partial_{\bar z}z_t}{\partial_z z_t}\partial_z .
$$
This does not change the value by alternation. Its action on the relative holomorphic coordinate $z_t$ is zero and on $w_t$ has leading coefficient at order $n$ equal to $\partial_{\bar z}h$, since the displayed quotient has zero constant term. Thus all lower coefficients vanish. At order $n$ all other vectors are evaluated at $t=0$. The two base vectors give the normal variations $u_\xi,u_\zeta$, and the vertical holomorphic vector supplies the curve differential in the adjunction by $\Omega_0$. The resulting integral is the Serre pairing in (2), up to the universal sign and the nonzero normalization of the analytic trace. This proves the claim, including the absence of lower-order terms.

## Vanishing and smoothness

The kernel of restriction $H^2(B)\to H^2(U^\circ)$ is spanned by classes of boundary divisors and therefore has type $(1,1)$. Indeed remove the singular loci and intersections of these divisors and all higher codimension boundary components. This removal in complex codimension at least two does not affect degree two, by cohomology with supports or transversality. The assertion on the remaining open follows from the Gysin sequence for smooth disjoint divisors.

By the comparison just proved, a nonzero scalar multiple of $[\beta]$ agrees on $U^\circ$ with the image under $\Gamma$ of the order-$n$ flat coefficient of the volume form. The latter class on $B$ has no $(2,0)$ part by hypothesis and the Hodge bidegree of $\Gamma$. The class of $\beta$ on $B$ is of type $(2,0)$ since $B$ is smooth projective. The kernel calculation forces it to vanish, hence $\beta=0$.

At points of surjectivity in (1), the perfect pairing of $H^1(C,N)$ with $H^0(C,N^*\otimes\omega_C)=H^0(C,\bigwedge^2 N)$ now gives $o_b=0$. Thus the previous Hilbert jets lift at least over a dense open of the central fiber.

We explain why this suffices at all points of $U$, without any assumption on the obstruction spaces at boundary fibers. In a chart $V$ through order $n-1$, multiplication by $t^n$ in the next thickening gives a surjection
$$
                \mathcal O_V\longrightarrow
                      t^n\mathcal O_{\mathcal H_n}|_V,
                  \qquad a\longmapsto t^n\widetilde a ,
$$
where the target is the submodule of multiples of $t^n$ viewed on the underlying open $V$ and $\widetilde a$ is any lift. Every kernel section vanishes at every point admitting a lift to $A_n$, by evaluation on this lift. Since such points are dense and $V$ is reduced, the kernel is zero. By induction this identifies each successive quotient in the $t$-adic filtration with $\mathcal O_V$ via the appropriate power of $t$. Lifting a vector space basis of the central stalk at any point then gives a free $A_n$-basis of its thickened stalk, by comparing these finite filtrations. Thus the new thickening is flat over $A_n$. The central fiber is smooth there, so the morphism through order $n$ is smooth. This completes the induction.

Finally at a local ring of $\mathcal H$ along $U$, multiplication by $t$ is injective. Any element killed by $t$ belongs to $(t^n)$ for every $n$ by flatness of the successive reductions, and the intersection is zero by Krull intersection. Thus the morphism is flat over the regular one-dimensional base at these points. Smoothness of the central fiber gives smoothness of the relative Hilbert scheme there. Openness of a smooth morphism proves the assertion about dominance.

The deformation, Ext, trace and cylinder arguments require mathematical review.
