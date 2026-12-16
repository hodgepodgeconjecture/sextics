# Parabolic cohomology and the weight-four boundary

Continue the [Prym boundary criterion](cyclic-prym-boundary.md). This is a mathematical argument for review, prepared with OpenAI Codex assistance. It uses the two irreducibility results and the identification (5) there. The protected certificate remains open. The same proof works on the [original line](cyclic-prym-line.md) over $\mathbb C(k)$ and on the [three graph velocities](cyclic-prym-graphs.md). Only the number of coefficient directions changes. In all three cases the irreducibility results hold after finite base change by the Taylor calculation, and the witness for nonconstant $a$ variation below uses just the line.

Write $K=\mathbb C(\alpha,\beta)$, $A=\mathbb P^1_a\setminus\{0,-1/4,\infty\}$ and let $S$ be any nonempty Zariski open of $A$ over $K$ over which the auxiliary sextic family is smooth. Put
$$
 \mathcal U=\mathcal V\otimes\mathcal L,\qquad
 \mathcal L=(\partial_a-b,\partial_\alpha,\partial_\beta),\qquad
 b=\xi'/\xi,\quad \xi^6=a^2(a+1/4).
$$
In Betti calculations use $\zeta=\exp(2\pi i/6)$, $\omega=\zeta^2$, and pullback for deck characters. Denote by $H$ the order-six action on $\mathbf x$ with weights $(2,0,3,3,1)$, fixing $T,R$. We take $H$-invariants in both the original $T$ character $\omega$ for $T\mapsto\omega T$ and the auxiliary $R$ character $\chi=\zeta^4$ for $R\mapsto\zeta R$.

There are two conclusions.

1. In $\mathcal V/\delta\mathcal V$ the parabolic cohomology is **exactly** $\mathcal T(\mathcal X)$, of dimension 186. Here $\delta=\nabla_a-b$, and parabolic means the image of $H_c^1(S,\mathcal U)\to H^1(S,\mathcal U)$.
2. For each [principal open of the threefold](cyclic-prym-boundary.md#an-exact-test-for-a-moving-pole) as in (5), the following is equivalent to (6) there.
$$
                  \partial\big(\ker(\delta\mid W_4\mathcal B_\zeta)\big)\ne0.
                  \tag{1}
$$
Thus **one nonzero connecting class from weight four suffices**, with no additional intersection check. A twisted flat class in the surface term alone is insufficient. Its connecting value must be nonzero. No such value has been constructed.

## Comparison and the lower bound

Spread over a smooth connected Zariski open of the coefficient plane. We can shrink this open, and after a finite étale cover label the finitely many punctures of $S$ by disjoint sections. The punctured spheres then form a locally trivial family. Use algebraic de Rham cohomology over $K$ and Betti cohomology on general complex fibers of this spread.

The affine curve de Rham group embeds in the rational quotient by sending a form $v\,da$ to $[v]$. Indeed a rational primitive cannot have a pole at a smooth point of the connection where the form is regular, since differentiation would raise its order. We may delete further points. This preserves the parabolic image in the rational quotient, since parabolic classes are the kernel of the simultaneous restrictions to punctured disks by the compact-support exact sequence. At a new ordinary puncture vanishing of the local class is precisely the condition to extend across it, by the same sequence or Mayer–Vietoris.

Let $Y_D$ be the total auxiliary sextic over a subset $D$ of the $a$-line and suppress the pullback of $\mathcal L$ in notation. For $D=S$ we have
$$
 H^1(S,\mathcal U)=H^5(Y_S,\mathcal L)^H_\chi
$$
and likewise with compact supports, compatibly with the comparison map. Indeed the projection is smooth projective and every cohomology degree of the fibers other than four has trivial $R$ action by weak Lefschetz and duality. Use Leray. The finite twist is geometric. Positive continuation of the horizontal section $\xi$ has factors $\omega,\zeta,-1$ at $0,-1/4,\infty$. Equivalently use the $\zeta^{-1}$ pullback character of the finite cover $C\to S$ adjoining $\xi$, with generator $\xi\mapsto\zeta\xi$. On functions on a finite fiber, parallel transport acts by the inverse permutation. On $C$ dividing a section by $\xi$ converts the twisted differential to the untwisted one. These realizations give the usual comparison of connections and local systems by algebraic de Rham comparison on the total spaces, also in the coefficient directions after spreading. One can use smooth projective compactifications with relative normal crossings after shrinking the coefficient base. The maps to ordinary cohomology and their images commute with this comparison.

The symbol formulas (4) of the [preceding note](cyclic-prym-boundary.md#a-map-of-all-186-symbols) give forms regular on $S$, after further shrinking if necessary. In particular $\mathcal T$ lands in $H^1(S,\mathcal U)$. Its compatibility with the two coefficient derivatives in the rational quotient implies compatibility here by injectivity. The coefficient Gauss–Manin action is computed by the commuting lifts of the two derivatives fixing $a$, using the relative connection on $\mathcal U$. Thus we have an injective morphism of local systems over the coefficient open. At each labeled puncture the local $H^1$ is a coinvariant space of rank at most 95, varying as a local system on this finite cover of the coefficient base. The composite from $\mathcal X$ vanishes by [irreducibility even after finite base change](cyclic-prym-boundary.md#the-original-variation-after-a-finite-base-change). This proves
$$
               \mathcal T(\mathcal X)\ \subseteq\ H^1_{\rm par}(S,\mathcal U).
               \tag{2}
$$

## A finite convolution on the $m$-line

Fix general complex coefficient parameters from now through the upper bound. Put $B=\mathbb P^4_{\mathbf x}$, $B^*=\{L_3\ne0\}$, $j:B^*\hookrightarrow B$. Use the finite maps $p:Y_A\to B\times A$ and $\pi_X:X\to B$ forgetting $R$ and $T$, respectively. Write $q:B\times A\to B$ and put
$$
 \mathscr F=(p_*\mathbb C)_\chi\otimes\mathcal L,\qquad
 \mathscr G=R^1q_!\mathscr F,\qquad
 \mathscr E=(\pi_{X*}\mathbb C)_\omega.
$$
No smoothness at the omitted fibers $A\setminus S$ is needed. The stalk of $(p_*\mathbb C)_\chi$ at $M_6+aL_3^2=0$ is zero by the single point of the finite fiber. Elsewhere the sheaf has rank one. Compact-support base change computes $R^i q_!$ by the $a$-fibers. These groups vanish for $i\ne1$. In fact each nonzero fiber sheaf is extension by zero of a nontrivial rank-one system on a punctured sphere. Compact $H^0$ vanishes and compact $H^2$ is dual to the dual system's invariants. When $L_3=M_6=0$ the entire fiber sheaf is zero. When $L_3=0$ and $M_6\ne0$ only the nontrivial $\mathcal L$ varies. The remaining monodromies are given below. Thus
$$
                   H_c^5(Y_A,\mathcal L)_\chi=H^4(B,\mathscr G)
                   \tag{3}
$$
since $B$ is proper and $p$ finite.

On $B^*$ take a homogeneous lift with $L_3=1$ and put $m=M_6/L_3^2$. The two finite equations become
$$
              r_0^6=m+a,\qquad t_0^6+t_0^3+m=0 .
$$
We claim that on the entire finite $m$-line the compact first cohomology sheaf for the former with the indicated characters is isomorphic to the $\omega$ sheaf of functions for the latter.

For $m\ne0,1/4$ the four monodromies of the first rank-one integrand at $a=0,-1/4,-m,\infty$ are respectively
$$
                         \omega,\quad\zeta,\quad\omega,\quad\zeta .
$$
In particular $r_0\mapsto\zeta r_0$ under continuation contributes $\zeta^{-4}=\omega$ on functions. Their product is one. Compact first cohomology has dimension two by the Euler characteristic. At either finite collision the two merging factors have nontrivial product and the rank is one.

### Two explicit elliptic quotients

Over the twice-punctured finite $m$-line the four punctures in $a$ vary locally trivially. On the sphere minus the four punctures take the cyclic cover
$$
            y^6=a^2(a+1/4)(a+m)^2,\qquad y=\xi r_0^2 .
$$
In its $y$-character $\zeta^{-1}$ the first cohomology of the smooth projective curve is exactly the compact cohomology just described. Indeed on the open it has precisely the four stated monodromies, and all four are nontrivial. Equivalently pass from the two sixth roots to their indicated product. The orders of the four branch exponents $2,1,2,1$ in $\mathbb Z/6$ give ramification contributions $4,5,4,5$, so the cyclic curve has genus four.

For each root $t$ of $t^6+t^3+m=0$ put
$$
 d=-1-2t^3,\quad d^2=1-4m,\qquad u=4a+1,\qquad s=u+d^2/u .
$$
The following map $\psi_t$ goes to a **constant** smooth projective elliptic curve $E_0$ in its affine coordinates $b_0,V_0$.
$$
 b_0=\frac{s-1-d^2}{(1+d)^2},\qquad
 V_0=\frac{4t y}{u+d},\qquad
 V_0^6=\frac{b_0^2}{(b_0+1)^3}.
$$
Indeed $4^5 y^6=u^3(s-1-d^2)^2$, $(u+d)^2=u(s+2d)$ and $(1+d)^2=4t^6$. The target has genus one by the three branch orders $3,2,6$ and has a regular differential $\eta_0=V_0\,db_0/b_0$. Its orders above $0,-1,\infty$ are $1+2-3,-1+1,1-7+6$, respectively, all zero. A rational map between smooth projective curves extends. The cover is of degree two because $u$ solves a quadratic once $b_0$ is known and the nonidentity involution
$$
                   \iota_d(u,y)=(d^2/u,d y/u)
$$
fixes both functions. Changing $d$ to $-d$ changes the involution by $y\mapsto-y$.

Pull back the conjugate differential class $\bar\eta_0$. It has precisely the character $\zeta^{-1}$ in $y$. The two choices of $d$ give independent lines of classes. Each pullback is nonzero by finite trace, and the two are respectively fixed and negated by one of the involutions since $y\mapsto-y$ acts by $-1$. This gives the isomorphism of the required rank-two local systems on the punctured $m$-line. Explicitly, a function $h$ on the six roots with $h(\omega t)=\omega h(t)$ maps to
$$
                    \sum_t h(t)\,\psi_t^*\bar\eta_0 .
$$
Within each triple the three summands agree because replacing $t$ by $\omega t$ multiplies the pulled-back class by $\omega^{-1}$. The maps are algebraic in the roots and thus commute with transport.

### The two finite collisions

The isomorphism extends across $m=0,1/4$ by ordinary direct image. For the root functions this follows from the smooth graph $m=-t^6-t^3$, with stalks given by nearby invariants. For compact first cohomology use two overlapping open disks of the $a$-sphere, one around the colliding pair and one containing the other two punctures. Their intersection is an annulus with nontrivial product monodromy. Its ordinary and compact cohomology both vanish. Use extension by zero at all punctures. Compact Mayer–Vietoris gives the direct sum of the two disk contributions, also as sheaves over a small $m$ disk by compact base change. The outside contribution has rank one and extends constantly. The inside contribution has rank one away from the center and zero at the center by the cohomology of the once punctured disk. Its nearby monodromy is nontrivial. In fact the root functions have eigenvalues $1,\omega^{-1}$ about zero, where one $t^3$ vanishes simply, and $1,-1$ about $1/4$, where the triples exchange. Thus restriction to nearby invariants is an isomorphism in both collisions.

By compact-support base change and finite base change, pulling back this isomorphism by $m$ works even at critical points of that function. Changing a normalized homogeneous lift multiplies both $r_0,t_0$ by the same $\lambda\in\mu_3$. On pullback the scalars are $\lambda^4=\lambda$ and $\lambda$, respectively. The isomorphism therefore descends. The $H$ action preserves the normalization and the two equations, so this is an $H$-equivariant isomorphism
$$
                       j^*\mathscr G\simeq j^*\mathscr E.
                       \tag{4}
$$

## Restriction at $L_3=0$ and the upper bound

Ordinary sheaf adjunction gives a morphism on all of $B$
$$
          \mathscr G\longrightarrow j_*j^*\mathscr G
              \simeq j_*j^*\mathscr E=\mathscr E.
              \tag{5}
$$
Indeed on the smooth $X$, the ordinary direct image of the constant sheaf from $\pi_X^{-1}B^*$ is the constant sheaf. Small balls remain connected after deleting a proper complex analytic hypersurface. Compose direct images with the finite map and take the eigenspace. This proves the last equality without a transversality hypothesis on $L_3=0$. The first arrow need not be an isomorphism. At $L_3=0$, $M_6\ne0$ the ranks are one and two.

For the upper bound it will suffice to restrict the **target** of compact-to-ordinary comparison to $B^*$. We prove this restriction injective in our sector over $S$. First the untwisted $\mathcal V$ has no invariant vector along a general $a$-line $S$. The image of the fiber fundamental group is normal in the joint fundamental group by the locally trivial family of punctured spheres over the coefficient base. Thus its invariant subspace is either zero or everything by the [joint irreducibility result](cyclic-prym-boundary.md#the-original-variation-after-a-finite-base-change). The latter case would make the Hodge filtration of $\mathcal V$ constant under parallel transport along $S$. Indeed the fixed-part theorem gives this for the full invariant subspace in the smooth projective cohomology, and the finite group projector preserves the Hodge decomposition. But the Higgs map in the $a$ direction is nonzero generically. On $R^3 w^3$ it is multiplication, up to sign, by $L_3^2$. Set $\beta=0$, $\alpha=t$, $a=0$ in the smooth family extending across zero. After division by $t^2$ the Fermat box limit contains $2R^3 u^4 y w^4$ from $(u^3+uyw+vxy)^2R^3w^3$, which survives. This excludes the constant case.

The omitted subset of $Y_S$ is $\Sigma\times S$ for the fixed proper variety $\Sigma=\{L_3=0,\ R^6=M_6\}$. The untwisted relative cohomology sheaves with these supports are constant with values
$$
                      H^{8-i}(\Sigma,\mathbb C)^\vee
$$
in degree $i$, equivariantly for both group actions. This is Poincaré duality with supports in the smooth family of fourfolds. Explicitly, extraordinary restriction of the constant sheaf on the smooth total space to the product is the dualizing complex of the product shifted by $-10$. This is the dualizing complex of $\Sigma$ shifted by $-8$ externally tensored with the constant sheaf on $S$. Project to $S$ and use proper duality on $\Sigma$. This calculation allows singular $\Sigma$. In degree four the map from supports into ordinary relative cohomology has zero image in our sector since its image consists of untwisted invariants. Tensor now by $\mathcal L$. Degree five of the supported total cohomology can only involve $H^1$ of the degree-four system, since $S$ is an open curve and $H^0$ of a constant system twisted by $\mathcal L$ vanishes. The map to ordinary total cohomology is therefore zero in our sector by Leray. Localization proves the required injectivity.

The image of $H_c^5(Y_S,\mathcal L)\to H^5(Y_S,\mathcal L)$ after this restriction factors through
$$
 H_c^5(Y_A,\mathcal L)_\chi
   \xrightarrow{\ (3)\ } H^4(B,\mathscr G)
   \longrightarrow H^4(B^*,j^*\mathscr G)
$$
in the $\chi$ character. The first step from $Y_S$ is extension of compact supports. For clarity, over $B^*$ take ordinary cohomology of $Rq_!\mathscr F$ first, then use $Rq_!\to Rq_*$ and finally restrict $A$ to $S$. This gives the asserted factorization by naturality, with no restriction of compact supports to a nonclosed subset. By (4) and (5) the last arrow factors through $H^4(B,\mathscr E)=H^4(X)_\omega$. Taking $H$-invariants bounds the rank by 186. Together with injectivity of restriction and (2), this proves the parabolic equality.

In particular, the two elliptic quotients give a concrete description of the isomorphism on the coefficient open in the upper bound. No choice of one of the two triples descends through the collision at $1/4$. The sum over the six roots with the function $h$ retains both independent contributions.

## Connecting values in weight four

Take $u\in\ker(\delta\mid W_4\mathcal B_\zeta)$ over $K(a)$. Spread it, shrink $S$ to make all pairs smooth with relative simple normal crossings boundary and all sections regular, and again use general complex coefficient parameters. Over the finite cover $C\to S$ adjoining $\xi$, use $u/\xi$ to remove the twist. All operations below can be projected to the indicated finite characters by averaging. In particular use the $\zeta^{-1}$ character of $C\to S$ and the $\zeta$ character on $z$. We prove that the connecting value belongs to parabolic cohomology.

Write $Z^\circ_C\subset\bar Z_C$ for the open and the smooth projective family over $C$, with relative boundary $D_Z$. Use $H^i$ of a fiber in a local system argument, with the total space explicitly indicated when taking total cohomology. The compact-open exact sequence identifies $\mathcal B$ with the kernel of
$$
                     H^4_{D_Z}(\bar Z)\to H^4(\bar Z).
$$
Its weight-four subspace is the image of
$$
        \ker\big(H^2(D_Z^{[1]})(-1)\to H^4(\bar Z)\big).
$$
Indeed the Gysin maps with supports from the separate components give $W_4H^4_{D_Z}(\bar Z)$, by the normal crossings weight sequence or its dual on the union of components. Strictness and the compact-open sequence give the assertion. More precisely,
$$
 W_4\mathcal B=
 \frac{\ker\big(H^2(D_Z^{[1]})(-1)\to H^4(\bar Z)\big)}
      {\operatorname{im}\big(H^0(D_Z^{[2]})(-2)\to H^2(D_Z^{[1]})(-1)\big)} .
$$
The denominator uses alternating Gysin maps with the usual orientation convention.

There is a flat lift of $u/\xi$ to this Gysin kernel by semisimplicity of smooth projective cohomology over the smooth quasi-projective curve $C$. By the fixed-part theorem it lifts further to a class of degree two on a smooth projective compactification of the total family of normalized boundary components. These are [Deligne, Théorie de Hodge II, Theorem 4.1.1(ii), Proposition 4.2.5 and Theorem 4.2.6](https://www.numdam.org/item/PMIHES_1971__40__5_0/), applied to the rational systems and then complexified. Apply the sum of total Gysin maps with supports over $C$ and then forget supports to get
$$
             g_D\in H^4_{D_Z}(\bar Z_C),\qquad g\in H^4(\bar Z_C).
$$
The class $g$ comes from a smooth projective compactification. Indeed choose one for $\bar Z_C$ and compactify the graphs of the proper component maps into it with smooth source, unchanged over $C$. One can take the fixed-part lifts on these compactifications. Proper pushforward restricts to the stated Gysin maps.

The fiber restrictions of $g$ vanish. Since $C$ is affine, the Leray sequence identifies such classes with $H^1(C,H^3(\bar Z))$. The projection of this Leray class to $H^1(C,W_3\mathcal H)$ is the connecting value of $u/\xi$, up to the common sign convention. To see this, represent $g_D$ by a relative cocycle on the pair. On the inverse images of contractible base disks choose ordinary degree-three cochains whose differential is this cocycle. They exist by the fiberwise vanishing and smooth proper local triviality. Their restrictions to the open are closed and map under the support boundary to exactly $u/\xi$. On overlaps the differences of the original primitives represent the Leray class of $g$, and restricting those differences gives the connecting cocycle. This also identifies the Betti connecting value with the algebraic rule of differentiating a lift, by the de Rham comparison of the short exact sequence over the affine base curve.

Use the [inverse correspondence in the proof of (5)](cyclic-prym-boundary.md#the-entire-compact-part) over $C$. On the completed graph take
$$
                         e_*(\pi^* g\smile\phi^*\bar\eta)
                         \ \in\ H^5(Y_C).
$$
Here $Y_C$ denotes base change of $Y_S$, and the total spaces and the completed graph are smooth after shrinking. Project to the required characters. By Leray functoriality the resulting class in $H^1(C,\mathcal V)$ is the connecting value after the compact inverse, times the nonzero scalar from that proof. In fact the fiber map on $H^3(\bar Z)_\zeta$ factors through $W_3\mathcal H_\zeta$ because composing with $\Phi$ gives the scalar times restriction and $\Phi$ is injective. Pullback, product with the fixed elliptic class, and proper pushforward give these same fiber operations on the Leray term. The displayed total class extends to a smooth projective compactification of $Y_C$. This follows by resolving the graph of all maps on compactifications, keeping the graph unchanged over $C$, and using the extension of $g$. Equivalently it lies in $W_5$ by functoriality of the mixed Hodge structures, since the two total spaces of the pushforward have the same dimension.

We finish the compact-support check explicitly. Take a smooth projective equivariant compactification $\bar Y$ of the smooth fivefold $Y_C$, with invariant ample class $\ell$. In the indicated $R$ character and its conjugate, $H^3(Y_C)=0$ by weak Lefschetz on the fibers and Leray. Hence
$$
 J=\ker\big(H^5(\bar Y)\to H^5(Y_C)\big)
$$
contains the whole nonprimitive summand $\ell H^3(\bar Y)$ in these characters. In their direct sum $J$ is nondegenerate for the middle pairing. Indeed the nonprimitive summand is nondegenerate by hard Lefschetz and orthogonal to the primitive part, and the remaining intersection with the primitive part is a conjugation-stable Hodge subspace, nondegenerate by Hodge–Riemann. Poincaré duality identifies $J^\perp$ with the image of $H_c^5(Y_C)\to H^5(\bar Y)$. Thus every extended class in the required character has the same restriction as one from compact supports. This applies to the displayed total class. Descending through the finite cover by the $\zeta^{-1}$ projection proves parabolicity. The assertion holds over $K$ by spreading and comparison, since the relevant maps and subspaces are algebraic and the inclusion holds on general complex fibers.

## Equivalence with the full boundary test

Sufficiency of (1) now follows from the parabolic equality and [criterion (6)](cyclic-prym-boundary.md#sufficiency-of-a-nonzero-intersection). For necessity suppose (6) holds. In the $K$-space of $\delta$-horizontal boundary vectors take the inverse image $P$ of $\mathcal T(\mathcal X)$ under $\partial$. This is stable for the coefficient derivatives and maps onto $\mathcal T(\mathcal X)$ by simplicity. A $K$-basis of $P$ stays independent over $K(a)$ by the horizontal-vector argument of the preceding note. Extending scalars gives a differential submodule of $\mathcal B_\zeta\otimes\mathcal L$ mapping onto the pullback of $\mathcal X$. As in [the surface argument](cyclic-prym-boundary.md#the-surface-carrying-the-variation), the first weight of its filtration having nonzero image must be four. A higher first weight would force the three Hodge types to come from a curve or point term, which is impossible by the fixed-part and simplicity argument there.

Finally the intersection of this extended submodule with $W_4$ is stable in $a$. In a basis from $P$ its Plücker ratios are constant in $a$, so it descends to a $K$-subspace of $P$. The map is already nonzero on that subspace. This proves (1) and completes the equivalence. In fact
$$
       \partial\big(\ker(\delta\mid W_4\mathcal B_\zeta)\big)
          = \operatorname{im}\partial\cap\mathcal T(\mathcal X).
$$
Both sides are differential subspaces of the simple target, simultaneously zero or simultaneously nonzero.

For a proposed surface family one can therefore lift an invariant Gysin relation after the $\xi$ cover and test its **total** Gysin class by the compact inverse above. Vanishing on individual fibers is required for the relation and does not decide the total class. The new test concerns generic coefficients and gives no exclusion at the fixed member. The [total-space criterion](cyclic-prym-total.md) gives a way to test a component directly.

## Replay

From the repository root run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_parabolic.py
~~~

This checks the cyclic equation, the elliptic quotients and involutions, the action within a triple, the local character exponents and the surviving Higgs monomial. The geometric and cohomological arguments are separate from these symbolic identities.
