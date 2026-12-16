# An arbitrary one-form and two-form on a threefold suffice

**Criterion for review, at the fixed member.** Use the [frame threefold](cyclic-prym-frame-product.md#a-normalized-frame) $B$ over $\mathbb C$. The prescribed holomorphic top form is
$$
                \Omega=(v_0x_1+v_1x_0)\sigma\in H^{3,0}(B).
$$
Write $F=\overline{\mathbb C(B)}$, taking algebraic closure only, and $H^i(F)$ for the cohomology of the ordinary Kähler differential complex over $\mathbb C$. Then existence of the [protected certificate](../../data/cyclic-triple-residual/instance.rec) is equivalent to
$$
        \boxed{\quad [\Omega]\in
            \operatorname{im}\big(H^1(F)\otimes H^2(F)\xrightarrow{\ \wedge\ }
                                               H^3(F)\big).\quad}     \tag{1}
$$
One may use **any closed algebraic one-forms and two-forms, with arbitrary poles**. Every expression involves finitely many of them and is defined over a finite extension of $\mathbb C(B)$. The class $[\Omega]$ itself is nonzero.

Equivalently, on **some** smooth projective threefold $Y$ with a dominant generically finite map $r\colon Y\to B$ one needs
$$
   \boxed{\quad
   H^1(Y,\mathcal O_Y)\xrightarrow{\ \cdot r^*\Omega\ }H^1(Y,\omega_Y)
                  \quad\text{nonzero} .\quad}                        \tag{2}
$$
In fact the rank $m$ of (2) forces at least $m$ copies of $V(1)$ in $H^2(Y)$, for $V$ the [protected rational pair](cyclic-prym-fixed.md). In particular
$$
                        h^{2,0}(Y)\ge67m,\qquad b_2(Y)\ge372m+1 .
$$

The change from the [elliptic pole equations](cyclic-prym-elliptic-poles.md) is that one need not find an elliptic map, an elliptic differential or even a particular curve. The [global monodromy calculation](cyclic-prym-global.md) forces the part of the one-forms which matters to come from the correct elliptic curve. We do not know an extension passing (1) or (2).

## A field equation

For any separating coordinates $b_1,b_2,b_3$ of the frame field, write $\Omega=g\,db_1\wedge db_2\wedge db_3$. In (1) one seeks a finite list of triples of coefficients $a_j=(a_{ji})_{i=1}^3$ and $u_j=(u_{ji})_{i=1}^3$ in $F$, and one more triple $c$, with
$$
 \begin{aligned}
    \partial_i a_{jk}&=\partial_k a_{ji},&
           \sum_i\partial_i(g u_{ji})&=0,\\
          1&=\sum_{j,i}a_{ji}u_{ji}
                  +g^{-1}\sum_i\partial_i(g c_i).
 \end{aligned}                                                       \tag{3}
$$
Indeed take the one-form with coefficients $a_j$ and the two-form $\iota_{u_j}\Omega$. The last term is the coefficient of $d(\iota_c\Omega)$. One can even require $c=0$ if the list and field extension are free to change. This follows from necessity below.

### Necessity and arbitrary poles

If there is a certificate, the [fixed product identity](cyclic-prym-frame-product.md#the-field-test) and the [compact trace formula](cyclic-prym-elliptic-poles.md#necessity-from-compact-support) give
$$
                   \Omega=\sum_j (r_j)_*(\theta_j\wedge e_j^*\eta)
$$
for smooth projective threefolds mapping generically finitely by $r_j$ to $B$, with $\theta_j$ holomorphic two-forms and $e_j$ maps to $E\colon U^3=1+t^3$, $\eta=dt/U^2$. Take a common finite normal extension. Each trace becomes a sum over embeddings of the entire wedge, an equality of forms. They are closed since the varieties are smooth projective. This proves (1), including the assertion about $c$.

Suppose now (1) holds. Take a smooth projective model $Y$ of a common finite extension mapping to $B$. Shrink to a dense open $U_0$ on which the forms and primitives are regular. Their cohomological equality puts $[r^*\Omega]$ in the image of cup product on $H^1(U_0)\otimes H^2(U_0)$. This is an assertion in complex cohomology, by de Rham comparison. The image is the complexification of an image of rational mixed Hodge structures.

By strictness for weights, the class is already in the image of $W_1 H^1(U_0)\otimes W_2 H^2(U_0)$. Indeed it has weight at most three, and degree $i$ on the smooth open has weights at least $i$. The two bottom weights are precisely the images from $Y$. Here we use [Deligne, Théorie de Hodge II](https://www.numdam.org/item/PMIHES_1971__40__5_0/), Theorems 2.3.5 and 3.2.5 and Corollary 3.2.17. Cup product is compatible with these structures, also seen by multiplication of logarithmic complexes on a normal crossings compactification.

Take type $(3,0)$ in the bottom weight. The resulting products come from $H^{1,0}(Y)\otimes H^{2,0}(Y)$. Restriction to the open is injective on $H^{3,0}(Y)$, since its kernel comes from boundary Gysin maps, with both indices at least one. One may blow up the boundary first. Thus $r^*\Omega$ is a sum of products of holomorphic forms on $Y$. The same injectivity and nonvanishing under generically finite pullback prove $[\Omega]\ne0$ in $H^3(F)$.

Pair the sum with $r^*\bar\Omega$. Its pairing is nonzero by positivity, so for some $\alpha\in H^{1,0}(Y)$ and $\theta\in H^{2,0}(Y)$,
$$
                    \int_Y\alpha\wedge\theta\wedge r^*\bar\Omega\ne0. \tag{4}
$$
By conjugation and Serre duality this is exactly (2). In particular terms in (3) using only logarithmic differentials $df/f$ in the one-form slot, or their constant linear combinations, cannot suffice by themselves. If all the first classes come from a finite sum of copies of $\mathbb Q(-1)$ via such functions, the source of the cup map has weights at least four and strictness forces zero intersection with the bottom weight.

## Why the elliptic factor is forced

Write $A^t$ for pullback by the [compact evaluation correspondence](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic). The rotation of $T$ acts on the elliptic factor by $U\mapsto\omega U$, with $\omega$ a primitive cube root. Thus
$$
      A^t\colon V\to H^3(B)\otimes H^1(E),\qquad
       A^t\gamma_0=\mathrm{const}\cdot\Omega\otimes\bar\eta,
       \qquad \gamma_0=[T(2T^3+L)vx]_X .
$$
Here $L$ is the coefficient of $T^3$ in the fourfold equation. The constant is nonzero. Only $H^1(E)$ occurs because the rotation is trivial in other degrees of $E$.

Consider the rational map of Hodge structures
$$
 \begin{aligned}
  P\colon H^2(Y)\otimes V&\longrightarrow
                    \operatorname{Hom}(H^1(Y),H^1(E))(-3),\\
       P(\theta,v)(x)&=\sum_i\left(\int_Y x\smile\theta\smile r^*b_i\right)d_i,
                     \qquad A^t v=\sum_i b_i\otimes d_i .
 \end{aligned}                                                       \tag{5}
$$
The trace in degree six accounts for the twist. Put $\operatorname{im} P=T_0(-3)$. We claim that **the whole rational space $T_0$ has type $(0,0)$**. A complex map of type $(0,0)$ alone would not supply the needed rational maps.

### A width argument for the image

Spread the finite diagram of smooth projective varieties, maps and correspondences in (5) and specialize at an algebraic point of a connected smooth open, as in [the comparison argument](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member). Ranks and Hodge numbers of the image are unchanged. The image is a subvariation, by strictness and the flatness of the maps. It suffices to compute its Hodge–Tate degrees at a place above 37 over a common number field containing $\mathbb Q(\omega)$. The de Rham and étale comparison maps respect (5). We do not specialize the particular forms in (4).

Take the connected simultaneous algebraic monodromy group of the 37-adic representations in (5), including the Tate line, after a finite extension. Over $\mathbb C_{37}$ use its Hodge–Tate cocharacter with cohomological degrees. Pass to the reductive quotient acting faithfully on the semisimplified direct sum. We use the [global group and width argument](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction). One simple Lie ideal $\mathfrak s$ maps isomorphically onto the $\mathfrak{sl}_{186}$ acting on the two signs as standard and dual. It acts trivially on $H^1(Y)$ and $H^1(E)$ after semisimplification, since even the smallest positive width for it is two. Thus every simple constituent of the target in (5) is trivial on $\mathfrak s$.

On $H^2(Y)$ every simple constituent seeing $\mathfrak s$ is standard or dual on it, possibly with multiplicity from other factors. Its grading has to use all three degrees $0,1,2$. The remaining factors have width zero, since the projected traceless operator of $\mathfrak s$ already has width two. This argument uses only the Hodge range of $H^2$, in any dimension.

For a constituent of $H^2(Y)\otimes V$ to be trivial on $\mathfrak s$, the two factors must have opposite standard and dual actions. The resulting invariant contraction has **only degree three**. In detail, the traceless operators are opposite transposes, and their scalar shifts place the two ranges at $[0,2]$ and $[1,3]$. Opposite weights therefore add to three, with endpoints $0+3=2+1$, including on every multiplicity space. Tensor products of composition series give all constituents needed here. Degrees are additive on exact sequences of Hodge–Tate representations, so the image in (5) has only degree three without any semisimplicity hypothesis on $Y$. Untwisting and comparing proves the claim on $T_0$.

### Recovering a map on the same threefold

By (4), $P(\theta,\bar\gamma_0)$ is a nonzero complex map on $H^{1,0}(Y)$ with values in $\mathbb C\eta$. It is in the complex span of rational Hodge maps $H^1(Y)\to H^1(E)$, by the preceding claim. Use polarizations on the two weight-one spaces. The adjoints of the rational maps are rational Hodge maps. For some such adjoint $b\colon H^1(E)\to H^1(Y)$ one has
$$
                          P(\theta,\bar\gamma_0)(b\eta)\ne0 .
$$
Indeed, on type $(1,0)$ use the positive Hermitian forms of the polarizations. If all these compositions vanished, the nonzero map would kill its own Hermitian adjoint.

Multiply $b$ by a positive integer clearing integral denominators. The holomorphic one-form given by its value on $\eta$ has periods in the period lattice of $\eta$ on $E$. Integrating modulo that lattice gives a holomorphic map $e\colon Y\to E$, algebraic by projectivity, with $e^*\eta$ the indicated multiple of $b\eta$. Thus (4) holds with $e^*\eta$ in place of $\alpha$. The [elliptic pairing criterion](cyclic-prym-frame-mark.md#the-marked-cubic-criterion) now gives the certificate. Equivalently use the graph of $(r,e)$ on $B\times E$ and the compact identity for $\gamma_0$. This proves sufficiency.

## Counting the contributing directions

Let $K=\mathbb Q(\omega)$. The image $T_0$ is a $K$-space by postcomposition with the elliptic rotation, since (5) intertwines that rotation with its action on $V$. Put $m'=\dim_K T_0$. The partial map
$$
             H^2(Y)\longrightarrow \operatorname{Hom}_K(V,T_0)(-3)    \tag{6}
$$
is surjective. Here is one way to check this without assuming that rational Hodge substructures are algebraic.

Use the same simultaneous group after specialization. In characteristic zero take a Levi subgroup to lift $\mathfrak s$ back into the original Lie algebra. Its action on $T_0$ is trivial, since restriction to the semisimple Lie algebra is completely reducible and all composition factors are trivial there. Split the $K$-actions into the two signs. The target of (6) is now a sum of the two nonisomorphic simple dual-sign modules $(V^\pm)^\vee$, tensored respectively with $T_0^\pm$ on which $\mathfrak s$ acts trivially. Any submodule must have this form with smaller or equal multiplicity spaces. Evaluation of the image on $V$ spans all of $T_0$ by definition of (5). Hence neither multiplicity space can be smaller. This is a rank assertion and transfers back by comparison and transport.

As a rational Hodge structure the target is $V(1)^{\oplus m'}$. Indeed, after choosing a $K$-basis of $T_0$ use the field trace to identify $\operatorname{Hom}_K(V,K)$ with $V^\vee$, and use the weight-four pairing on $V$. The surjection splits by polarization. Evaluating (6) on $\bar\gamma_0$ maps $H^{2,0}(Y)$ onto the $\omega$-part of $T_0$ over $\mathbb C$, of dimension $m'$, by the Hodge type and sign of $\bar\gamma_0$. This part injects on restriction to $H^{1,0}(Y)$ since the maps respect types and the $\omega$ output line on $E$ is holomorphic. By (5) this gives precisely the rank $m$ of (4), hence of (2). So $m=m'$.

Finally (6) kills ample divisor classes. Include the ample line bundle in the spread diagram. Its class spans a Tate line, so the image under (6) would be fixed by $\mathfrak s$ at the chosen prime, whereas the target has no fixed vectors. This proves the extra dimension in the bound on $b_2$.

## Verification and open step

The inputs to this proof are the [frame replay](cyclic-prym-frame-product.md#replay), the [elliptic calculation](cyclic-prym-elliptic-poles.md#replay) and the [global group](cyclic-prym-global.md#verification). The comparison, mixed Hodge and contraction arguments require mathematical review. No Lean result is asserted. Prepared with OpenAI Codex assistance.

One can try (3) directly, or compute (2) on a cover given by its direct-image sheaves. The latter test uses the whole $H^1(\mathcal O)$ at once. Alternatively one can search for [any algebraic period](cyclic-prym-algebraic-periods.md) on a pencil of surfaces.
