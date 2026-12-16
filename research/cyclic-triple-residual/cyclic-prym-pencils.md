# Smooth fibers of arbitrary pencils at the fixed coefficient

**Result for review.** At $k=5/7$ take the [moving coordinates](cyclic-prym-moving.md), keeping the twist independent. On a smooth projective model of this ambient fourfold, take **any rational map to a curve**. Resolve it and let $i$ be the inclusion of a smooth fiber. For every rational algebraic correspondence $A$ of bidegree $(0,0)$ from the resolved fourfold to the protected $X$,
$$
                      \pi_V A i_* H^{2,0}(\text{fiber})=0 .              \tag{1}
$$
Here $\pi_V$ is the rational projector of the [projected rank theorem](cyclic-prym-single.md#the-projected-rank). This holds on individual components of a disconnected smooth fiber. The curve can have genus zero. No equivariance of the pencil or correspondence is required.

In particular for any morphism $\phi\colon E\times E\times\Sigma\to E$, consider the translates
$$
                       e_\xi=\phi(E_0,E_*,C,B)+T,
                             \qquad T\in E .
$$
For all but finitely many $T$, (1) applies to these incidences, including the translates of $e_\xi=E_\infty-e_N$. The conclusion concerns the Gysin map followed by a correspondence on the ambient fourfold. It leaves open special fibers with singularities and correspondences directly from a fiber which need not factor this way. The proof was prepared with OpenAI Codex assistance.

## The ambient fourfold

Write $\Sigma\colon C^6+B^6=1$ for the smooth projective Fermat curve and $E_\xi$ for the smooth projective model of $\xi^6=a^2(a+1/4)$. On the fourfold $\mathcal Y$ take
$$
\begin{aligned}
 c&=t C,\qquad d=t B,\qquad n=t^6,\\
 p&=r^6+k\big((r^3+r^2)cd+rd^3\big)+ak^2(r^3+rd+cd)^2,\\
 z^6&=p^2-4p^3-4n+18np-27n^2 .
\end{aligned}
$$
Here $t$ is the sixth root called $\pi$ in the moving coordinates. The base is $\Sigma\times E_\xi$. The surfaces over its general points are the [shape surfaces](cyclic-prym-shape.md#a-uniform-surface-calculation). In particular their geometric integrality gives integrality of the fourfold over the indicated open. Use a smooth projective model with morphism to the base, equivariant for $z\mapsto\zeta z$ with $\zeta$ a primitive sixth root.

We claim **every rational algebraic correspondence of bidegree $(1,1)$ from $\mathcal Y$ to $X$ has zero projected image on holomorphic two-forms**. Indeed for the characters $\zeta^{-j}$ with $j=1,2,3$, restriction
$$
                   H^{2,0}(\mathcal Y)_{-j}
                     \longrightarrow H^{2,0}(S)_{-j}
$$
to one general surface $S$ is injective. This extends the [threefold argument](cyclic-prym-shape.md#from-a-surface-to-a-threefold) by one base dimension. A form vanishing on one fiber restricts to zero on all smooth fibers over a connected smooth open, since its cohomology class restricts to a flat section and the fibers are projective. Its component in base degree one is then a section of the tensor product of the pulled-back base cotangent bundle with the relative cotangent bundle. This is the middle quotient in the filtration of two-forms for a smooth morphism. Restricted to each fiber this component vanishes, since the shape calculation gives $H^{1,0}(S)_{-j}=0$. The remaining form lies in the pullback of the bundle of base two-forms. Its coefficients are constant on complete connected fibers and cannot have nontrivial $z$ character. This proves injectivity.

Thus the three eigenspaces have dimensions at most $1,7,19$ respectively. The invariant space has dimension ten. The quotient has function field that of a rational plane with coordinates $r,t$ times $\Sigma\times E_\xi$, and invariant holomorphic forms descend by trace. The product formula gives the stated dimension since the genera are ten and one.

For clarity, project the output of a rational correspondence to $V$ and precompose with each rational projector to a $z$ character together with its inverse, counting a self-inverse character once. These are rational algebraic projectors. Each resulting image on holomorphic two-forms must have dimension zero or 67 by the projected rank theorem. This excludes the trivial and order-two characters. For either remaining pair let $A_0$ be the resulting map, $b$ the square of the $z$ rotation, and $g$ the order-three $T$-coordinate rotation on $X$, acting by cohomological pullbacks. As in the shape calculation, use the two rational correspondences
$$
                  \frac13\sum_{n=0}^2 g^{-\delta n} A_0 b^n,
                            \qquad \delta=\pm1 .
$$
They add up to $A_0$ and each sends the two input characters to distinct output signs. One of the two inputs has dimension at most seven. A nonzero projected image would require both output dimensions 41 and 26. This proves the claim.

The claim is birationally invariant by pullback of holomorphic two-forms on smooth projective models and composition of correspondences via a common resolution. It also holds on any smooth projective fourfold dominated generically finitely by $\mathcal Y$. Indeed precompose a proposed correspondence with pushforward along the generically finite map, resolving it first. On pullbacks of holomorphic forms this pushforward multiplies by the degree. In particular the same claim holds on forgetting $t$ and retaining $c,d$ and both radicals.

## Global invariant cycles for a pencil

Let $M$ be any smooth projective fourfold satisfying the claim, and resolve a dominant rational map from it to a smooth projective curve. By birational invariance we may keep the notation $M$ for the resolution. For the inclusion $i\colon F\hookrightarrow M$ of a smooth fiber, one has
$$
                 i_*H^{2,0}(F)=[F]\smile H^{2,0}(M).                  \tag{2}
$$
To see this, work over a connected open of the curve containing the given value on which the map is smooth. The global invariant cycle theorem ([Deligne, Théorie de Hodge II, Theorem 4.1.1](https://www.numdam.org/item/PMIHES_1971__40__5_0/)) identifies the monodromy invariants in $H^2(F)$ with the image from the smooth projective compactification $M$ of this family. Their $(2,0)$ part is $I=i^*H^{2,0}(M)$ by strictness. The theorem can also be applied after Stein factorization, taking invariants for the permutation of the connected components.

Let $L$ be the restriction of an ample class from $M$. Hard Lefschetz identifies $H^2(F)$ with $H^4(F)$ by cup product with $L$, compatibly with monodromy. Consequently
$$
                          i^* H^{1,3}(M)\subseteq L\smile\bar I .
$$
The Hermitian pairing on $H^{2,0}(F)$ by integrating against $L$ and the conjugate form is definite up to sign. By duality the orthogonal complement of $I$ maps to zero by $i_*$. On $I$ the projection formula gives (2). This uses the full smooth fiber, so it applies to a form on any one component extended by zero on the others.

Now $A\circ([F]\smile -)$ is itself a rational algebraic correspondence of bidegree $(1,1)$ from $M$ to $X$. Apply the ambient claim to this **whole composition**. In particular the character projectors used to prove that claim act before multiplication by $[F]$. This proves (1).

For the translates take $M$ birational to $\mathcal Y$ and use the map $e_\xi-\phi(E_0,E_*,C,B)$ to $E$, with the [elliptic coordinates](cyclic-prym-elliptic.md#coefficient-coordinates) at $q=t^2$. The map is nonconstant since at general fixed $p,t,z,C,B$ the point $e_\xi$ varies on the finite cover obtained by solving the degree-six equation in $r$. By generic smoothness and properness only finitely many fibers of the resolved map need to be omitted. After removing finitely many further values, no boundary component is a fiber component, so the smooth projective fibers give models of the stated incidences.

## Verification

The surface dimensions and the algebraic projector argument use the [shape verification](cyclic-prym-shape.md#verification) and [projected rank theorem](cyclic-prym-single.md#the-projected-rank). The extension to a base of dimension two and the proof of (2) are geometric. There is no further numerical test.
