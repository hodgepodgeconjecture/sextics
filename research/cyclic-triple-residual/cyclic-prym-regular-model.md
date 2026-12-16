# The special pairing must see the entire protected pair on a regular model

**Result for review at five.** In the arithmetic setting of the [plane test](cyclic-prym-planes.md#testing-a-threefold-without-lifting-divisors), suppose $\mathcal M$ is regular, projective and flat over the valuation ring of a finite extension of $\mathbb Q_5$, with relative dimension three and a morphism $f$ to the smooth model of the protected $X$. Use geometric fibers, rational $\ell$-adic cohomology for $\ell\ne5$, and the special cycle $\sum n_i M_i$. Write
$$
        P_0(z)(a)=\sum_i n_i\int_{M_i} z|_{M_i}\cup f_i^*a,
        \qquad z\in H^2(M_0)(-1),\qquad a\in H^4(X_0).
$$
Identify the output with a class in $H^4(X_0)$ by the perfect pairing. No smoothness assumption is made on the individual special components.

If the generic Gysin has nonzero protected projection, then
$$
                      V_0\subset \operatorname{im} P_0 .             \tag{1}
$$
The containment holds without projecting the image. In particular all **372** dimensions are required even in the paired test. Conversely any nonzero protected projection in this image suffices by the plane test. On a simple normal crossings model this statement is expressed entirely by classes on the components agreeing on every pairwise intersection. They are cohomology classes. We do not assume they are represented by divisors.

The hypothesis and conclusion apply to any regular projective model as above of a smooth alteration of a contributing support, provided the morphism to $\mathcal X$ extends. In fact a dominant generically finite pullback of smooth proper varieties preserves detection by trace. One can also use the closure of a rational graph, since the pullback of a holomorphic two-form extends on a smooth complete source and exceptional images of dimension at most two do not contribute to type $(3,1)$.

## Lifting before specialization

Let $L$ be the local field and $L^{\rm nr}$ its maximal unramified extension. The generic fiber $M$ is smooth by regularity in characteristic zero. Its Gysin image contains $V$ by the [full image theorem](cyclic-prym-centralizer.md#removing-every-other-character-at-the-same-prime) via comparison. There is a Galois-equivariant right inverse on $V$ after a finite extension for the data. Take the orthogonal complement of the kernel in the preimage of $V$ for a polarization of $H^2(M)$. This uses cup product, the hyperplane class and linear inverses. Nondegeneracy follows by comparison. For a model already defined over $L$, the hyperplane class can be taken over $L$ and the rational pair projector is defined there. Thus these operations give the splitting over $L$ with no ramification change to the model. If the geometric generic fiber has several components, use the direct sum polarization.

The special Fermat diagonal character lines spanning $V_0$ are Frobenius eigenlines after finite residue extension and extending coefficients. By smooth proper comparison choose a corresponding geometric generic eigenvector $a$, of weight four, fixed by inertia. The right inverse gives a preimage $b\in H^2(M_{\overline L})(-1)$ fixed by inertia with the same eigenvalue. By Hochschild–Serre it lifts to a generalized eigenvector in $H^2(M_{L^{\rm nr}})(-1)$. Indeed inertia has $\ell$-cohomological dimension one, and degree-one inertia cohomology on $H^1$ is finite dimensional by the wild and tame inertia sequence. Hence the surjection onto the inertia invariants is a surjection of finite-dimensional Frobenius modules.

Use the strict henselization of the valuation ring. The obstruction to extending this lifted class across $M_0$ is in
$$
               H^3_{M_0}(\mathcal M)(-1)
                            = H^5(M_0)^\vee(-5) .                     \tag{2}
$$
For clarity embed $\mathcal M$ in $\mathbb P^N$ over the trait. The immersion is regular since source and target are regular, with codimension $N-3$. Absolute purity followed by purity for the special fiber of projective space gives
$$
 \begin{aligned}
       H^3_{M_0}(\mathcal M)(-1)
          &=H^{2N-3}_{M_0}(\mathbb P^N_{\rm trait})(N-4)\\
          &=H^{2N-5}_{M_0}(\mathbb P^N_{\rm special})(N-5).
 \end{aligned}
$$
Duality in the smooth special projective space gives (2). Properness implies weights at most five on $H^5(M_0)$, so (2) has weights at least five. Therefore the obstruction is zero.

The extension restricts on $M_0$ to a class $z$ specializing to $b$. The [proper trace with multiplicities](cyclic-prym-planes.md#compatible-classes-and-the-trace) shows that $P_0(z)$ is exactly the special vector corresponding to $a$. Its regularity hypothesis holds here since the total space is regular and each reduced component is generically smooth. This proves (1). On a simple normal crossings special fiber the compatible description follows by the pure-row spectral sequence in the plane test.

## Correspondences from a surface, with a boundary correction

There is a version for the [lifting of configurations on a surface open](cyclic-prym-line-trace.md#projecting-before-a-proposed-lift). Let $\mathcal B$ be regular projective and flat of relative dimension two over the trait, and let $\Gamma_\eta$ be a rational cycle of codimension three on $B_\eta\times X_\eta$. Form its closure by closing the individual cycles and use the **entire** special cycle $\Gamma_0$, with multiplicities. It may be reducible. Write
$$
          P_{\Gamma_0}\colon H^2(B_0)(-1)\longrightarrow H^4(X_0)
$$
for the action by cap product and trace, defined also for singular $B_0$. Thus its pairing with $a$ is the integral of the two pulled-back classes over the fundamental cycle of $\Gamma_0$. A proper flat curve family with a map to $X$ on an open of $\mathcal B$ gives a cycle there by proper pushforward. Its special cycle on that open is the corresponding pushforward of the special family, by specialization of proper pushforward.

If $\Gamma_\eta$ has nonzero protected cylinder, then
$$
                 V_0\subset\operatorname{im}P_{\Gamma_0}.             \tag{3}
$$
In fact each class of $V_0$ has a preimage $z$ with **zero integral over every specialization of a generic divisor** on $B$. To prove this choose the generic preimage by the transposed correspondence divided by the nonzero self scalar in the [intersection theorem](cyclic-prym-intersections.md#why-these-three-numbers-suffice). It is orthogonal to all geometric generic divisor classes, since the correspondence takes them to algebraic classes with zero projection to $V$. As in (2) its lift from the maximal unramified field extends over $\mathcal B$, since now
$$
                H^3_{B_0}(\mathcal B)(-1)=H^3(B_0)^\vee(-4)
$$
has weights at least five. For the unramified step one may treat Frobenius eigenvectors separately and then take their linear combinations.

The trace calculation for $\Gamma_0$ uses the restrictions of this extended class and the ambient class to the closure of each cycle. The trace formula applies even for a singular closure. Normalize it, which is finite over the closure since the trait is excellent. The normalization is regular at the generic point of each special component by normality and the codimension-one condition. It is flat since the uniformizer remains a nonzero divisor. Its fundamental cycles push to those of the closure on the generic and special fibers. For the latter assertion use the projection formula for the Cartier divisor of the uniformizer. Thus the trace formula applies on the normalization and gives the asserted formula on the closure. The same argument with each generic divisor on $B$, after finite extension as needed, proves zero integral over its specialization. In relative dimension one the trace proof is identical, using one regular parameter on the reduced special component.

### What can be lost by keeping just the special families

Let $G$ be the sum of the terms in $\Gamma_0$ dominating surface components of $B_0$. For example if the original open is dense on each special component and the family there is flat, these are the closures of its special families with their multiplicities. Terms over points vanish on $H^2(B_0)$. Let $C_1,\ldots,C_r$ be the distinct curves over which the other terms of $\Gamma_0-G$ lie. There are fixed classes $S_i\in H^4(X_0)$, geometric surface cycles with twists understood, such that
$$
              P_{\Gamma_0}(z)=P_G(z)+\sum_i\left(\int_{C_i}z\right)S_i .
                                                                        \tag{4}
$$
Indeed the top cohomology of each reduced irreducible $C_i$ is a line generated by a smooth point. Evaluate that class by a general smooth point where the relevant cycles are flat. This gives the surface classes of the fibers, pushed to $X_0$ with their multiplicities. This proof does not require those curves to be smooth everywhere.

Here is a bound involving only curves and intersection numbers on the base. Ignore Tate twists for the linear dimensions. In the dual of $H^2(B_0)$ let $R$ be the span of the $C_i$ and $L$ the span of specializations of generic divisors. Write $D\subset H^2(B_0)$ for the span of the Chern classes of the vertical components of $\mathcal B$ restricted to $B_0$. They are Cartier on the regular model. We have $L\subset D^\perp$ since the vertical line bundles are generically trivial. Set
$$
      d=\dim\big((R\cap D^\perp)/(R\cap L)\big).
$$
Then
$$
             \boxed{\quad
             \dim (V_0\cap\operatorname{im}P_G)\ \ge\ 372-d .
                   \quad}                                            \tag{5}
$$
For this statement one may replace $L,D$ by any known subspaces thereof. To prove it, take the preimages $z$ of (3) linearly on $V_0$. Their functionals on $R$ kill $R\cap L$. Adding a class from $D$ does not change $P_{\Gamma_0}(z)$ by the same trace formula, because its generic restriction is zero. Modulo these corrections the space of possible functionals on $R$ has dimension at most
$$
                \dim R-\dim(R\cap L)-\operatorname{rank}(R\to D^\vee)=d .
$$
On a subspace of codimension at most $d$ all boundary integrals can therefore be made zero. Equations (3) and (4) prove (5).

In particular the main cycle alone must hit every protected direction if the bad curves are contained in the span of specializations of generic divisors after imposing orthogonality to the vertical components. This holds if there are no curve terms, or if each such curve lifts as a divisor, even after finite extension. For instance a relative smooth compactification with horizontal boundary divisors each having geometrically irreducible special fiber suffices when all curve terms are in that boundary. It is enough that each resulting specialization be a nonzero multiple of the corresponding curve. Alternatively, if the $S_i$ all have zero protected projection, then $\pi_V P_G$ is surjective by (4), independently of $d$.

The argument for (3) requires a relative proper model. An isolated compactification of the special open alone does not supply this hypothesis. Regularity of the entire model is used in the purity step. If a projective flat model has smooth geometric special fiber, then it is smooth over the trait by openness of smoothness and properness, which supplies the required regularity. Without a boundary condition, (4) explains why a change of closure before and after specialization cannot automatically be discarded. A boundary surface in characteristic five could have nonzero protected projection even though algebraic classes on the protected characteristic-zero fourfold have none.

## A rational positive form at five

For a smooth proper surface base we can control the self scalar even with many boundary curves. We use the following elementary property of the Fermat reduction. All primitive degree-four cohomology is generated by planes over $\mathbb F_{25}$ and their rational span, modulo its cohomological relations, is **positive definite** for intersection.

Indeed the planes of maximal isotropic vector subspaces for the six-dimensional Hermitian form lie on $X_0$. Use their classes $p_L=[L]-H^2/6$, where $H$ is the hyperplane class. At a fixed plane, the counts of planes meeting it in vector dimension $i$ are
$$
      n_i={3\brack i}_{25}\,5^{(3-i)^2},\qquad
             (n_0,n_1,n_2,n_3)=(1953125,406875,3255,1).
$$
Choose the common subspace and pass to its orthogonal quotient. The remaining maximal isotropic space must be transverse to the prescribed one. In a hyperbolic basis such complements are graphs of skew-Hermitian matrices of size $3-i$. There are five choices on each diagonal and 25 per off-diagonal pair. This also counts the original plane at $i=3$.

The Gram matrix $G_P$ has entries $-(-5)^i/6$ by the [plane intersection formula](cyclic-prym-planes.md#the-signed-test-cycle). Consequently
$$
       \frac{(\operatorname{tr} G_P)^2}{\operatorname{tr}(G_P^2)}
           =\frac{(\sum n_i)5^6}{\sum n_i 25^i}=2605 .
$$
The primitive Betti dimension is exactly 2605, by smooth proper comparison and the Fermat box count in degrees $0,6,12,18,24$. Thus this real symmetric matrix has rank at most 2605. By Cauchy–Schwarz on its nonzero eigenvalues the rank is at least the displayed ratio, with equality only when all the nonzero eigenvalues are equal. Their common value is positive by the trace. This proves generation and definiteness. The rational protected projector preserves the resulting rational structure, since the diagonal group permutes the planes.

## Two consequences for smooth surface models

Assume now that $\mathcal B$ is smooth and projective over the valuation ring.

* If the generic cylinder contributes, the geometric Picard numbers satisfy
  $$
                      \rho(B_0)-\rho(B_{\overline\eta})\ge372.          \tag{6}
  $$
  Indeed $P_{\Gamma_0}^{\mathsf t}$ carries $V_0$ into divisor classes by plane generation. After smooth proper comparison its restriction is the specialization of the generic transpose, by compatibility of specialization with correspondences. These 372 classes are independent and orthogonal to the entire specialized generic divisor space by the [intersection theorem](cyclic-prym-intersections.md#why-these-three-numbers-suffice). The generic divisor space specializes injectively with nondegenerate pairing by the surface index theorem and comparison. This proves (6).
* Suppose the main cycle $G$ has a known self scalar on $V_0$,
  $$
                    \pi_V P_G P_G^{\mathsf t}|_{V_0}=-m_0 I .
  $$
  If the rank of $(P_{\Gamma_0}-P_G)^{\mathsf t}$ on $V_0$ is strictly below 372, then the [generic self scalar](cyclic-prym-intersections.md#an-integer-intersection-test-for-a-family-of-curves) satisfies $m(\Gamma_\eta)=m_0$. In particular **371 or fewer boundary curves suffice** regardless of whether they lift, by (4). To prove this choose a nonzero rational vector $a$ in the kernel of that difference. Such a vector exists by the rational plane structure, since the transposes take algebraic classes to rational divisor classes and these inject into cohomology after extending coefficients from the Néron–Severi group. Compare the squares of $P_{\Gamma_0}^{\mathsf t}a$ and $P_G^{\mathsf t}a$. The first is $-m(\Gamma_\eta)a^2$ by smooth specialization. The second is $-m_0 a^2$. They agree, and $a^2>0$ by the plane calculation.

Thus a positive known special self scalar under the last rank condition is sufficient for a certificate independently of any coherent trace calculation. For instance taking the six translates over one parameter surface by the group fixing $V_0$ multiplies a given self scalar by 36 on the pair, since the group sum acts as six there.

The [arithmetic replay](cyclic_prym_regular_model.py) uses only Python and checks the plane counts, the Gram ratio and the Betti dimension. The cohomological arguments require separate review. Prepared with OpenAI Codex assistance. No Lean verification is claimed.
