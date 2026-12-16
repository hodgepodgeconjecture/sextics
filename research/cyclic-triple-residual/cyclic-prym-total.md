# A total boundary test for the Prym family

Continue the [parabolic calculation](cyclic-prym-parabolic.md) and the [compact inverse](cyclic-prym-boundary.md#the-entire-compact-part). This is a mathematical proof for review prepared with OpenAI Codex assistance. The certificate remains open.

The test uses the **total threefolds** swept out by the boundary surfaces as $a$ varies on the $\xi$ cover. A single nonzero value of a map on their degree-two cohomology suffices. One can test a component directly without first finding a Gysin relation on the individual fibers. Equivalently one can test a rank-one local system on the open in the four coordinates $(r,c,d,a)$.

## Setup and statement

Work over $K=\mathbb C(\alpha,\beta)$. The same argument works over $\mathbb C(k)$ for the [original one-parameter line](cyclic-prym-line.md) and over $\mathbb C(\alpha,\beta,\gamma)$ for the [graph family](cyclic-prym-graphs.md). In these two cases the constant coefficient of the cubic is one. The leading coefficient is always $c^6+d^6$. Take a [principal open as in (5)](cyclic-prym-boundary.md#the-entire-compact-part) and spread it over an affine open $S$ of the $a$-line avoiding $0,-1/4,\infty$. We may shrink $S$ to have all the smooth families, projective models and relative normal crossings boundaries used below. Write
$$
 C\longrightarrow S,\qquad \xi^6=a^2(a+1/4),\qquad
 U=Z^\circ_C\ \overset{j}{\hookrightarrow}\ P=\bar Z_C .
$$
Thus $P$ is smooth projective over $C$. The open $U$ is the full inverse image of a principal open $O$ in $\mathbb A^3_{r,c,d}\times S$ by adjoining $\xi$ and $z$ with $z^6=\Delta$. The leading and constant coefficients of the cubic and $\Delta$ are units on $O$. In particular $U$ is smooth affine of dimension four. Write $i\colon D\to P$ for the disjoint union of the smooth boundary components mapping into $P$, using normalization to separate branches. The fibers over $C$ are surfaces. Write $Y_C$ for the total auxiliary sextic family, of dimension five.

Use the following pullback characters, with $\zeta=\exp(2\pi i/6)$ and $H$ as in the parabolic calculation.

* The subscript $\mathsf z$ requires eigenvalues $\zeta,\zeta^{-1}$ for the generators multiplying $z,\xi$ by $\zeta$, respectively.
* The subscript $\mathsf y$ requires $H$-invariance and eigenvalues $\zeta^4,\zeta^{-1}$ for the generators multiplying $R,\xi$ by $\zeta$, respectively.

Use equivariant models for the finite actions. All displayed cohomology groups of total spaces are over $K$ in algebraic de Rham cohomology. We compute by spreading over a smooth open of the coefficient plane and using Betti comparison on general complex fibers. In particular $W_kH^k$ of a smooth space is the image from a smooth projective compactification. Put
$$
 Q=\operatorname{im}\big(H_c^5(Y_C)_{\mathsf y}\longrightarrow H^5(Y_C)_{\mathsf y}\big)
   =\mathcal T(\mathcal X),\qquad
 I=\operatorname{im}\partial\ \cap\ Q
$$
using the parabolic identification inside $\mathcal V/\delta\mathcal V$ and the [connecting map (6)](cyclic-prym-boundary.md#sufficiency-of-a-nonzero-intersection) for this open.

On the [completed curve graph](cyclic-prym-boundary.md#mapping-the-variation-into-the-open-threefold) over $C$ write $\pi,e,\phi$ for the maps to $P,Y_C$ and the fixed elliptic curve. Use its fixed differential $\eta$ and the opposite class $\bar\eta$. Define
$$
 \bar F(\lambda)=\pi_*(e^*\lambda\smile\phi^*\eta),\qquad
 F=j^*\bar F,\qquad
 G(t)=e_*(\pi^*t\smile\phi^*\bar\eta).
$$
Here $\bar F$ goes from degree five on $Y_C$ to degree four on $P$, and $G$ goes in the reverse direction. The graph is smooth and projective over $C$, with its proper curve family unchanged over $U$. The characters match by the same deck actions as on the individual fibers.

We will prove
$$
 \boxed{\quad I=G\,i_*\big(W_2H^2(D)_{\mathsf z}\big),\qquad
 0\longrightarrow I\longrightarrow Q
 \xrightarrow{\ F\ } W_4H^4(U)_{\mathsf z}\longrightarrow0 .\quad}
 \tag{1}
$$
In particular any degree-two class on a smooth projective compactification of $D$ can be tried, by restriction and projection to the specified character. There is no requirement that its Gysin image vanish fiber by fiber. The test is nonvanishing **after** applying $G$.

Both $I$ and $Q$ are stable under the coefficient derivatives. By simplicity, $I$ is zero or all of $Q$, of dimension 186. Consequently the principal open passes (6) exactly when $W_4H^4(U)_{\mathsf z}=0$. Otherwise this group has dimension 186. This dichotomy concerns the indicated generic families. It asserts no such dichotomy for the single protected member.

## The inverse on total cohomology

First,
$$
 G\bar F=\kappa\,\mathrm{id}\quad\text{on } H^5(Y_C)_{\mathsf y},
 \qquad \kappa=6\cdot36\int\bar\eta\wedge\eta\ne0
 \tag{2}
$$
in Betti normalization. Indeed Leray places the source entirely in base degree one by the nontrivial $R$ character and weak Lefschetz on the fibers. The two operations preserve the Leray filtration. On its degree-one term their composition is induced by the corresponding fiber composition on $\mathcal V$. This is $\kappa\,\mathrm{id}$ by (5) and its proof, since composing with the injective fiber map $\Phi$ gives $\kappa\Phi$. There is no base degree two on the affine curve.

The key other composition is
$$
 F G(t)=\kappa\,j^*t\qquad (t\in W_4 H^4(P)_{\mathsf z}).
 \tag{3}
$$
This requires a total calculation. The class $t$ need not have Leray degree one. On the graph set $\theta=\pi^*t\smile\phi^*\bar\eta$. It is invariant under $z\mapsto\zeta z$ and belongs to $W_5$. On the part over $U$ with $w$ finite and nonzero, $e$ is the finite étale degree-six $z$ cover of an open of $Y_C$. As in the fiber calculation, the chart is recovered by setting $v=1$ and dividing by the indicated powers of $w$. Its finiteness makes it closed in the inverse image of that open, where it is also dense. Thus no further points of the completion occur above this open. The sum over the six deck transformations gives
$$
                        e^*G(t)=6\theta
$$
there.

On the whole curve family over $U$ the discrepancy lies in $W_5$, is $z$-invariant and is supported on the two disjoint smooth divisors at $w=0,\infty$. By localization, strictness for weights and finite averaging it comes from $W_3H^3$ of their $z$-quotients, with the Gysin twist. Both groups vanish.

* At zero the quotient is open in $\mathbb A^3\times C'$, where $C'$ over $C$ has $R^6=1+a\beta^2$. We have removed the possible zero of this right hand side. For the line and graph family replace it by the constant one.
* At infinity, with $\gamma=R/w^3$, we have $\gamma^6=c^6+d^6\ne0$. Using $c/\gamma,d/\gamma$ gives an open of
$$
       \mathbb A^1\times\mathbb G_m\times
       \{c_1^6+c_2^6=1\}\times C .
$$

Take product compactifications by projective spaces and smooth projective curves. Every degree-three Künneth summand has a degree-two factor, since there are at most two factors with degree-one cohomology and the projective spaces have no degree-three cohomology. Each degree-two factor is generated by a hyperplane or a point at the boundary, componentwise if needed. Its restriction vanishes. The image of degree three from a smooth projective compactification is precisely $W_3$, proving the assertion also on the smaller opens.

It follows that $e^*G(t)=6\theta$ over all of $U$. Cup with $\phi^*\eta$ on the right and integrate over the curve fibers of $\pi$. The elliptic map has degree 36 on each such fiber. The projection formula gives (3).

## Proof of the two identities in (1)

The compact-support argument in the [weight-four calculation](cyclic-prym-parabolic.md#connecting-values-in-weight-four) gives $Q=W_5H^5(Y_C)_{\mathsf y}$. In fact $H^3(Y_C)$ vanishes in the $R$ character and its conjugate, so the restriction kernel in middle degree on a smooth projective compactification contains the nonprimitive part in these characters. The primitive pairing argument there applies to every extended class.

The weight shifts of $\bar F,G$ are $-1,+1$, respectively. Cup with an elliptic class adds one, $\pi_*$ lowers weight by two, and $e_*$ preserves weight since the two total spaces have equal dimension. Consequently $G(W_4H^4(P)_{\mathsf z})\subseteq Q$ and $F(Q)\subseteq W_4H^4(U)_{\mathsf z}$. Also $j^*W_4H^4(P)=W_4H^4(U)$ by taking a common smooth projective compactification. Now (3) gives surjectivity of $F$ on these groups.

To compute its kernel, each affine threefold fiber of $U\to C$ has vanishing ordinary cohomology in degree four. Thus Leray gives
$$
 H^4(U)_{\mathsf z}=H^1(S,\mathcal H_\zeta\otimes\mathcal L),
 \qquad
 H^5(Y_C)_{\mathsf y}=H^1(S,\mathcal V\otimes\mathcal L).
$$
The $\xi$ character gives exactly the indicated twist. Under these identifications $F$ is induced by the fiber map $\Phi$, which identifies $\mathcal V$ with $W_3\mathcal H_\zeta$. The long exact sequence on $S$ for the quotient $\mathcal B_\zeta$ therefore identifies the kernel with the connecting image. This agrees inside $\mathcal V/\delta\mathcal V$ with $\operatorname{im}\partial$ of (6). Indeed a rational horizontal boundary vector is regular wherever the connection is smooth, since a pole would give a nonzero higher pole in its derivative. It lifts to a regular section of the middle bundle on the affine curve. Differentiating that lift computes the connecting map, and the degree-one group for $\mathcal V\otimes\mathcal L$ injects into the rational quotient. Intersecting with $Q$ gives $I$.

Finally,
$$
 \ker\big(j^*\mid W_4H^4(P)\big)=i_*W_2H^2(D).
 \tag{4}
$$
Take a smooth projective compactification of $P$ with the complement of $U$ a simple normal crossings divisor, keeping the pair over $C$ unchanged. A class on the left extends in degree four to the compactification and vanishes on $U$. The normal crossings weight sequence expresses this kernel on the compactification as the sum of Gysin images from degree two of its boundary components. Here the only differential entering the pure degree-four term is the first Gysin differential, by degeneration at the second page. See [Deligne, Théorie de Hodge II, §§3.2.4–5 and 3.2.17](https://www.numdam.org/item/PMIHES_1971__40__5_0/). Restrict to $P$. Components disjoint from $P$ contribute zero and the others give the indicated classes on $D$. The reverse inclusion follows by localization and the weight shift.

For $h\in W_2H^2(D)_{\mathsf z}$, equation (3) gives $F G i_* h=0$. Thus $G i_* h$ belongs to $I$. Conversely if $\lambda\in I$, then $\bar F(\lambda)$ lies on the left of (4). Choose a preimage $h$ there and project it to the $\mathsf z$ character. By (2) we have $G i_*h=\kappa\lambda$. This proves (1).

The identities used here are identities of algebraic cohomology maps, with the constant elliptic classes taken over $\mathbb C$. Choose all resolutions and compactifications over the parameter field and spread them with the maps and their boundaries over a common smooth coefficient open. The images giving the bottom weights commute with comparison there. This proves the identities over $K$ from the calculations on general complex fibers. Equivalently a rank may be computed at the geometric generic point, since extension of scalars preserves it. A test on a single special coefficient without such a spread gives no generic conclusion.

## Two ways to use the test

For the **dual test** write $k\colon D\hookrightarrow\widehat D$ for a smooth projective compactification. Choose the inverse characters $\mathsf y^\vee,\mathsf z^\vee$. The test succeeds exactly when the following map is nonzero.
$$
 H_c^5(Y_C)_{\mathsf y^\vee}\longrightarrow H^4(\widehat D)_{\mathsf z^\vee},
 \qquad b\longmapsto
 k_! i^*\pi_*\big(\phi^*\bar\eta\smile e^*b\big).
 \tag{5}
$$
Use an equivariant compactification. Properness of $e$ and $i$ permits the compactly supported pullbacks, and $k_!$ extends compact supports to the projective variety $\widehat D$. Indeed pairing (5) with $h_0\in H^2(\widehat D)_{\mathsf z}$ gives
$$
 \int_{\widehat D}h_0\smile k_!i^*\pi_*(\phi^*\bar\eta\smile e^*b)
      =\int_{Y_C} G i_* k^* h_0\smile b .
$$
This is the projection formula. Poincaré duality and $\operatorname{im}k^*=W_2H^2(D)$ prove the equivalence. In particular there is no need to choose a section horizontal in $a$ before computing this map.

### Which two-forms to try

In fact $G i_*$ on $W_2H^2(D)_{\mathsf z}$ factors through restriction to the fibers over $C$. Its kernel contains the classes restricting to zero on the fibers. Such classes lie in base degree one by Leray. The induced operation on this term uses the fiber map $G$ after the Gysin map from degree one on the boundary surfaces. That fiber map on compact degree three factors through restriction to the open, by the [compact inverse](cyclic-prym-boundary.md#the-entire-compact-part). The Gysin image restricts to zero. No higher base degree exists.

Moreover it suffices to test holomorphic two-forms on $\widehat D$. Indeed compose restriction, character projection and $G i_*$ with the inverse of $\mathcal T$ on $Q$ to obtain a flat map to $\mathcal X$ over the coefficient base. Its Hodge components are flat by [the fixed-part argument](cyclic-prym-boundary.md#the-surface-carrying-the-variation) on the product of smooth projective families. Any nonzero component must be onto by irreducibility. The three Hodge types in the target force bidegree $(1,1)$ from degree two, so the composed map on holomorphic forms has rank 41 or zero. The same reasoning applies after selecting a geometric component on a finite coefficient cover and projecting to the prescribed character. This does not assert that a particular holomorphic form is nonzero under the map.

### The open in four variables

For the **rank-one test** use on $O$ the local system $\mathcal K$ with de Rham connection
$$
            d-\tfrac16 d\log f,\qquad f=a^2(a+1/4)\Delta^5 .
$$
In the finite cover $U\to O$ its eigensheaf is generated in de Rham coordinates by $1/(\xi z^5)$, with precisely the $\mathsf z$ characters. Finiteness works for ordinary and compact supports alike. Thus the test succeeds exactly when
$$
  \operatorname{rank}\big(H_c^4(O,\mathcal K)\longrightarrow H^4(O,\mathcal K)\big)=0 .
 \tag{6}
$$
A single nonzero pairing between complementary compactly supported classes for $\mathcal K$ and its dual excludes that open. In that case the rank is 186.

Here we used the equality of $W_4H^4(U)$ and the compact-to-ordinary image for the smooth affine fourfold $U$. To see this, take a closed affine embedding, its projective closure and a resolution by blowups away from $U$. There is an ample rational divisor supported on the boundary. Start with the hyperplane at infinity and at each blowup subtract a sufficiently small positive rational multiple of the exceptional divisor from its pullback, using relative ampleness. Thus the nonprimitive part of middle degree on this smooth projective model restricts to zero. The restriction kernel is a Hodge subspace. It is nondegenerate by hard Lefschetz on the nonprimitive part and Hodge–Riemann on the primitive part. Its orthogonal complement is the image of compactly supported cohomology by Poincaré duality. This proves the equality before projecting to characters and hence also after projection.

No open passing these tests has been exhibited here.
