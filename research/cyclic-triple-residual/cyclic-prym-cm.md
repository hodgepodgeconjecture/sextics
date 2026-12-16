# A CM obstruction and a finite residue test at the fixed member

Use $k=5/7$ and the notation of [the fixed-member theorem](cyclic-prym-fixed.md). These are consequences for geometric constructions. The argument is for mathematical review and was prepared with OpenAI Codex assistance. It produces a test for a support, without exhibiting a successful support.

## A product obstruction without varying $k$

Let $E$ be the constant elliptic curve $Y^2=1+X_E^3$. **No algebraic correspondence** from a surface $C\times E$ to the protected $X$, of bidegree $(1,1)$ on cohomology, can take a holomorphic two-form to a class with nonzero projection in $F^3 V$. Here $C$ is any smooth projective curve, with no condition on its field of definition. This also applies to a surface dominated by such a product, by pullback and generically finite trace. In particular a correspondence can include any further projections by finite group averages. The assertion concerns the specified part of the target.

Write $g$ for the action scaling $T$ by $\omega$ on $X$ and $j$ for scaling $X_E$ by the **same** $\omega$ on $E$, with pullbacks throughout. It is enough by linearity to consider integral cycles. Compose their cohomological map $A$ with projection to $V$, and precompose with the projector to $H^1(C)\otimes H^1(E)$. The latter does not affect holomorphic two-forms and is algebraic by point projectors. Use the two rational combinations
$$
              A_s=\frac13\sum_{n=0}^2 g^{-s n}A j^n,\qquad s=\pm1.
$$
Their sum is $A$ on this source, since neither source nor target has the trivial character. Each maps a $j$ eigenvalue to its $s$th power for $g$. The holomorphic forms on $E$ use only the eigenvalue $\omega$. Thus the $(3,1)$ image of $A_s$ lies entirely in one of the two target characters.

Each $A_s$ is a rational algebraic correspondence. Its holomorphic image has dimension at most 41, hence is zero by the [projected rank theorem](cyclic-prym-single.md#the-projected-rank). This proves the obstruction.

The same exclusion works with the smooth plane Fermat sextic in place of $E$. Decompose degree one under the two independent diagonal sixth roots. Holomorphic character pairs are $(i+1,j+1)$ with $i,j\ge0$ and $i+j\le3$, from the canonical cubics. They are distinct and disjoint from their negatives, and their negatives give the conjugate lines. Each pair of opposite characters defines a rational projector, since the coefficients in its averaged character formula are sums of opposite sixth roots. Every Galois conjugation preserves this projector. On each pair at least one exponent is prime to three. A suitable order-three power of the corresponding coordinate rotation acts by $\omega$ on the holomorphic line and $\omega^2$ on its opposite. The preceding argument applies to that pair.

## A finite way to detect a positive construction

Let $f\colon Y\to X$ be a morphism from a smooth projective threefold. Suppose $\theta$ is a global holomorphic two-form on $Y$. Write $\Omega=\iota_{\rm Euler}(dZ_0\wedge\cdots\wedge dZ_5)$ on the affine cone, $F$ for the sextic, and take a degree-18 monomial $B$ of the required character including the volume factor. Concretely its exponents satisfy the [same congruences](cyclic-prym-fixed.md#labels-and-consequences) as the first-layer labels with degree changed to 18. No box bound is needed for a nonvanishing test.

Choose four independent constant vectors $v_0,\ldots,v_3$ such that the directional derivatives $P_i=D_{v_i}F$ have no common zero on $f(Y)$, and the first three cut out a finite scheme on $Y$. For example these conditions hold generally when $f$ is generically finite onto a divisor, since the gradient system is basepoint free on $X$. Let $s,t$ be a basis of the two linear forms annihilating the four vectors. Then the following nonvanishing would suffice for the protected certificate.
$$
  \sum_{z\in\{f^*P_0=f^*P_1=f^*P_2=0\}}
  \operatorname{Res}_{z}
   \frac{ f^*(B(s\,dt-t\,ds))\wedge\theta}
              { f^*(P_0 P_1 P_2 P_3)}\ \ne\ 0 .                     \tag{1}
$$
Use the ordered first three functions for the residue. At transverse points divide the numerator by
$$
                f^*P_3\,d(f^*P_0)\wedge d(f^*P_1)\wedge d(f^*P_2)
$$
in a common local trivialization, and sum the resulting scalars. Include the trace from each residue field.

To verify the test, complete the four vectors to a basis. On the six gradient opens of $X$ take the Čech three-cocycle with components
$$
         \frac{B\,\iota_{v_l}\iota_{v_h}\iota_{v_j}\iota_{v_i}\Omega}
              {P_i P_j P_h P_l}
                      \qquad (i<j<h<l).
$$
Its homogeneity is zero and the one-form is horizontal for Euler. The alternating differential vanishes by contracting $dF\wedge\Omega=6F\,dZ_0\wedge\cdots\wedge dZ_5$ and restricting to $X$. The same formula on the combined cover from any two bases shows independence of the basis. It follows by equivariance that its class $\beta\in H^3(X,\Omega^1_X)$ has the required character. In the four chosen directions the contraction is a fixed nonzero multiple of $s\,dt-t\,ds$. Restrict the cover to the first four opens on $Y$, which already cover it. Then (1) is the trace of $f^*\beta\smile\theta$ up to that nonzero constant and the common trace sign. Indeed in local cohomology at the intersection of the first three divisors the generalized fraction has numerator divided by $f^*P_3$. The map forgetting supports sends it to the indicated four-open Čech class, and the Serre trace on the supported class is the sum of local residues. This proves the formula without dividing by factorials.

By duality a nonzero value gives a nonzero projection of $f_*\theta$ to $F^3 V$. Thus $f(Y)$ supports all of $F^3V$ by the [single-support theorem](cyclic-prym-single.md). In the transverse case one may certify a nonzero sum by reduction at a prime of a number field of definition. It suffices to have a proper model of the intersection finite étale over the local ring, with the four opens covering there and all terms in the simple-point formula regular on that finite scheme. The trace then commutes with reduction. In particular a partial list of rational points modulo the prime is insufficient. The forms and equations have to lift, and extension of $\theta$ to a smooth projective model in characteristic zero is essential. No conclusion follows from an isolated positive-characteristic surface.

### One fixed numerator suffices

One can fix
$$
                 B=\frac{(uvTxyw)^4}{u^3x^3}=u v^4 T^4 x y^4 w^4 .
$$
For this choice the test is necessary as well, allowing $\theta$ to vary. Indeed $\beta$ is nonzero. To see this, use the coordinate basis $v_i$ and apply the boundary map of the conormal sequence to the cocycle above. Lift its entries to ambient one-forms along $X$. In the alternating sum on five opens the same contraction identity shows that the coefficient of $dF$ is, up to a common sign, $B$ times the corresponding fivefold contraction of $\Omega$, divided by the five partials. The contraction omitting index $j$ is $(-1)^j Z_j$ up to common sign. Apply the boundary map from $H^4(\mathcal O_X(-6))$ to $H^5(\mathbb P^5,\mathcal O(-12))$. The alternating sum has numerator $B\sum Z_j F_j=6BF$ before dividing by $F$. We obtain the class
$$
                        \pm\frac{6B}{F_0 F_1 F_2 F_3 F_4 F_5}.
$$
This fraction is nonzero exactly when $B\notin J(F)$. Indeed the partials are a regular sequence, so multiplication by their product embeds the quotient by their $n$th powers into the quotient by their $(n+1)$st powers. This follows by taking one colon at a time. Their direct limit gives top local cohomology, whose degree $-12$ piece here equals the indicated projective cohomology. The box monomial $B$ survives in the Fermat reduction modulo five, and the graded Jacobian pieces are free over $\mathbb Z_{(5)}$ as in the [Jacobian calculation](cyclic-prym-single.md#the-jacobian-ideal-and-the-octic-direction). Hence it survives over $\mathbb C$.

Thus on a contributing $Y$, the class $f^*\beta$ is nonzero by injectivity on $H^{1,3}(V)$. Serre duality supplies the required $\theta$. In particular it suffices to sum the residues for this one numerator on a basis of holomorphic two-forms of a proposed threefold. If all sums vanish, that threefold cannot contribute to $V$.

## Applying the test on the elliptic product

Use a proposed $J$ from the [pairing test](cyclic-prym-fano.md#a-geometric-way-to-look-for-a-primitive) with maps $r,l$. On the plane family after base change to $J$ take a smooth projective model $P$, with evaluation $e$ to $X$, projection $\pi$ to $J$ and elliptic map $\varphi$. Use the component dominating $J$ and resolve equivariantly for the $T$ action. The plane fibers are generically smooth and the map to $E$ has degree six there. A general fiber $Y$ of
$$
                        \varphi-l\circ\pi\colon P\longrightarrow E
$$
is smooth projective. Test (1) using $f=e|_Y$ and the restriction of $\pi^*\theta$, summing over components if necessary. This uses a family of threefolds with no analytic conjugates in its formula.

To see the link, the point class of this difference map is the pullback of a translate of the diagonal class on $E\times E$. Its two mixed Künneth terms are nonzero multiples of $[\eta]\otimes[\nu]$ and $[\nu]\otimes[\eta]$ in the [notation of the product test](cyclic-prym-fano.md#the-trace-of-one-conjugate-symbol). Only the latter survives projection of the Gysin image to $V^-$, since $T\mapsto\omega T$ acts on the first elliptic map and fixes the second. Pairing with the conjugate of $\gamma$ therefore gives the product pairing up to a nonzero scalar, by fiber integration on the smooth open. More explicitly, $P$ maps generically finitely to the completed plane graph. Push $\pi^*(\theta\wedge l^*\eta)$ along this map to obtain the pullback of $r_*(\theta\wedge l^*\eta)$ from the line threefold. This equality of holomorphic three-forms holds on a dense open by finite trace and hence globally. The remaining integral is exactly the compact trace of the product calculation. Thus a successful product pairing would give a nonzero top-character image on such a fiber. Conversely any nonzero value of (1) suffices on its own.
