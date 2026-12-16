# Two ranks for a singular central fiber

Consider an algebraic curve through zero mapping nonconstantly to the [sextic pencil](cyclic-prym-line.md). Near a point over zero allow ramification, using a disk in the normalization of the curve. Let $\mathcal Y$ be flat projective over this base with fibers of pure dimension three, with a morphism to the family of fourfolds over the curve. Write $f_s\colon Y_s\to X_{t(s)}$ on the fibers, $t(0)=0$, and $V$ for the protected pair in flat coordinates. Define
$$
   P_s(\alpha)(\beta)=\int_{[Y_s]}f_s^*\alpha\cup\beta
             \qquad(\alpha\in H^4(X_{t(s)}),\ \beta\in H^2(Y_s)),
    \qquad R_s(\alpha)=f_s^*\alpha\in H^4(Y_s).
$$
Use complex coefficients and the ordinary fundamental cycle with multiplicities. Thus $R_s$ is ordinary restriction, while $P_s$ uses a further pairing on a possibly singular threefold. The distinction matters.

**Necessary conditions for review.** Assume $P_0(V)\ne0$, as in the [lifting test for a union](cyclic-prym-lci.md).

* For ordinary restriction, $\pi_V\ker R_0=0$. All **372** dimensions have to be detected, even against possible cancellation by other sectors. The union of resolutions of the central components suffices for this test.
* For the pairing, $P_0$ kills the opposite-parity set $\mathcal W$ of 67 central $(3,1)$ labels in the [volume calculation](cyclic-prym-map-symmetry.md#what-the-uncorrected-pencil-kills).
* Suppose in addition there is a subspace $B\subset H^2(Y_0,\mathbb C)$ of classes restricting to type $(0,2)$ on the component resolutions, with $B\to H^2(Y_0,\mathcal O_{Y_0})$ onto. This holds for simple normal crossings. Then $P_0$ paired just with $B$, restricted to type $(3,1)$, has kernel with zero projection to $V^{3,1}$. Thus it detects all **67** protected labels even in this stronger sense.

The first conclusion also holds assuming only that the nearby ordinary restriction detects $V$ on a punctured open, or that a resolution of a nearby component does. In particular one may test the **flat limit of the image divisors** of a moving support, with no smoothness or simultaneous resolution assumption at the central point. One should not impose the second conclusion separately on the central components, since the pairing on a union need not allow individual tests. Prepared with OpenAI Codex assistance.

## The flat images

Use the cup form of $H^4$ to identify the dual with $H^4$. Let $U_s$ be the image of $H^2(Y_s)(-1)$ in $H^4$ by integration as above. Similarly let $U'_s$ be the sum of the Gysin images from smooth projective resolutions of the reduced components. These are rational Hodge subspaces after extension of scalars. Indeed integration for $U_s$ is the sum of the Gysin maps after restriction to the resolutions with multiplicities. Furthermore
$$
                        U_s\subset U'_s,\quad
         \ker P_s=U_s^\perp,\quad \ker R_s=(U'_s)^\perp .
$$
The last assertion uses [proper descent and strictness](cyclic-prym-formal-image.md#detecting-the-class-on-a-singular-generic-image), which detect restriction of a pure weight-four class by the resolutions.

On a sufficiently small punctured disk these images are constant in the ambient flat coordinates. For instance, pass to a finite base change to separate components and spread projective resolutions of the generic components. Shrink away from zero so these are smooth families of resolutions and the multiplicities are constant. The proper algebraic family of underlying spaces and the maps in cohomology give local systems there by constructibility and proper base change. The two sums are then flat by smooth proper functoriality. This proof also handles components with smaller dimensional image. The ambient local system is already trivial on the unpunctured disk. Denote the two constant spaces by $U,U'$.

Both are Hodge subspaces for the entire disk including zero. Indeed the orthogonal projections for the cup polarization preserve the varying Hodge filtration away from zero, hence at zero by continuity. The cup form polarizes the primitive cohomology up to the usual common convention, and the ambient square of the hyperplane class has the same sign in degree four. The projections therefore exist. Alternatively one can separate out the ambient line. The pullback disk covers an open neighborhood in the original pencil.

Any of $U,U'$ with nonzero projection to $V$ **contains** $V$. This is the [elimination argument](cyclic-prym-map-symmetry.md#no-cancellation-by-a-different-sector). Briefly, both spaces have no $(4,0)$ part. By flatness and orthogonality to the volume they are orthogonal to its derivative along the original line at zero. Thus their projections to the volume sector have $(3,1)$ dimension strictly below 67. The same bound for every other sector except $V$ follows from the character counts. Local Hodge irreducibility on the line forces any nonzero rational projection to $V$ to be onto. Intersecting successively with the kernels of the other projections preserves that property, since each step loses fewer than 67 dimensions of type $(3,1)$. This proves the assertion. In fact both spaces are orthogonal to every volume coefficient, as well as to its central Hodge components. In particular they are orthogonal to $\mathcal W$, by the two nonzero determinants of the [volume calculation](cyclic-prym-map-symmetry.md#what-the-uncorrected-pencil-kills).

## Passing to zero

Embed the total family by its graph in a smooth ambient family $\mathcal X\times\mathbb P^a$ and use a differentiable trivialization on the disk. Take a retracting neighborhood of $Y_0$ in the central ambient space. It contains the nearby fibers in that trivialization for small parameters, by properness. Thus
$$
                          \ker R_0\ \subset\ \ker R_s .
$$
Also $U_0\subset U$. Indeed extend $\beta$ by retraction. Integration of ambient flat classes against this extension on the nearby fibers gives the **same** functional as on $Y_0$. To see this, choose closed smooth representatives on the neighborhood. The integrals converge by flatness and convergence of fundamental cycles, and are locally constant off zero by restriction from the neighborhood and the local system calculation above. In particular $P_0(V)\ne0$ implies $V\subset U\subset U'$. The first two necessary conditions follow. For the variant assuming just nearby detection, use $V\subset U'$ alone.

## When the pairing detects every protected double pole

Assume the additional hypothesis on $B$. The extended classes of a basis of $B$ generate $H^2(Y_s,\mathcal O_{Y_s})$ for all sufficiently small $s$. Indeed they come from topological cohomology of the total family over a disk, hence give sections of the analytic coherent second direct image. Their values span at zero after base change. By cohomology and base change for a flat proper family, surjectivity of the base change map at zero gives an isomorphism there and nearby. Nakayama's lemma now gives generation in a neighborhood.

These classes therefore span $\operatorname{gr}^0_F H^2(Y_s,\mathbb C)$. For clarity, the projection of constant-sheaf cohomology to this graded piece factors through $H^2(\mathcal O_{Y_s})$. Take a proper smooth hyperresolution in [Deligne's description](https://www.numdam.org/item/PMIHES_1974__44__5_0/) and project the de Rham complex to its degree-zero column. The induced map factors via restriction of functions to the hyperresolution, also for nonreduced fibers. Strictness for $H^2(Y_s)(-1)\to U$ now gives a spanning set of $\operatorname{gr}^1_F U$ at nearby nonzero $s$.

In flat coordinates these Gysin images are the very same vectors obtained by integrating against $B$ at zero. They belong to $U_0^{1,3}$ by the hypothesis on restrictions of $B$. Their dimension is at least $\dim U^{1,3}$ by constancy of Hodge numbers in $U$. Since $U_0\subset U$ as Hodge spaces at zero, these vectors span exactly $U^{1,3}$ at zero. In particular their span contains $V^{1,3}$. This proves the last assertion by duality. This proof gives no analogous conclusion for the $(2,2)$ rank of the pairing.
