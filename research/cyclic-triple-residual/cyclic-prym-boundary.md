# A boundary criterion for a generic Prym primitive

Take the [rank-one test on the arithmetic plane](cyclic-prym-plane.md), with $K=\mathbb C(\alpha,\beta)$ and independent $a$. There is a restriction on **every** rational solution of (2) there for any nonzero combination over $K$ of the 41 labels. Here $H_a$ means the component in the $a$ direction.

* Setting $H_a=0$ is impossible, even allowing arbitrary rational poles in the other three components.
* In fact the relative class of $H_a$ must have nonzero image **modulo the cohomology of a compactification**. On a common open its successive $\alpha,\beta$ derivatives, with the induced connections, require at least **186** independent classes horizontal in $a$ in this boundary quotient after twisting.
* One family of boundary surfaces must carry a copy of the protected variation with a prescribed finite twist. In particular the sum over that family of the geometric genera of its components must be at least **67**.

There is also a converse. The [connecting map](#an-exact-test-for-a-moving-pole) for a proposed open has to hit the image of the original 186 symbols nontrivially. One such hit suffices. The genus and monodromy conditions alone give no such hit.

The proofs use the [two-parameter simplicity theorem](cyclic-two-parameter-simplicity.md) and a second variation of rank 95. This gives a test for proposed pole sets and a possible source of constructions. It does not exclude all pole sets. All statements concern generic parameters. No exclusion at the single protected member is inferred from them. This is a mathematical proof for review with a [finite replay](cyclic_prym_boundary.py), prepared with OpenAI Codex assistance. No Lean verification is claimed.

## The open threefold and the twist

Write $P=M+aL^2$, $\Delta=\operatorname{disc}_sP$, $z^6=\Delta$. Take a sixth root $\xi$ of $a^2(a+1/4)$, so $Y=\xi z^5$. Set
$$
 b(a)=\xi'/\xi=\frac16\left(\frac2a+\frac1{a+1/4}\right),
 \qquad \delta=\nabla_a-b(a).
$$
Use $Z^\circ$ for any dense open of the $z$ cover of the $(r,c,d)$ space with $\Delta$ and the leading and constant coefficients of $P$ invertible. Shrink it so that the proposed fields are regular there. One can use the full inverse image of a principal open of the base. Take all sheets, with the open dense on every component. All relative cohomology groups here use algebraic de Rham cohomology over $K(a)$. Define
$$
 \mathcal H=H^3(Z^\circ),\qquad
 \mathcal B=\mathcal H/W_3\mathcal H,\qquad
 \Omega_0=dr\wedge dc\wedge dd .
$$
The part $W_3$ is the image of any smooth projective compactification. With $S$ denoting the right side of [equation (2)](cyclic-prym-plane.md), that equation implies
$$
 \delta\,[H_a\Omega_0/z^5]=[S\Omega_0/z^5]\quad\text{in }\mathcal H .             \tag{1}
$$
Indeed the other three derivatives are exact on $Z^\circ$. The lift of $\partial_a$ fixing $r,c,d$ differentiates $z^6=\Delta$. Removing the factor $1/\xi$ gives exactly the scalar term $-b(a)$.

Here and below the families are spread out over a connected smooth Zariski open of $\mathbb A^3_{\alpha,\beta,a}$ with $a(a+1/4)\ne0$. This base may shrink finitely many times. Resolve the generic compactification and its boundary in characteristic zero, then spread and shrink to have a smooth projective family with relative simple normal crossings boundary, including smooth projective families of strata. Geometrically disconnected fibers are allowed. This gives local systems for the opens as well, by local triviality of the proper smooth pairs. The weight filtration and its graded terms follow from the logarithmic weight spectral sequence. In particular restriction from the compactification is onto $W_3$. See [Deligne, Théorie de Hodge II, §§3.2.4–5, 3.2.13, 3.2.17–18](https://www.numdam.org/item/PMIHES_1971__40__5_0/). The constructions use the corresponding algebraic Gauss–Manin connections, with all three parameter derivatives. No assumption on smoothness of the original pole divisors is made.

## The auxiliary sextic

Now use homogeneous variables $\mathbf x=(u,v,x,y,w)$. Write the original equation as
$$
 T^6+L_3(\mathbf x)T^3+M_6(\mathbf x)=0,\qquad
 L_3=\alpha L_\alpha+\beta L_\beta,\qquad
 M_6=\sum x_i^6+\alpha M_\alpha+\beta M_\beta .
$$
The four polynomials are read off from the same two velocities. Consider
$$
 W\colon \quad \mathcal G=M_6+aL_3^2-R^6=0\quad\text{in }\mathbb P^5_{\mathbf x,R}.
$$
The quotient with $V=R^2$ is the weighted Fano fourfold $V^3=M_6+aL_3^2$. Working on the ordinary sextic avoids any weighted residue convention. It is smooth generically by the Fermat member. Fix a primitive sixth root $\zeta$. Let $\mathcal V$ be the part of $H^4(W)$ invariant under weights $(2,0,3,3,1,0)$ modulo six and with eigenvalue $\zeta^4$ under $R\mapsto\zeta R$. We use pullbacks. This is a complex direct summand of the primitive cohomology.

Use the symbols $[Q]=k!\operatorname{Res}(Q\Omega/\mathcal G^{k+1})$ in degree $6k$ with projective volume numerator $\Omega$. Then $[\mathcal G_i H]=[\partial_i H]$, and a coefficient derivative acts by $[\partial Q-(\partial\mathcal G)Q]$. By [Griffiths reduction](../../docs/01-certificates.md) the Fermat bases for $\mathcal V$ are $R^3\mathbf x^m$ where
$$
 0\le m_i\le4,\qquad |m|=6k-3,\qquad
 2m_u+3m_x+3m_y+m_w\equiv3\pmod6.
$$
The determinant character is included. The three layers $k=1,2,3$ of types $(3,1),(2,2),(1,3)$ have sizes **8, 64, 23**. These bases also give a frame regular near Fermat by invertibility of the reduction matrices there.

### No proper nonzero flat complex Hodge summand

We prove this even locally for flat subspaces respecting the Hodge decomposition on an open set, including after a dominant generically finite base change. A subspace of this kind admits a flat orthogonal projector respecting the grading. Indeed the flat Hermitian form from the polarization and complex conjugation is nondegenerate on it by definiteness on each Hodge type. There is no rationality requirement on this projector.

Put $\alpha=t,\ \beta=t h,\ a=j/t$. This is a birational change on $t\ne0$, and the equation for $W$ becomes the Fermat equation plus
$$
 t\,[M_\alpha+hM_\beta+j(L_\alpha+hL_\beta)^2] .
$$
It extends smoothly near $t=0$ for bounded $h,j$. In a simply connected small polydisk there, continue a local flat projector from a nonempty open. Preservation of the Hodge filtration extends by holomorphy, and preservation of its conjugate by antiholomorphy. A local projector can first be continued along paths in the smooth connected parameter open by the same argument. Thus the full polydisk can be used. At $t=0$ the projector is constant in $h,j$ because the family there is literally constant.

At Fermat the Higgs maps are multiplication in the box, up to sign, by the five velocities
$$
 M_\alpha,\quad M_\beta,\quad L_\alpha^2,\quad L_\alpha L_\beta,\quad L_\beta^2.
$$
Indeed the derivatives in $t$ as $h,j$ vary span these five expressions. In row notation let $D_i$ be the $8\times64$ maps and $E_i$ the $64\times23$ maps. Flatness and grading imply that the projector intertwines these maps. For the two end blocks the relations $A D_i E_j=D_i E_j B$, $i\le j$, have rank 592 in 593 variables at both 101 and 109. Since the scalar pair is a solution, the end projectors are the same scalar in characteristic zero, either zero or one.

Replace the projector by its complement if needed so the ends vanish. Its middle image then lies in the common kernels of the $E_i$ and is orthogonal to all images of $D_i$. The monomial basis is orthogonal at Fermat by the full diagonal symmetries, which distinguish its characters. Thus in column notation the tests are the stack of $E_i^{\mathsf T}$ and the stack of $D_i$, the latter with an invertible diagonal rescaling. On any remaining coordinate set a unit row in the rational row span forces that coordinate to vanish, independently of the scaling. Alternating the two tests beginning with $D_i$ leaves $64,60,2,1,1$ coordinates. Only
$$
                        R^3 q_0,\qquad q_0=u^4x^4w
$$
survives. So the only possible nonzero image would be a flat line of type $(2,2)$ through this symbol.

There is an obstruction at the next order. Take $(h,j)=(0,1)$ and $B_0=M_\alpha+L_\alpha^2$. The line, if present, can be continued to this direction using the constant Fermat fiber. Split $B_0q_0=\sum_i6 x_i^5 H_i$ by the first exponent at least five in each term, using the given order on $\mathbf x$. Put $J_0=\sum_i\partial_i H_i$. Then
$$
 \nabla_t[R^3(q_0+tJ_0)]
   =t\,[R^3(\sum_i(\partial_i B_0)H_i-B_0J_0)] .
$$
In particular this section in $F^2$ agrees to first order with a horizontal lift. If a horizontal lift in $F^2$ existed, their difference would be $t^2$ times a regular $F^2$ section. The coefficient of $t$ in the derivative would therefore be in $F^2$ at zero. Yet its degree-15 box part after removing $R^3$ and multiplying by six is
$$
 4u^3vx^4y^4w^3+4u^4x^4y^3w^4+u^4v^4x^2y^4w .
$$
This is nonzero in $\operatorname{Gr}^1_F$. The contradiction proves the claim. For the continuation to any bounded set of $(h,j)$ used here one can take a connected ball containing it and decrease the $t$ radius.

### The original variation after a finite base change

The same reasoning strengthens the [two-parameter simplicity theorem](cyclic-two-parameter-simplicity.md). Denote its rank-186 complex variation by $\mathcal X$. It has no proper nonzero flat Hodge subspace even locally. Continue such a subspace and its orthogonal projector to Fermat as above, now directly on the plane. Let $u,v$ be the dimensions of its first and last Hodge pieces there. Its two-step Higgs maps are the same $L_iN_j$ as in that proof. Restricting the invertible tensor combination of size 1066 to 26 copies of the first piece gives $26u\le41v$. Applying the same estimate to the orthogonal complement gives equality. Coprimality forces both ends either full or zero. With zero ends, the middle image is killed by the maps to the last piece and orthogonal to the incoming images. The alternating rational support calculation on 119 coordinates in that proof kills the middle image even with the invertible diagonal rescaling from the Hermitian form. The same applies to the complement in the full case.

Both $\mathcal X$ and $\mathcal V$ therefore remain irreducible as complex local systems after any dominant generically finite base change on a smooth Zariski open. Indeed they are summands of smooth projective cohomology and the local systems are semisimple. The Hodge components of a flat endomorphism are flat by the fixed-part theorem on the fiber product, as detailed [below](#the-surface-carrying-the-variation). A nonzero homogeneous endomorphism is an isomorphism by the preceding local Hodge result applied to its kernel and image. It must have bidegree $(0,0)$ by the bounded Hodge range. Thus every flat projector respects the Hodge grading and is zero or one. In particular this proves differential simplicity over finite extensions of the parameter field. A proper differential subspace would give a proper flat subbundle on a smooth open of the corresponding cover.

## Mapping the variation into the open threefold

Over $Z^\circ$ take the smooth proper family $\pi\colon \Gamma\to Z^\circ$ of curves
$$
 R^6=P(w^6).
$$
The polynomial has 18 simple roots. At infinity use $R/w^3$ and $1/w$, with nonzero leading coefficient. The evaluation $e\colon \Gamma\to W$ is given by
$$
 [r w^2:1:c w^3:d w^3:w:R] .
$$
It extends at infinity by scaling by $w^{-3}$. Write $s=w^6$, $V=R^2$. With the Hessian $H$ of the [plane calculation](cyclic-prym-plane.md) and $J_P=2P'H-3PH'$, the [elliptic morphism](cyclic-prym.md#the-sixth-root-curve-and-the-elliptic-correspondence) is
$$
 V'=H/(z^2V^2),\qquad U'=J_P/(2z^3V^3),
 \qquad (U')^2=(V')^3-27/4 .
$$
Call it $\phi$ and write $\eta=dV'/U'$. At $V=0$, $J_P=2P'^3\ne0$ and the image extends to the point at infinity. At $w=\infty$ the ratios are regular since $V/s$ is a unit. On fibers $\phi^*\eta=-2z\,ds/(3V^2)$.

Use the flat map
$$
 \Phi(\lambda)=\pi_*\big(e^*\lambda\smile\phi^*\eta\big)\quad
        \text{from }\mathcal V\text{ to }\mathcal H.
$$
For the compact version $\bar\Phi$ resolve the closure of $\Gamma$ with both maps over a smooth projective compactification $\bar Z$. For example close the graph including $w$ in a projective factor and keep the proper family over $Z^\circ$ unchanged. The map has Hodge bidegree $(0,-1)$ and restricts to $\Phi$ by proper base change. These constructions spread after shrinking the parameter open. In particular the image is in $W_3$.

### A nonzero top-form calculation

Let $G$ be a first-layer cubic on $\mathbf x$ with weight three. On the evaluation chart it is $w^3g(s)$ for $g$ affine. Up to a common nonzero constant $c_*$ one has
$$
 \Phi([R^3G])=
 c_*\left[\mathcal H_P(sg)\,\Omega_0/z^5\right].                       \tag{2}
$$
Here is a residue computation which also proves the regular extension of the displayed three-form. The $(3,1)$ part of the double-pole residue is represented by contracting its volume numerator with the two unit normal lifts on overlaps, as in the pole-order reduction. In local coordinates this follows by subtracting the derivative of the contraction by one lift divided by $\mathcal G$, making the pole simple. On overlaps the difference uses the other lift contracted into the first numerator on $\mathcal G=0$. Use $\partial_R/(-6R^5)$ wherever $R\ne0$ and $\partial_s/P'$ near $R=0$, with $s$ a local coordinate there. The first lift is homogeneous as a map of the normal bundle and applies also at infinity after rescaling. At $w=0,\infty$ the corresponding $R$ coordinate is nonzero, so no additional charts with zeros of $R$ occur.

In the chosen coordinates the volume factor, including $R^3G$, is $R^3s g(s)\,\Omega_0\,ds\,dR/6$ up to sign. The two contractions give a multiple of $s g(s)\,\Omega_0/(R^2P')$. Wedging with the elliptic form and taking the curve trace gives the residues of
$$
                 \frac{z s g(s)}{R^6P'}\,ds .
$$
Above each simple root $\sigma$ of $P$ there are six $w$ values, with $s-\sigma$ of order six in $R$. The residues give a common nonzero factor times $z\sum_{\sigma}\sigma g(\sigma)/P'(\sigma)^2$. This is (2). Equivalently the calculation evaluates the holomorphic top form pointwise by Serre trace on the curve family. More explicitly, pull the $(3,1)$ class back in $H^1(\Omega^3)$ and cup with the elliptic differential to obtain a class in $H^1(\Omega^4)$ on the curve family. The relative trace to $H^0(\Omega^3)$ commutes with restriction from the smooth projective model on the open of smooth fibers. Thus the computation gives the restriction of the compact pushforward of type $(3,0)$. For $G=w^3$ the moment $9AE-BC$ is nonzero, already at Fermat. A nonzero holomorphic top form on a smooth projective threefold remains nonzero in cohomology on any dense open. Indeed the restriction kernel is generated by Gysin images in degree three and has no $(3,0)$ part.

### A flat left inverse on the compact part

It follows that $\Phi$ is injective by the Hodge summand result, since its kernel would be a flat Hodge subspace. The same holds on every further dense open. There is a flat algebraic left inverse on $W_3\mathcal H$. Here are details to avoid assuming a splitting of the mixed cohomology of the open.

The image of $\bar\Phi$ in $H^3(\bar Z)$ is primitive. Cup product with an ample polarization kills its $(3,0)$ part for dimension reasons, so it kills the whole image by the same summand argument. The pairing with the complex conjugate image is therefore nondegenerate by the Hodge–Riemann relations. Orthogonal projection to the image is flat. It kills the kernel of restriction to $Z^\circ$. Indeed pairing the image with the conjugate of that kernel gives zero on $(3,0)$, as the kernel has no $(3,0)$ part. The kernel of this pairing on the image is a flat graded subspace, hence is the entire image. This proves descent to $W_3\mathcal H$. The resulting left inverse is algebraic over $K(a)$. One uses the cup product and the conjugate correspondence, taking the opposite constant elliptic line in the fixed curve's complex algebraic de Rham cohomology. Nondegeneracy only requires inverting a matrix over the parameter field. This uses no complex conjugation of the varying rational functions.

## The source in the rank-95 variation

Write $N=N_0+T^3N_1$ in homogeneous coordinates. The [plane equation](cyclic-prym-plane.md) assigns $U$ to $N_0$ and $J$ to $N_1$. Then (1) has right side
$$
 -c_*^{-1}\Phi\left([R^3L_3N_0]
                   +\frac{[R^3N_1]}{12(a+1/4)}\right).              \tag{3}
$$
For $N_1$ this is (2) since $J=sg$. For each monomial $N_0$ the replay exhibits a factorization $G K_3$ with $G$ one of the eight first-layer cubics and $K_3$ a weight-zero cubic. Vary the equation of $W$ by the invariant sextic $L_3K_3$. On the chart this varies $P$ by a cubic or lower polynomial $Q$ in $s$. Differentiate (2). The left side gives $-\Phi([R^3G L_3K_3])$. The right side uses $\mathcal D_P(sg,Q)$. The product identity of the [plane calculation](cyclic-prym-plane.md) gives
$$
 \mathcal D_P(sg,Q)=\mathcal D_P(L,U),\qquad (sg)Q=LU.
$$
Indeed $U=w^3G K_3=sg K_3$ on this chart.

For this differentiation only the smooth open family is needed. The maps $e,\pi,\phi$ and the two normal lifts work in the extra coefficient direction with the same unit conditions. One can check commutation on periods at each general complex parameter point. Transport a compact piecewise smooth three-cycle in $Z^\circ$ at fixed $(r,c,d)$ using $z_\epsilon=z(\Delta_\epsilon/\Delta)^{1/6}$ with the root near one. All required unit conditions persist on this compact support for small $\epsilon$. The oriented proper curve family over that cycle gives a continuously varying five-cycle in $W_\epsilon\times E_{\rm ell}$ by the two maps, where $E_{\rm ell}$ is the fixed elliptic curve. Its homology class is horizontal. Differentiate its integral against the residue times $\eta$, and on the other side differentiate the explicit three-form of (2). This gives the asserted formula on all periods, hence in de Rham cohomology. The lift fixing $(r,c,d)$ differentiates $z$ implicitly, giving precisely $\mathcal D_P$. This argument requires no simultaneous resolution of compactifications in the extra direction.

## A map of all 186 symbols

We use the algebraic differential module $\mathcal V$ over $K(a)$ and its quotient $\mathcal V/\delta\mathcal V$ as a vector space over $K$. The two coefficient connections $\nabla_\alpha,\nabla_\beta$ act on this quotient because they commute with $\delta$. In the polynomial-symbol notation on $W$, $\delta$ acts before reduction by $\partial_a-L_3^2-b(a)$.

Let $\mathcal X$ be the rank-186 frame for the original family in the [simplicity proof](cyclic-two-parameter-simplicity.md). Define
$$
 D_L=2aL-\partial_L,\qquad \phi_0=L,\qquad \phi_{m+1}=D_L\phi_m
$$
in a formal variable $L$. There is a morphism of differential modules over $K$
$$
 \mathcal T\colon \mathcal X\longrightarrow \mathcal V/\delta\mathcal V,\qquad
 [T^{3m}G]_X\longmapsto [R^3\phi_m(L_3)G]_W \pmod{\delta\mathcal V}.      \tag{4}
$$
A sum of monomials of several degrees on the right means the sum of the corresponding factorial-normalized symbols. The powers in $\phi_m$ are $m+1,m-1,\ldots$ down to zero or one, so the total degrees are multiples of six. The monomial $G$ has weight three. The weight-zero $L_3$ and the factor $R^3$ give exactly the required sector.

For spatial variables other than $T$, the rule respects $[F_i H]=[\partial_i H]$. Indeed
$$
 (M_6)_i\phi_m+(L_3)_i\phi_{m+1}
    =(\mathcal G_i)\phi_m-(L_3)_i\,\partial_L\phi_m
$$
after substitution. Applying the symbol rule on $W$ differentiates the extra factor and cancels the last term. The identical product rule gives compatibility with both parameter connections, now using the minus sign for differentiation of the equation. The $T$-relations have multiplier $T^{3m+1}G$. They follow from
$$
 6\phi_{m+2}+3L\phi_{m+1}-(3m+1)\phi_m
  =(\partial_a-L^2-b)\big[-6a(4a+1)\phi_m\big] .
$$
Check $m=0$ by expansion. The operator $D_L$ commutes with $\partial_a-L^2-b$, and $[D_L,L]=-1$, proving the induction. These are all gradient relations used by reduction in the given sector. In particular (4) intertwines the two connections on the box frame without assuming that field exactness commutes with a choice of arbitrary primitives.

We have $\phi_1=2aL^2-1$ and
$$
 \phi_1+(\partial_a-L^2-b)(2a)=\frac1{12(a+1/4)} .
$$
Consequently the parenthesis in (3) represents $\mathcal T([N]_X)$.

### Nonvanishing and injectivity

For (4) it is enough to check one first-layer class, by simplicity. Here is also a direct check for the entire 41-dimensional first layer. This time put $\alpha=t,\ \beta=t h$ and **keep $a$ independent**. In the frame regular at the Fermat fiber the $a$ connection is $\partial_a+O(t^2)$, since $\partial_a\mathcal G=t^2(L_\alpha+hL_\beta)^2$. The $N_1$ terms of (3) multiplied by $12(a+1/4)$ specialize to the eight independent top symbols. The $N_0$ terms divided by $t$ have middle projections given by multiplication by $L_\alpha+hL_\beta$ in the Fermat box. At $h=1$ this $33\times64$ matrix has rank 33 modulo 101 and 109. It therefore has full row rank over $\mathbb C(h)$.

Take any nonzero combination over $K$. In its first nonzero Laurent order in $t$ there is either a nonzero constant middle coordinate in $a$, or a top coordinate which is a nonzero constant divided by $a+1/4$ if the middle projection vanishes. A rational $\delta$-primitive would solve, in that order, one of
$$
 (\partial_a-b)u=c,\qquad
 (\partial_a-b)u=c/(a+1/4),\qquad
 0\ne c\in\mathbb C(h).
$$
There is no lower-order contribution since $\partial_a-b$ has zero rational kernel. Indeed a finite pole of $u$ increases its order under the operator, including at the two nonintegral residues $1/3,1/6$. Thus a solution is polynomial. At infinity a degree $d$ polynomial has leading multiplier $d-1/2$ in degree $d-1$. In the first test $u$ has degree at most one and must vanish at both finite poles of $b$. In the second it is constant and must vanish at zero. This proves both impossibilities and the kernel assertion. In particular $\mathcal T$ is nonzero, hence injective on the entire simple frame.

Combining (1), (3) and the flat left inverse proves that $[H_a\Omega_0/z^5]$ cannot belong to $W_3\mathcal H$. Otherwise its projection would solve the forbidden $\delta$ equation in $\mathcal V$. This also excludes $H_a=0$ independently of how many other divisors were removed.

## A rank-186 test on the boundary

There is more information in the noncompact part. For $u\in\mathcal B$ with $\delta u=0$, choose any lift $v\in\mathcal H$. Then $\delta v$ is in $W_3\mathcal H$. Project to $\mathcal V$ by the left inverse and take its class modulo $\delta\mathcal V$. The result is independent of the lift. This gives a $K$-linear map
$$
 \partial\colon \ker(\delta\mid\mathcal B)\longrightarrow\mathcal V/\delta\mathcal V
$$
commuting with $\nabla_\alpha,\nabla_\beta$. For a solution of (1) its value on the boundary of the $H_a$ class is a nonzero constant times $\mathcal T([N]_X)$. The $\alpha,\beta$ derivatives of this vector generate $\mathcal T(\mathcal X)$ by simplicity. Thus the differential span over $K$ of the single boundary class maps onto a 186-dimensional space.

The $\delta$-horizontal vectors independent over $K$ remain independent over $K(a)$. Indeed normalizing a shortest putative dependence and differentiating it in $a$ forces all coefficients into $K$. In particular this horizontal space is finite-dimensional over $K$. Extending the span just obtained to $K(a)$ exhibits the pullback of $\mathcal X$ as a differential subquotient of
$$
                     \mathcal B\otimes\mathcal L ,
 \qquad \mathcal L=(\partial_a-b,\partial_\alpha,\partial_\beta).
$$
The flat sections of $\mathcal L$ are constant multiples of $\xi$. Thus, before twisting, the required monodromy on the boundary around $0,-1/4,\infty$ in the $a$-line, with positive local orientations, includes respectively
$$
                     e^{-2\pi i/3},\quad e^{-\pi i/3},\quad -1
$$
on at least 186 independent vectors. For instance unipotent monodromy on the whole boundary quotient at even one of these punctures excludes a proposed open. The assertion is about a generic line in the $a$ direction with the other parameters fixed generally. Indeed a rational $\delta$-horizontal vector divided by $\xi$ is $\nabla_a$-flat. In the full boundary quotient the count at infinity can be doubled to 372. The complex conjugate flat vectors have the same eigenvalue at infinity and a distinct one at zero. Here conjugation refers to the real structure on the full cohomology local system.

### The surface carrying the variation

Here are details justifying the stronger geometric form. The pullback of $\mathcal X$ stays simple as an algebraic differential module with all three derivatives. Indeed a differential subspace stable under $\partial_a$ in a frame independent of $a$ has constant Plücker ratios in $a$ and thus descends to $K$. Intersect the submodule mapping onto it with the weight filtration and take the lowest weight where the image is nonzero. Simplicity gives a surjection from a submodule in that graded piece. By the weight spectral sequence, the possible pure sources before twisting are subquotients of the smooth projective strata
$$
 H^2(D^{[1]})(-1),\qquad H^1(D^{[2]})(-2),\qquad H^0(D^{[3]})(-3),
$$
where $D^{[j]}$ is the disjoint union of $j$-fold intersections, using the orientation convention for ordering components. Finite permutation or sign factors can be realized on the corresponding finite étale cover of orderings. For $j=1$ there is no ordering sign.

To explain the Hodge comparison, these systems are smooth projective cohomology over a smooth connected quasi-projective base, possibly with Tate twists and finite local systems. The latter are summands of degree-zero cohomology of finite étale covers, including $\xi^6=a^2(a+1/4)$. By [Deligne, Théorie de Hodge II, Proposition 4.2.5 and Theorem 4.2.6](https://www.numdam.org/item/PMIHES_1971__40__5_0/) their rational local systems are semisimple, hence so are the complexifications and their summands. This gives a nonzero flat map from one stratum family, tensored with $\mathcal L$, to the protected variation. The map need not initially respect Hodge types.

Its Hodge components are again flat and are algebraic in de Rham cohomology. Indeed apply [the fixed-part theorem, Theorem 4.1.1(ii) and Corollary 4.1.2](https://www.numdam.org/item/PMIHES_1971__40__5_0/) to the smooth projective fiber product of that family with the original sextic family and the finite étale factor. Poincaré duality and Künneth realize the Hom system as a summand, up to a Tate twist. Each invariant Hodge component comes by restriction of a complex cohomology class on a smooth projective compactification of the product. Algebraic de Rham comparison and restriction give an algebraic horizontal map. The Künneth, character and duality operations here are algebraic on de Rham cohomology. This argument does not assert algebraicity of a Hodge cycle.

Any nonzero such homogeneous map is surjective by differential simplicity of the target. The three nonzero consecutive Hodge types of the target exclude the curve and point terms. The surface term has weight four after its Tate twist, with the same three possible types, so the needed homogeneous map has bidegree $(0,0)$. By the polarization we get a direct summand of $H^2(D^{[1]})$ isomorphic to
$$
                      \mathcal X(1)\otimes\mathcal L^{-1}.
$$
Here one may use a single orbit of boundary components under continuation on the base. The projection from at least one such orbit is nonzero and the same argument applies. Complex conjugation gives another summand with opposite twist. These summands are disjoint since the scalar monodromies about $a=0$ are distinct. Their combined Hodge numbers are $(67,238,67)$, proving the stated bound. It applies to the **sum** over that orbit, not to every surface in the original affine equation. Exceptional and infinity components count as well.

### It suffices to inspect the poles of the $a$ component

On any smooth projective model use the larger open $Z^+$ where $H_a\Omega_0/z^5$ is regular. Intersect the earlier $Z^\circ$ with this open if necessary. Restriction induces a map
$$
 H^3(Z^+)/W_3\longrightarrow H^3(Z^\circ)/W_3
$$
compatible with all three derivatives. Its image contains the boundary vector in (1) and hence its full differential span. The same rank-186 subquotient must therefore occur in the larger open's boundary quotient, whether or not (1) holds in the larger open. The preceding weight argument applies to this subquotient. Resolving the polar divisor on a smooth threefold by blowups in smooth centers adds only exceptional surfaces birational to ruled or rational surfaces. These have geometric genus zero. Consequently one orbit of **actual polar divisors of this three-form** on that smooth model, with its components resolved, must supply the indicated variation. Poles confined to $H_r,H_c,H_d$ cannot supply it.

### Which deck character is needed

Take the open and the projective model equivariantly for $\sigma:z\mapsto\zeta z$, as one can by resolving equivariantly in characteristic zero. The class $[H_a\Omega_0/z^5]$ has eigenvalue $\zeta$ under pullback. So does the image of $\Phi$, since $\sigma$ changes $(V',U')$ to $(\zeta^{-2}V',\zeta^{-3}U')$. The rank-186 test therefore applies within this eigenspace. The weight and fixed-part arguments commute with projection to it. Use a single orbit of polar components under the joint action of monodromy and the deck group. Its $\zeta$ part must contain $\mathcal X(1)\otimes\mathcal L^{-1}$, and its conjugate part must contain the conjugate variation. In particular, an orbit on which a nonidentity deck power acts pointwise on each component cannot supply this summand.

## An exact test for a moving pole

For the converse let $Z^\circ$ be the **full** inverse image of a principal open in $\mathbb A^3_{r,c,d}$ with $A,E,\Delta$ units. These opens suffice for arbitrary rational poles, since one can shrink by removing the poles of the coefficients. Use subscripts $\zeta$ for the eigenspace of $\sigma^*$ with eigenvalue $\zeta$.

### The entire compact part

In this case
$$
                         \Phi(\mathcal V)=W_3\mathcal H_\zeta .            \tag{5}
$$
To prove surjectivity use a smooth projective model of the graph of $\Gamma$ with all the maps, as in the definition of $\bar\Phi$, equivariant under the commuting sixth roots acting on $w,R,z$ separately. It suffices to verify (5) on the smooth complex fibers of the spread. Take $\lambda\in W_3\mathcal H_\zeta$ and lift it to an eigenclass $\bar\lambda$ on $\bar Z$ by averaging a compact lift. Let $\bar\eta$ denote the conjugate elliptic class. On the completed graph put
$$
            \theta=\pi^*\bar\lambda\smile\phi^*\bar\eta,\qquad
            \lambda_W=e_*\theta .
$$
The product is invariant under $z\mapsto\zeta z$ since the two factors have opposite characters. The action on $w$ fixes the product, while $R\mapsto\zeta R$ scales it by $\zeta^4$ since the elliptic differential scales by $\zeta^2$. Thus $\lambda_W\in\mathcal V$.

Away from $w=0,\infty$ in $\Gamma$, the map $e$ is just the finite étale $z$ cover of an open of $W$. The inverse coordinates without $z$ are obtained by setting $v=1$ and dividing by the indicated powers of $w$. No extra part of the completed graph lies over this open, since the finite family there is proper and dense in its inverse image. Hence $e^*\lambda_W=6\theta$ there by the sum over deck transformations.

The discrepancy on $\Gamma$ is therefore in the image of the Gysin map from the two disjoint smooth divisors at $0,\infty$. It lies in $W_4$ and is invariant under the $z$ action. By strictness of the mixed Hodge sequence and finite averaging, only $W_2H^2$ of the two divisors modulo that action is needed, with the Gysin twist. At zero the quotient has $R^6=E=1+a\beta^2$, so it is a union of opens of $\mathbb A^3$ on a general complex fiber. At infinity put $\gamma=R/w^3$. Then $\gamma^6=c^6+d^6\ne0$. Using $(c/\gamma,d/\gamma)$ identifies the quotient with an open of
$$
     \mathbb A^1\times\mathbb G_m\times\{C_1^6+C_2^6=1\}.
$$
Both have $W_2H^2=0$. Indeed in the second case the degree-two cohomology of the product compactification by two projective lines and a smooth projective curve is generated by point classes from the factors, each representable at the boundary. The affine three-space case follows in the same way. Thus $e^*\lambda_W=6\theta$ on all of $\Gamma$.

Finally $\phi$ has degree 36 on a fiber. Its only points over elliptic infinity are the 18 zeros of $R$, each of order two over that point by the fourth-order pole of $V'$. Applying $\Phi$ to $\lambda_W$ gives $6\cdot36\int\bar\eta\wedge\eta$ times $\lambda$, a nonzero multiple. This proves (5).

### Sufficiency of a nonzero intersection

Use the map $\partial$ on $\ker(\delta\mid\mathcal B_\zeta)$ with the inverse in (5). Then on this open the exact test is
$$
                     \operatorname{im}\partial\ \cap\
                       \mathcal T(\mathcal X)\ne 0 .                      \tag{6}
$$
Necessity follows from (1) and (3) for any solution regular on this open. Conversely, the intersection is stable under both coefficient derivatives. By simplicity and injectivity of $\mathcal T$, (6) implies that the entire $\mathcal T(\mathcal X)$ is hit. Choose any first-layer source $N$ and the value in (3), with its scalar. Take a lift of the corresponding boundary class. Its $\delta$ derivative differs from $[S\Omega_0/z^5]$ by an element of $\delta W_3\mathcal H_\zeta$ by (5). Subtract the corresponding compact class from the lift. This gives a solution of (1) in $\mathcal H_\zeta$.

The threefold is smooth affine and étale over its chosen base open. Its de Rham cohomology in degree three is the quotient of regular three-forms by derivatives of regular two-forms. Projecting to the deck character gives a representative $H_a\Omega_0/z^5$. The exact error in (1) has a regular two-form primitive in the same character, with the three signed coordinate coefficients of the form $H_i/z^5$. All four $H_i$ descend to the base by invariance. This is the required solution of the plane equation. In particular a nonzero intersection for **one** principal open implies existence of the protected certificate by the [specialization argument](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate). No such intersection has been exhibited.

## Replay and use

Run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_boundary.py
~~~

The replay checks the two commutators, four initial $T$ relations, the monomial counts and factorizations, end commutant and middle elimination, the second-order obstruction and the leading multiplication. The end rank was also reproduced modulo 1009 and 10007, the leading rank over $\mathbb Q$ and the three obstruction coefficients using the last eligible exponent instead of the first. The geometric trace, extension and Hodge arguments are mathematical proofs for review.

For a proposed support, examine its surface families and monodromy on holomorphic two-forms, including the compactification and resolutions. A plausible candidate should admit the indicated finite twist as $a$ varies and a nontrivial compact connecting class measured by $\partial$. Finding a large geometric genus alone does not give such a class.
