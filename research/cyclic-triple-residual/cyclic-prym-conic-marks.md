# A nonzero return through two moving branch points

**Construction for review on the fixed complex fourfold.** There is a family of spatial conics with **two independently moving marks on a fixed elliptic curve**. The two endpoint evaluations on the sextic are both dominant. A small translation of either mark gives two moving points of the sextic per parameter. Use their sum, including all sheets in both directions. The resulting compact correspondence back on the original sextic acts by a **strictly positive integer** on the protected pair. The proof uses its action on top forms, without expanding the correspondence or computing the integer.

This gives a nonzero physical return for a middle-dimensional correspondence. The input still has degree four. A contribution **from degree two with support** would give the [protected certificate](../../data/cyclic-triple-residual/instance.rec) and solve the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term). We do not yet have this contribution. Below, (8) tests for it using the new top form and **any two one-forms** on a cover. Two elliptic one-forms are already present. Formula (9) uses just those two and a two-form.

The construction uses the [frame method](cyclic-prym-frame-product.md), the [two-cube pencil](cyclic-prym-wave-reciprocal.md), the [simultaneous-mark tests](cyclic-prym-simultaneous.md) and the [arithmetic wedge argument](cyclic-prym-wedge.md). The [replay](cyclic_prym_conic_marks.py) verifies the étale chart and residue calculation. Prepared with OpenAI Codex assistance.

## A fourfold of conics

Use the spatial coordinates $(u,v,x,y,w)$, $k=5/7$ and
$$
 \begin{aligned}
 L&=k(u^3+uyw+vxy),\qquad
 M=\sum_{\rm spatial} x_i^6+k(u^3vxy+u^2w^2xy+uvy^3w),\\
 F&=T^6+L T^3+M,\qquad X=V(F).
 \end{aligned}
$$
Choose three five-vectors $P,B,R$ and a binary cubic $A$, with affine forms
$$
 h(s)=P+sB+s^2R,\qquad A(r)=\sum_{j=0}^3 a_j r^j,\qquad
 Z(s)=A(s^2),\quad C(s)=7(2Z+L(h)).
$$
Impose the thirteen coefficient equations
$$
                  7(Z^2+L(h)Z+M(h))=0.                              \tag{1}
$$
Use the open where the three vectors are independent and $Z,C$ have degree six, simple zeros and no common zeros, and are nonzero at zero. Fix $P_u=2,B_u=7$ for scaling. On the component specified below this leaves four parameters. We take finite extensions to frame the cubic and the marks.

The smooth proper curve $D$ with $T^3=Z(s)$ has genus four by Riemann–Hurwitz. Use $T/s^2$ at infinity. There are maps
$$
                 D\longrightarrow X,\quad(s,T)\mapsto(h(s),T),
    \qquad D\longrightarrow E_A,\quad(s,T)\mapsto(s^2,T)
$$
where $E_A$ has equation $U^3=A(r)$. Use $U/r$ at infinity. The latter map has degree two. Its ramification points are the three points over each of $0,\infty$ in the $s$-line. Make a binary linear change in the cubic to identify $E_A$ with $E\colon U^3=1+r^3$, equivariantly for the rotations of $U$. Such a change exists after finite extension by matching three roots and scaling. Choose one mark at each end on $E$, adjoining the two cube roots as necessary. Write $N$ for a smooth projective model with all maps resolved. We use one component over the specified chart. Write
$$
  g_0,g_\infty:N\to E,\qquad f_0,f_\infty:N\to X
$$
for the elliptic marks and the corresponding evaluations. They come from $(0,\sqrt[3]{a_0})$ and $(\infty,\sqrt[3]{a_3})$ in the two charts. The normalization of $P,B$ uses the two invertible scalings of the spatial vector and the parameter $s$. It suffices throughout to work on this slice.

## A compact three-form and its pointwise calculation

Let $\eta=dr/U^2$ on the fixed curve, $\eta_i=g_i^*\eta$, and $\omega$ a primitive cube root of unity. Denote the correspondence from $X$ to $N\times E$ obtained by closing the family of the two maps by $J^*$. More precisely, use the cycle on $(N\times E)\times X$ pushed forward from the family, and use pullback from $X$, intersection and pushforward to $N\times E$. Compactify and resolve the graph if necessary. On a dense open of $N$ the entire family of proper curves gives this cycle. For each of $Q=uw,vx,vy$ let
$$
    \gamma_Q=[T(2T^3+L)Q]_X,\qquad
    J^*\gamma_Q=\Psi_Q\otimes[\bar\eta],\quad
                          \Psi_Q\in H^{3,0}(N).                       \tag{2}
$$
Indeed these [quadratic classes](cyclic-prym-dual.md) are of type $(3,1)$ with pullback eigenvalue $\omega^2$ for rotation of $T$. Only $H^{0,1}(E)$ has this eigenvalue for rotation of $U$. Equivariance holds on the compact cycle by closure. In particular $\Psi_Q$ is holomorphic on a proper model.

Use four parameters $b_j$, indexed from zero. Put $h_j=\partial_{b_j}h$ at fixed $s$, and use the signed three-form coordinates in which the coefficient of $db_0\wedge\cdots\widehat{db_j}\cdots\wedge db_3$ is the $j$-th entry. Define
$$
 \begin{aligned}
 P_j(s)&=\frac{(-1)^j\det[h,h_s,h_0,\ldots,\widehat{h_j},\ldots,h_3]}{C(s)},\\
 L_{Qj}&=\sum_{Z(\alpha)=0}
               \frac{\alpha\,Q(h(\alpha))P_j(\alpha)}{Z'(\alpha)^2},\\
 W_j(r)&=-\frac{\partial_{b_j} A(r)}{A'(r)}\pmod{A(r)},\qquad
                                      \deg W_j\le2 .                   \tag{3}
 \end{aligned}
$$
The $P_j$ are quadratics or lower. At each root of $C$ the columns are annihilated by the nonzero spatial gradient, using smoothness, (1) and Euler. The determinant has degree at most eight since the possible degree-nine term uses the proportional leading columns of $h,h_s$.

Write $\kappa\,dr/U^2$ for the relative differential of the fixed elliptic curve in the $A$ coordinates, with $\kappa$ a nonzero frame scalar. Then $\Psi_Q$ has entries proportional to
$$
             \kappa\,(-1)^j L_{Qj} ,
$$
with a common nonzero constant from normalization. The two rows of the $\eta_i$, up to nonzero scalar factors for each row, are
$$
             K_{0j}=W_j(0),\qquad K_{\infty j}=[r^2]W_j .              \tag{4}
$$
Indeed the infinitesimal projective field transporting the three roots at fixed elliptic coordinate is determined by its values at those roots, hence is $W_j\partial_r$. Use $1/r$ at the second mark. Consequently the entries of $LK^{\mathsf t}$ test the top forms $\Psi_Q\wedge\eta_i$.

Here are details of the compact computation in (3). Cup (2) with $\eta$ and integrate along $E$. Equivalently integrate the pulled-back Čech normal class times the elliptic differential on the proper conic cover. As in the [compact frame computation](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic), use a lift in $T$ away from $F_T=0$ and one in a spatial coordinate $l$ with $F_l\ne0$ near a zero. Their contraction uses the projective volume with these two slots removed and scalar
$$
                     \frac{T(2T^3+L)Q}{F_T F_l}
                       =\frac{Q}{3T F_l}.
$$
There are no remaining poles at $C=0$. At $T=0$ use $T$ as local coordinate, holding it fixed in the parameter columns. Replace each $h_j$ by $h_j-h_s(\partial_{b_j}Z)/Z'$ there. This does not change the determinant against $h_s$. At the root the corrected columns and $h$ are killed by the spatial gradient, which pairs with $h_s$ to give $-CZ'/7$. Replacing $h_s$ by the coordinate vector $e_l$ and dividing by $F_l$ thus gives the original determinant times $-7/(CZ')$. The identity also holds for dependent columns, when both determinants vanish. The elliptic differential has relative part $6s\kappa\,dT/Z'$. Its horizontal part vanishes at the root, since the point on $E$ there is fixed under the rotation and varies in a finite set. Taking the residues yields (3), including the sum over both square roots of each cubic zero. There is no infinity pole by the open conditions. Proper pushforward over the smooth open computes the restriction of the compact form, so the calculation determines $\Psi_Q$ everywhere.

## An étale witness

Use the following point modulo $11$ with the factor seven in (1).
$$
 \begin{array}{c|rrrrr}
 P&2&4&2&3&5\\
 B&7&3&7&7&3\\
 R&4&10&10&9&8
 \end{array}
             \qquad A=6+9r+10r^2+8r^3 .
$$
The [replay](cyclic_prym_conic_marks.py) checks the equation and all the open conditions. Order the variables by $P,B,R,a$, and the equations by increasing $s$-degree. Take the two Jacobian minors omitting first $P,B_u$ and then $R,B_u$. They are respectively **5 and 10**. Use $b=(P_v,P_x,P_y,P_w)$ for the first étale chart. The second minor tests the other endpoint, with $R_u$ held fixed for scaling in place of $P_u$. Indeed the $s$ and common scalings act on $(P_u,B_u,R_u)$ with characters $(1,0),(1,1),(1,2)$ respectively. Either pair with $B_u$ is a local slice. The auxiliary root and frame choices are étale here. In each spatial endpoint chart the other four spatial values give étale coordinates on $X$ since $T$ and $C$ are units. In particular both $f_i$ are dominant generically finite.

The matrices of (3)–(4) in the order $uw,vx,vy$ are
$$
 L=\begin{pmatrix}4&7&10&6\\3&5&7&5\\4&9&1&0\end{pmatrix},\qquad
 K=\begin{pmatrix}0&0&2&1\\9&8&7&9\end{pmatrix},\qquad
 LK^{\mathsf t}=\begin{pmatrix}4&7\\8&7\\2&5\end{pmatrix}.             \tag{5}
$$
The replay checks each sum by both interpolation and the trace of multiplication modulo $Z$. The two ranks are three and two. To pass to characteristic zero fix integral lifts of the four $b$ coordinates and use the first minor to lift the remaining thirteen entries. This gives an algebraic point since the solution with these coordinates fixed is isolated. The same minor gives a four-dimensional smooth germ with $b$ free. All denominators used in the matrices are units in the local calculation, so the indicated ranks and nonvanishings hold at the generic point of this component over characteristic zero. In particular $(g_0,g_\infty)$ dominates $E^2$. Any simultaneous choice of the frame and the marks over this component gives the nonvanishings on its finite cover.

## The full return on the sextic

Use either $i=0$ or $i=\infty$. Translate by a **general constant** $e\in E$, and take both preimages in $D$ of $g_i+e$. Call the resulting correspondence on $N\times X$ $K_i$ and use $K_i^*$ from $X$ to $N$. Then
$$
   K_i^*\gamma_Q=\Psi_Q\wedge[\bar\eta_i],\qquad
   \boxed{\quad K_{i*}K_i^*\big|_V=c_i\,1_V,\qquad
                                      c_i\in\mathbb Z_{>0} .\quad}    \tag{6}
$$
Here $K_{i*}$ is transpose and $V$ is the [protected rational pair](cyclic-prym-single.md). All branches of this correspondence must be used, including their actual degrees.

For precision resolve the total incidence of dimension five with maps to $N,E,X$. Write $\pi,l$ for the maps to $N,E$. Use the fiber at $e$ of $l-g_i\pi$. Its class is the pullback of the graph of $g_i+e$ in $N\times E$. Over a dense open of $N$ the incidence is the proper family of smooth curves, finite of degree two over the elliptic product. The complement upstairs has dimension at most four, so a general fiber meets it in dimension at most three. Generic smoothness applies. The fiber cycle therefore consists entirely of closures of the indicated moving sheets. They are generically distinct since a general translate avoids the branch points at the generic base point. By the projection formula the cohomology pullback is restriction of (2) along the graph. Translation preserves the differential class. This proves the first identity of (6).

In fact the moving evaluation is dominant on a general fiber even component by component. On the total incidence consider the map to $E\times X$ given by $(l-g_i\pi,\mathrm{evaluation})$. At the marked section on the smooth open, the differential in the $E$ coordinate vanishes, but in a transverse coordinate on the conic cover the first map has a double zero with unit leading coefficient. This follows from $r=s^2$ or its inverse in the infinity chart. The second map is étale on the section at a general point by the endpoint minors. Thus the joint map has rank five off the section nearby, by taking the four coordinates from $X$ together with the transverse coordinate first. The locus where this fails has dimension at most four on the integral total space. A general fiber again meets it in dimension at most three, proving dominance on each component.

Now for $\gamma=\gamma_{vx}$ set $\Psi=\Psi_{vx}$. One has
$$
  \int_N K_i^*\gamma\smile\overline{K_i^*\gamma}
               =-\int_N (\Psi\wedge\eta_i)\wedge
                                  \overline{(\Psi\wedge\eta_i)}<0 .    \tag{7}
$$
The sign comes from interchanging one-forms. The strict inequality uses (5) and positivity on top forms. The left side pairs the **full push back** to $X$ with $\bar\gamma$. The [correspondence scalar argument](cyclic-prym-degree.md#the-matrix-for-several-maps) applies to this integral algebraic correspondence. It preserves $V$ and acts on one sign by an Eisenstein integer and on the other by its conjugate. Since $\int_X\gamma\smile\bar\gamma<0$ by primitivity, the scalar in (7) divided by that number is real and strictly positive, proving (6).

### The untranslated mark and a support test

Over the good open the untranslated fiber gives twice the graph of $f_i$. Its compact cycle may have extra components over a proper subset of $N$. Thus $K_i^*\gamma-2f_i^*\gamma$ is supported there. Here one uses the equality of the point classes in $H^2(E)$ including the special value, with cycle multiplicities on the resolved incidence. We do not assert that the exceptional terms vanish separately.

If the certificate does not exist, then **every** integral degree-zero algebraic correspondence from $X$ to $N$ sends $\gamma$ to a class $\xi$ restricting to zero along every map from a smooth projective threefold. Indeed the composite on cohomology is given by a cycle on the threefold times $X$ of dimension three. Its transpose on $H^{0,2}$ gives supported classes in $H^{1,3}(X)$ orthogonal to $\gamma$ by the [single-support theorem](cyclic-prym-single.md). Duality gives the restriction claim. Thus $\xi$ is primitive by taking a smooth very ample section. If $\xi$ itself is supported, then it is orthogonal even to its conjugate, by the [weight sequence and resolution argument](cyclic-prym-fixed.md#a-kernel-defined-over-the-rationals) for the boundary and this same restriction claim. So it is zero by Hodge–Riemann.

Consequently a nonzero compact difference here suffices. A numerical sufficient test is $c_i\ne 4\deg f_i$. In fact equality of the two classes would give $c_i=4\deg f_i$ by their pairings. We have not determined whether any exceptional term contributes.

## A top form with two one-form slots

Fix either endpoint and put $\Lambda=\Psi\wedge\eta_i$. On some smooth projective fourfold $Y$ with $r:Y\to N$ generically finite dominant seek holomorphic forms $\theta$ of degree two and $\alpha,\beta$ of degree one such that
$$
                 \boxed{\quad
       \int_Y r^*\Lambda\wedge\overline{\theta\wedge\alpha\wedge\beta}
                                    \ne0 .\quad}                     \tag{8}
$$
Existence is **equivalent** to the protected certificate. Equivalently in the algebraic closure of $\mathbb C(N)$ the nonzero class of $\Lambda$ in the Kähler differential complex belongs to the cup image of $H^2\otimes H^1\otimes H^1$. The field version allows arbitrary poles on closed forms.

**Necessity.** A supported $\gamma$ is a sum of images from $H^{2,0}$ of smooth projective threefolds by the [fixed-member argument](cyclic-prym-fixed.md). After applying $J^*$ the compositions are represented by cycles of dimension four on those threefolds times $N\times E$. Resolve each and cup with $\eta$ before pushing to $N$. Thus $\Psi$ is a sum of pushforwards of products of holomorphic two-forms and elliptic one-forms. Terms not dominating $N$ give zero, since they have proper support and type $(3,0)$. The others give ordinary finite traces over the generic point. On a common finite normal extension this expresses $\Psi$ itself as a sum of products, by summing the embeddings with their coefficients. Wedge with $\eta_i$ and pair with the conjugate top form to get (8). This also gives the field identity.

Conversely a field identity of the stated kind implies (8). As in the [wedge argument](cyclic-prym-wedge.md#necessity-and-arbitrary-poles), use a smooth open on a common finite extension. By strictness for weights the compact input lies in the image of the bottom weights $2,1,1$, all coming from a compact model. Take type $(4,0)$ and use injectivity of restriction on that type. Positivity gives (8). In particular the field class of $\Lambda$ cannot vanish, by the same injectivity and (5).

**Sufficiency for elliptic forms.** Suppose $\alpha,\beta$ come from maps to $E$, up to constants. The product $r^*\eta_i\wedge\bar\beta$ is in the complex span of classes of fibers of maps to $E$. Use the two maps, their sum and a sum with one multiplied by $\omega$ to polarize, as in the [three surface tests](cyclic-prym-simultaneous.md#a-construction-on-a-surface-over-two-elliptic-parameters). Constant maps contribute zero. Thus on a smooth general fiber component $S$ of one such map we have a nonzero pairing of the restriction of $r^*\Psi\wedge\bar\alpha$ with $\bar\theta$. But this restriction is obtained from $\gamma$ via (2) and pullback by the map $S\to N\times E$ using $r$ and the map for $\alpha$. Its transpose gives a supported contribution on $X$ by a cycle of dimension three, as required.

**Why arbitrary one-forms work.** Write $J^*v=\sum b_j\otimes d_j$ for $v\in V$, with $d_j\in H^1(E)$ by the rotation characters. Put $l=g_i r$. Use the rational Hodge map
$$
 H^2(Y)\otimes V\longrightarrow
 \operatorname{Hom}\big(H^1(Y)^{\otimes2},H^1(E)^{\otimes2}\big)(-3)
$$
which on $\tau,v$ sends $x,y$ to the tensor obtained from
$$
       \sum_j d_j\otimes
            \left(z\longmapsto\int_Y\tau\smile x\smile y
                                      \smile r^*b_j\smile l^*z\right).
$$
Here identify the dual of $H^1(E)$ by the polarization. The trace gives twist $(-4)$ and duality gives $(1)$.

The whole image has type $(3,3)$. For precision the [width argument](cyclic-prym-wedge.md#a-width-argument-for-the-image) applies unchanged to this target. Spread and specialize the finite diagram of varieties, maps and cycles to a number field, preserving Hodge ranks of its image. In the connected simultaneous group at 37 the simple Lie ideal mapping to $\mathfrak{sl}_{186}$ on $V$ acts trivially on all constituents of the target since it acts trivially on those of each $H^1$. Use the reductive quotient and the Hodge–Tate grading as in the [global group calculation](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction). A constituent of $H^2(Y)$ pairing with $V$ to a trivial representation of that ideal must carry the opposite standard or dual factor. It occupies the whole range $[0,2]$, while on $V$ the range is $[1,3]$. On the contracted part the opposite traceless gradings cancel and the shifts sum to three. The remaining factors have width zero. Additivity on composition series and comparison give the assertion for the image. As in the one-form case we only specialize the diagram, with no field-of-definition assumption on the individual holomorphic forms.

By (8) the complex image contains a map nonzero on a pair of antiholomorphic one-forms with output in the $(0,2)$ line, after untwisting. Take $\tau=\bar\theta$, $v=\gamma$ and test against $z=\eta$. The image before evaluating on that pair is spanned by rational Hodge maps after untwisting. The following elementary point gives the needed control of the inputs.

For any of these rational Hodge maps, dualize its $(0,2)$ output functional and use polarizations. This gives a tensor in $H^{1,0}(Y)^{\otimes2}$ **defined over** $K=\mathbb Q(\omega)$ inside complexified rational cohomology, with the harmless Tate factors understood. Indeed the two one-dimensional eigenspaces on $E$ are defined over $K$, and the polarization pairs opposite types. Contract either slot against rational functionals. Each resulting vector in $H^{1,0}(Y)$ is defined over $K$ and comes, up to a scalar, from a map to $E$. To see this, map a $K$-basis vector of the holomorphic eigenspace of $E$ to that vector, and the conjugate basis vector to the conjugate. This descends to a rational Hodge map on $H^1$, realized up to a nonzero integer by a homomorphism from the Albanese to $E$, by the description of abelian varieties by polarized complex tori. Thus the tensor lies in the tensor square of the span of elliptic pullbacks, by taking contractions in both slots. This applies also to complex combinations. The Hodge pairing on that span is perfect against its conjugate, using a polarization from an ample class. Hence the original nonzero functional remains nonzero for some pair of conjugate elliptic pullbacks. This reduces (8) to the case already proved.

## A first input needing no new elliptic maps

Take $Y=N$ and $\alpha=\eta_0,\ \beta=\eta_\infty$. The test is whether
$$
           \Lambda\wedge\bar\eta_0\wedge\bar\eta_\infty
                           \ne0\quad\text{in }H^2(N,\omega_N).        \tag{9}
$$
On the smooth generic surface of $(g_0,g_\infty)$ this is equivalent to a constant period of $\Lambda/(\eta_0\wedge\eta_\infty)$ with nonzero value. More precisely, in the compact degree-two connection the relative form must lie outside the span of all its positive derivatives in the two invariant directions. This follows from the [two-parameter period argument](cyclic-prym-simultaneous.md#the-period-version) using all components and the invariant cycle theorem. The nonzero value in (5) ensures the relative form is nonzero. A constant period still has to be found.

For an alternative one can replace either mark in (8) by a new map after finite extension. It is enough to construct one-forms and a two-form, with the scalar detected by the compact pairing. The return in (6) shows why the conic family can test such a construction even after the full physical trace. It does not imply (9).

## Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_conic_marks.py
~~~

Use Python 3.10 or later with python-flint. Expect endpoint minors $5,10$, two independent marks, three independent residue rows and the last matrix in (5). The geometry of the incidences, Hodge arguments and comparison inputs are for review. No protected solution or Lean proof is claimed.
