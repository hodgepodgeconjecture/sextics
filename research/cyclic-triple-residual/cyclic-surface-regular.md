# The full Fermat projector on one surface with no one-forms

**Results for review over $\mathbb C$.** There is a smooth irreducible projective parameter surface $M$ with $H^1(M)=0$ and a connected effective family of lines with multiplicities on the Fermat fourfold. Its degree is **483,516**. It has two independent motions and its cylinder $L$ satisfies
$$
       \mathrm{pr}_{\rm prim} L^\dagger L|_{\rm prim}
                  =-1296^2\,d\,\mathrm{pr}_{V\oplus\bar V},\qquad d>0.
$$
Here $d$ is the explicitly specified common degree in Section 4. Thus all 67 protected holomorphic images survive, the two even sectors vanish, and the [one-form obstruction](cyclic-surface-tensor.md) is vacuous on this surface. This construction uses unordered lines and seven different surface factors. It is outside both the ordered-line and single diagonal quotient exclusions in the [boundary test](cyclic-surface-boundary.md).

**There is nevertheless an obstruction to deforming this cylinder over any nonconstant arithmetic arc with smooth parameter surface.** The component of the construction that carries $300300$ is a quotient with rational double points before resolution. Its projection persists in every infinitesimal deformation of $M$ if we allow the target to deform. The two middle images $313410,430401$ are orthogonal to the entire pullback from that target. Sections 5–7 prove this without assuming any symmetry in the deformation. Base ramification is allowed. The argument uses the specified $M$ and its defining equations. It does not cover arbitrary finite covers or degenerations of $M$.

We use the [box, sectors and adjoint conventions](cyclic-surface-test.md) and the [single join normalization](cyclic-surface-grids.md#1-curves-and-normalization). These results concern algebraic cycles, with no reducedness or embedded smoothing claim. The [protected instance](../../data/cyclic-triple-residual/instance.rec) remains open.

## 1. Two kinds of surface

Write $C$ for the Fermat plane sextic, $E$ for the Fermat surface in four coordinates, and take $\xi^6=-1$ with $\zeta=\xi^2$ primitive of order six. Use four copies $E_0,\ldots,E_3$ of $E$ and three copies $Q_0,Q_1,Q_2$ of the following smooth surface $Q$.

On $C\times C$ use coordinates $(a_0,a_1,a_2)$ and $(b_0,b_1,b_2)$. Quotient by the order-six action
$$
                     (a_0,b_0)\longmapsto(\zeta a_0,\zeta^{-1}b_0)
$$
fixing the other coordinates, and take the minimal resolution $Q$. The quotient is smooth away from the 36 points with $a_0=b_0=0$. There it has the local equation $uv=w^6$ with $u=a_0^6,v=b_0^6,w=a_0b_0$ in local coordinates. The residual diagonal group acts on the resolution. Both $E$ and $Q$ have no holomorphic one-forms. For $E$ use the hypersurface sequence. For $Q$ pull back rationally to $C\times C$. Invariance would require a form from one of the two quotient curves, each a projective line. Pullback is injective, and holomorphic forms on the product extend over the finitely many missing points.

Choose a very ample line bundle $H_i$ on each of the seven surfaces $R_i$, invariant in class under its full coordinate scaling group. For $E$ the hyperplane class suffices. For $Q$ one can tensor the translates of any very ample bundle. Write $a_i=H_i^2$. The index $i$ runs over all seven copies, and subscripts on $E,Q$ separately start at zero.

## 2. Assigning the 186 inputs

For each $h\in V$ in the Fermat box let $c=h+\mathbf 1$. Use any active split $P|P^c$, so $\sum_{i\in P}c_i=0\bmod 6$. Choose one of these two options.

* For a two-slot $P$, put the fixed endpoint $(\xi,1)$ in those slots in ascending order. Place the four coordinates of a point of $E_k$ in the other slots in a chosen order. The character $v$ on this factor is the list of the four corresponding digits of $c$. In the matching we additionally require $v_0+v_1\ne 0\bmod 6$.
* For two triples, choose their order and an ordering within each, giving a permutation of the six slots. Place $a,b$ in that order. The character $v$ is $c$ in this same order. Require $v_0=v_3$ for descent to $Q_k$.

Each option initially specifies a **single line upstairs**. The actual cycle uses its orbit, described below. Require $v\ne-v$ modulo six and assign distinct unordered pairs $\{v,-v\}$ within each copy. The [replay](cyclic_surface_regular.py) constructs a matching by augmenting paths and independently checks distinctness of the 372 oriented outputs. The numbers assigned are

| Factor | First | Middle | Last |
|---|---:|---:|---:|
| $E_0$ | 3 | 24 | 3 |
| $E_1$ | 3 | 23 | 3 |
| $E_2$ | 3 | 22 | 3 |
| $E_3$ | 3 | 20 | 3 |
| $Q_0$ | 11 | 10 | 7 |
| $Q_1$ | 10 | 10 | 4 |
| $Q_2$ | 8 | 10 | 3 |

Three specific assignments will be important.

| Input | Factor | Character | Split | Coordinate order |
|---|---|---|---|---|
| $300300$ | $Q_0$ | $114114$ | $012$ | $120453$ |
| $313410$ | $E_3$ | $2145$ | $01$ | $4523$ |
| $430401$ | $E_1$ | $1155$ | $15$ | $2403$ |

## 3. Actual effective connected cycles

For each assignment take all the translates by coordinate scalings modulo the two block scalars. Give the translate by $g$ multiplicity
$$
                    2+\zeta^{c\cdot g}+\zeta^{-c\cdot g}.
$$
The list of values by phase is $(4,3,1,0,1,3)$. There are $6^4=1296$ translates before dropping the zeros. The expression is independent of representatives since the block sums vanish. For a triple pair the order-six action of Section 1 preserves the multiplicities by $v_0=v_3$. Thus the unordered cycle descends.

On primitive cohomology this orbit contributes 1,296 times the initial cylinder on the assigned label and its conjugate, and zero on all other labels. Indeed the four digits away from one slot per block determine the full active character by the block sums. The constant Fourier coefficient sees no primitive character. The replay checks all 186 four-dimensional transforms in the sixth-root integer ring.

The normalized adjoint scalar for the initial two-slot join on $E$ is $-1$ on the active character. For triples it is $-6$ on $C\times C$, and division by the degree six gives $-1$ on $Q$ for the descended normalized contribution. More precisely, pull back the orbit correspondence to a common resolution of the product and quotient maps and compare there. A cycle of unordered lines defines its correspondence by taking the incidence with multiplicities. For a generically finite ordering map this can equivalently be computed by pushforward and division by the degree. The families have finite sets of lines over each parameter and pure one-dimensional cycle fibers. In the fiberwise pullback comparison the intersection with the graph has the expected dimension, and a component over a proper subset of the parameter surface has dimension too small to contribute. Thus the comparison includes middle classes. Pairings of two pulled classes multiply by the degree. This also proves the stated character description on $Q$, by equivariance and injectivity of pullback.

### Connecting the support without changing the cylinder

For any four-coordinate endpoint and any complementary pair of slots, the six joins obtained by using **all six** two-slot endpoints have zero sum of cylinders on primitive cohomology. A nonzero digit on the pair makes the six phases sum to zero. This identity holds on the entire four-coordinate Fermat surface and after pullback. We use these groups of six as follows.

1. On $E_0$ start with the pair $01$ and the four coordinates in slots $2345$. Add the group of six. Process the other fourteen pairs in lexicographic order. For a new pair $\{r,j\}$ choose an earlier pair $\{r,i\}$ sharing a slot, and replace slot $j$ of its four-coordinate endpoint by slot $i$ with the same value. Add the new group of six. Lines with $Z_r=\xi Z_i$ and $Z_r=\xi Z_j$ from the two groups meet by taking $Z_i=Z_j$. Each group is connected at its four-coordinate endpoint. Together they meet every possible fixed two-slot endpoint, hence every retained line on every $E_k$.
2. For each triple assignment the support is connected. Its graph has the 36 endpoint translates on each side as vertices. Every vertex is adjacent to more than half the other side, as checked in the replay. In fact a character on either triple has order at least three, since three nonzero digits all of order two cannot have zero sum. At most a third of the neighbors are lost to the zero multiplicity. The initial line has multiplicity four. Intersect it with $a_0$ and $b_0$ slots in ratio $\xi$, and take the four-coordinate endpoint
   $$
                        (\xi b_0a_1,\xi b_0a_2,a_0b_1,a_0b_2)
   $$
   in the corresponding slots. Include the group of six on this endpoint and on the two others in its orbit under the quotient action. The ratio between the two blocks changes by $\zeta^{-2}$, giving three choices. This adds eighteen lines and connects the triple orbit to the groups in step 1.

For the last step the unordered triple of endpoints extends to $Q$. Only the 36 simultaneous zeros require checking. Locally the triple depends regularly on the cubed ratio $[b_0^3:a_0^3]$ and the remaining coordinates, since it consists of all three cube roots of that ratio. The ratio function is $v/w^3$. On the resolution of $uv=w^6$ the consecutive orders of $(u,v,w)$ along the seven boundary rays are $(6-j,j,1)$ for $0\le j\le6$ in one orientation. On each chart the two orders of $v/w^3$ are of the same weak sign. Thus the ratio or its inverse is regular. Equivalently in chart coordinates $r,s$ one has $w=rs$, $v=r^j s^{j+1}$ for $0\le j<6$. The six-line cancellation for these connectors can be checked after a generically finite ordering and resolution, then descends by injectivity.

The degree of the resulting sum is
$$
            186\cdot2\cdot1296+73\cdot18+15\cdot6
                            =483516 .
$$
Coincidences are counted additively. The construction is a morphism to unordered effective cycles by addition of the indicated multisets of lines. Connectedness holds at general parameters by the displayed intersections, and persists by proper specialization of the finite line lists after ordering.

## 4. Coupling the seven factors on a regular surface

Let $B=\mathbb P^2$, with hyperplane class $x$. On $B\times\prod_i R_i$ take for each $i$ two general divisors from $B\times R_i$ of classes
$$
                            H_i+x,\qquad H_i+a_i x.
$$
Their intersection $M$ is a smooth projective surface by successive Bertini for the basepoint-free systems. Over a general point of $B$ each factor contributes $a_i$ transverse points. Equivalently the total class is
$$
                  \prod_i\big(H_i^2+(1+a_i)x H_i+a_i x^2\big).     \tag{1}
$$
The intersection has the expected dimension since on any remaining component a general member either cuts a divisor or misses the component. All its projections $g_i:M\to R_i$ are generically finite of the **same degree**
$$
                                d=\prod_i a_i.
$$
Indeed the degree over $R_i$ uses $a_i x^2$ from factor $i$ and $H_j^2$ from every other one.

For connectedness and regularity take the Koszul resolution of $\mathcal O_M$. In its term of index $-p<0$ let $r$ be the number of factors involved, so $p\le 2r$. The plane bundle is strictly negative and each involved surface has a negative multiple of its very ample bundle. Their cohomology vanishes below degree two by the projective plane formula and Serre duality with Kodaira vanishing. Künneth therefore gives no cohomology in degrees below $2+2r\ge p+2$. This proves
$$
           H^0(M,\mathcal O_M)=\mathbb C,\qquad H^1(M,\mathcal O_M)=0
$$
by the resolution and Section 1. In particular $M$ is irreducible and $H^1(M,\mathbb Q)=0$.

For classes $z_i,z_j$ of degree two on **different** factors, (1) gives
$$
 \int_M g_i^*z_i\,g_j^*z_j
      =(1+a_i)(1+a_j)\prod_{k\ne i,j}a_k
             \left(\int_{R_i}z_i H_i\right)\left(\int_{R_j}z_j H_j\right).  \tag{2}
$$
Every assigned image has a nontrivial diagonal character on its factor, so its pairing with the invariant polarization is zero. Thus each such image is orthogonal to the **whole** pullback from every other factor. Within a factor the different oriented characters are pairwise orthogonal for the Hermitian pairing. This proves the adjoint formula including all off-diagonal equations. The replay verifies the seven and twenty-one coefficients in (1) used for these conclusions.

All joins vary through dominant maps to their endpoint surfaces after ordering. This follows by generic finiteness of the projections and the two endpoint constructions. For the eighteen-line additions use the finite crossing map given by the displayed four-coordinate endpoint. Varying the two endpoint parameters gives independent motions modulo the line at a general interior point, as in the [single-surface construction](cyclic-surface-single.md#2-orbits-of-joins-and-actual-motions). Ordering a chosen line from the multiset involves only finite choice. The general lines have no coordinate identically zero. In particular this is an actual two-dimensional family of effective cycles at Fermat.

## 5. A vanishing on the resolved quotient

This section proves the input needed to deform the projection to $Q_0$. For an invariant very ample class $H$ on $Q$,
$$
                     H^1(Q,T_Q(-2H))=0.                            \tag{3}
$$
The proof works for every polarization chosen in Section 1.

Use the projection $f:Q\to\mathbb P^1\times\mathbb P^1$ forgetting the first slot on each curve and denote the pullback classes by $F_1,F_2$. Before resolution this is a cyclic cover obtained by taking the sixth root of the product of two binary sextics, one on each factor. Write $D$ for the reduced preimage of the six vertical and six horizontal branch fibers. It consists of their strict transforms and 36 chains of five exceptional curves. Each chain joins one vertical and one horizontal transform. The charts of Section 3 give simple normal crossings and
$$
 \mathcal O_Q(D)=\mathcal O_Q(F_1+F_2),\quad
 K_Q=3F_1+3F_2,\quad
 \Omega^1_Q(\log D)=\mathcal O_Q(4F_1)\oplus\mathcal O_Q(4F_2).
$$
Indeed the root $w$ vanishes to order one on every component. The logarithmic differentials of the base with its branch fibers pull back isomorphically, since the local monomial exponent matrices have nonzero determinant over $\mathbb C$, including at the resolution charts. Taking determinants gives the canonical formula. The strict transforms are rational with self-intersection $-5$ by adjunction, each mapping with degree one to a branch fiber. The exceptional curves are rational of self-intersection $-2$.

### Nefness of $H-D$

On the exceptional curves $D$ has degree zero and on the strict transforms it has degree one. Thus $H-D$ has nonnegative degree on every component of $D$. It is numerically a rational combination of those components, with coefficients $x_0$ on the six vertical transforms, $x_6$ on the six horizontal ones and $x_j$ on each exceptional curve in position $j$ from the vertical end.

To justify this description, average a representative over the coordinate group. In particular it is invariant under the residual cyclic deck group over the product of projective lines. Outside the exceptional curves any invariant rational divisor comes by pullback from the base with rational coefficients, by transitivity over each prime divisor and division by the ramification index. On the base one may use the branch fibers to represent the two divisor classes. The difference on $Q$ is supported on exceptional curves up to rational equivalence. Averaging again makes the coefficients constant at each position, since the two sets of six branch points are independently transitive and the group preserves the two directions.

The already known intersections with components of $D$ now imply
$$
 -5x_0+6x_1\ge0,\qquad
 x_{j-1}-2x_j+x_{j+1}\ge0\ (1\le j\le5),\qquad
 6x_5-5x_6\ge0.
$$
The differences are nondecreasing, so $6x_1\le5x_0+x_6$ and likewise from the other end. Both end coefficients are nonnegative. Also $x_j\ge x_0+j(x_1-x_0)\ge (1-j/6)x_0$. Thus all coefficients are nonnegative. The representative has nonnegative intersection with any other curve, proving nefness.

### Residues and the twisted cotangent

Set $J=K_Q+2H$. The logarithmic bundle twisted by $J$ has zero first cohomology by the splitting above and Kodaira vanishing. Its sections restrict surjectively to $D$, since after subtracting $D$ the two line bundles are still the canonical class plus ample classes
$$
                          H+(H-D)+4F_i .
$$
On $D$ the residue map to $\bigoplus_{\Gamma\subset D}\mathcal O_\Gamma$, before twisting, is onto with kernel $\bigoplus_{\Gamma\subset D}\Omega^1_\Gamma$ pushed forward from the components. At a crossing $rs=0$ the two logarithmic coefficients give the separate residues modulo $r$ and $s$ respectively. In the kernel their factors $r,s$ cancel the logarithmic denominators on the opposite branches, giving ordinary differentials there. This also describes the gluing with the smooth parts of the components. After twisting by $J$ the kernel has zero first cohomology since every component is rational and $J$ has degree at least two there. Consequently the global twisted logarithmic sections surject onto all the residues.

The usual residue sequence on $Q$ gives $H^1(Q,\Omega_Q^1\otimes\mathcal O_Q(J))=0$. Serre duality proves (3).

## 6. The projection deforms to every order

Let $g:M\to Q_0=Q$ be the source projection. We have
$$
 H^1(Q,T_Q)\xrightarrow{\ \sim\ }H^1(M,g^*T_Q),\qquad
 H^2(Q,T_Q)\hookrightarrow H^2(M,g^*T_Q).                         \tag{4}
$$
Tensor the Koszul resolution of Section 4 by the ambient pullback of $T_Q$. Use again a nonzero term of index $-p$ involving $r$ factors. If $Q_0$ does not occur in its defining equations, the same lower bound $2+2r$ holds. If it occurs once, replace one degree-two lower bound by one, using $H^0(T_Q(-H))=0$, and note $p\le 2r-1$. There are no vector fields on $Q$ since they lift off the quotient singularities to the product of the two curves, extend across finitely many points there and vanish. Multiplication by a nonzero section gives the twisted assertion. If $Q_0$ occurs twice, (3) restores the degree-two lower bound. In every case the cohomology starts at degree at least $p+2$. The ambient term has degree-one and degree-two cohomology as on $Q$, by Künneth and $H^0(T_Q)=0$. The edge maps give (4).

For clarity, consider any smooth deformation of $M$ over a disk. On each infinitesimal neighborhood of zero there exist compatible deformations of $Q$ and lifts of the map $g$. Here are the obstruction details for a small extension with square-zero kernel $I$ annihilated by the maximal ideal. Given a lift of the source and the previously constructed target and map, the obstruction to lifting the target is in $H^2(T_Q)\otimes I$. Its pullback vanishes in $H^2(g^*T_Q)\otimes I$. Indeed, lift target charts and their overlap isomorphisms locally, and lift the map locally by smoothness. The failure of the target cocycle on triple overlaps, composed with the map, is the Čech coboundary of the differences between the local map lifts on double overlaps, since the source already glues. One can refine the covers for this comparison. All differences are additive in the indicated tangent sheaves because the kernel is square-zero. Injectivity in (4) now permits the target to lift. With consistent target gluing, the differences of map lifts give a class of $H^1(g^*T_Q)\otimes I$. Changing the target gluing by a one-cocycle changes this class by its pullback. Surjectivity in (4) kills it. Adjusting the local maps by a zero-cochain then glues the lift.

We record the period consequence needed below. In flat coordinates on the actual smooth deformation of $M$ put $T=g^*H^2(Q,\mathbb C)$ at zero. To every finite order each holomorphic two-form pulled back from $Q$ lifts to a section of the moving $F^2$ with Taylor coefficients **all in $T$**. Here $H^1(K_Q)=0$ by regularity and duality, so holomorphic two-forms lift over each of the infinitesimal extensions by the restriction sequence for the relative canonical bundle. Pull them back by the lifted map. Relative holomorphic de Rham cohomology of a smooth infinitesimal deformation over $\mathbb C[\tau]/(\tau^{m+1})$ identifies with constant cohomology tensored with that ring, naturally for maps. Locally this is the Poincaré lemma in the fiber variables in a product chart over the nilpotent base. The constant sheaf with coefficients in the base ring resolves by the relative holomorphic de Rham complex. Maps on underlying spaces are their central maps. For the actual family of $M$ this is flat comparison reduced modulo $\tau^{m+1}$, and the lifted forms give sections of its Hodge bundle to this order by base change. This argument needs no convergence assertion about the target lifts.

## 7. The two arithmetic directions

Suppose the assigned cylinder extends horizontally as a Hodge map with a smooth projective deformation of $M$ over an arc
$$
            F=F_0+\tau^n(sS+bB)+O(\tau^{n+1}),\qquad
                 n>0,\quad (s,b)\ne(0,0).
$$
Here $B$ in the polynomial denotes the second arithmetic velocity. Apply the cylinder to the varying residue of $A=u^3x^3$. In flat coordinates the resulting $F^2$ section has constant term in $T$ by Section 2, zero terms in orders $1,\ldots,n-1$, and order-$n$ coefficient given by the central cylinder on the fourfold derivative.

This last coefficient must belong to $T+F^2(0)$. To see this, subtract the lift of the constant term from Section 6 through order $n$. The remainder has zero constant term. Until order $n$ each new leading coefficient still belongs to $T$ and lies in $F^2(0)$ by division by its power of the parameter. As $g^*$ is an injective Hodge map, such a coefficient is again pulled back from a holomorphic form on $Q$. Subtract its lift multiplied by the appropriate power and continue. At order $n$ this proves the claimed membership.

Both middle images in Section 2 are orthogonal to $T$ by (2), and pairing with their conjugates kills $F^2(0)$ by type. In the [arithmetic derivative](cyclic-surface-single.md#6-the-two-directions-of-the-arithmetic-plane) the unreduced coefficients on $313410,430401$ are respectively $s,b$ up to common nonzero normalization. Every other label pairs to zero with these two by the full adjoint calculation. Each diagonal pairing is nonzero. Hence $s=b=0$, a contradiction.

This example shows why vanishing of the one-form obstruction is insufficient. It also gives a test for the next construction. If a source factors through a surface projection and the two required derivative images leave the pullback, check (4) before attempting to smooth the curves. This leaves open other ways of coupling the factors in which this map has genuine obstructions to deformation, as well as semistable limits with additional components.

## 8. Changing the parameter surface by a cover

There is a first-order version on **every** smooth projective $N$ with a generically finite morphism $u:N\to M$ and pulled back central cylinder. Let $a=L(300300)$ and take $z$ to be the conjugate of either middle image on $M$. For any infinitesimal deformation class $\theta\in H^1(M,T_M)$,
$$
                          \int_M(\theta\mathbin{\lrcorner}a)\,z=0 .
$$
Indeed $a=g^*\alpha$, and $dg(\theta)$ in $H^1(M,g^*T_Q)$ is a pullback by (4). Contracting with $\alpha$ gives a class from $Q$, orthogonal to $z$ by (2).

For $\theta'\in H^1(N,T_N)$ take the trace of $du(\theta')\in H^1(N,u^*T_M)$ in $H^1(M,T_M)$. Concretely this trace is dual under Serre duality to pulling back a class of $H^1(M,\Omega^1_M\otimes K_M)$ with its canonical factor mapped to $K_N$ by the Jacobian. Consequently
$$
        \int_N(\theta'\mathbin{\lrcorner}u^*a)\,u^*z
            =\int_M(\operatorname{Tr}(du(\theta'))\mathbin{\lrcorner}a)\,z=0 .
$$
The identity follows also by writing the dual test as the bundle functional $v\mapsto(\iota_v a)\wedge z$. For $n=1$ the middle part of the derivative of the moving holomorphic two-form is given by the Kodaira–Spencer contraction up to sign. The arithmetic computation in Section 7, now multiplied by $\deg u$, contradicts this identity. No extension of $u$ was assumed.

For arbitrary $n$, the proof of Sections 6–7 still applies if
$$
      H^1(Q,T_Q)\longrightarrow H^1(N,(g u)^*T_Q)
$$
is onto. The required degree-two injectivity follows by Serre duality and trace, whose composite with pullback multiplies by the positive degree. In particular take a smooth cyclic cover of $M$ defined by a root of a section of $D_0^m$ for $D_0$ a sufficiently high power of a fixed ample bundle, $m\ge2$. The direct image of its structure sheaf is $\bigoplus_{j=0}^{m-1}D_0^{-j}$. By duality and Serre vanishing all the terms with $j>0$ give zero in $H^1(M,g^*T_Q\otimes D_0^{-j})$, as required. Point blowups also preserve the surjectivity by the projection formula. The argument leaves open the higher-order test for covers where this cohomology map fails to be onto.

## 9. One order less is enough

In fact for base order $n$ it suffices to lift $v=g u:N\to Q$ **through order $n-1$**, allowing the target to deform. This condition is automatic at $n=1$. We give the argument to isolate the next open computation.

Use subscripts $k$ for restrictions modulo $\tau^{k+1}$. Suppose $v_{n-1}$ exists for the given deformation $N_n$. Lift $Q_{n-1}$ to $Q_n$ by degree-two injectivity as in Section 6. Local lifts of $v_{n-1}$ differ by $\tau^n$ times a one-cocycle with class $\delta\in H^1(N,v^*T_Q)$. Let $\alpha$ be the source form on $Q$, including its Fourier multiplier. Lift it to a relative holomorphic two-form $\alpha_n$ on $Q_n$ so that its flat cohomology series pulled back by the **central** map $v$ agrees with the moving source cylinder through order $n-1$. This is possible by the subtraction argument of Section 7 applied one order at a time, since through order $n-1$ the pullbacks are holomorphic by the lifted map.

At order $n$ the discrepancy modulo $F^2(0)$ is, up to sign, the class of
$$
       \delta\ \longmapsto\ \iota_{\delta}\alpha
               \ \longmapsto\ H^1(N,\Omega_N^1),                 \tag{5}
$$
using $v^*\Omega_Q^1\to\Omega_N^1$ after contraction. Here is a direct de Rham verification. On each open chart pull back $\alpha_n$ by the chosen local lift. The resulting two-forms differ on overlaps by $\tau^n d(\iota_{\delta_{ij}}\alpha)$ with pullback on the remaining form slot. This follows from the infinitesimal pullback formula for closed forms. The local two-forms together with these overlap primitives times $\tau^n$ form a Čech–de Rham representative of the flat pullback. To see the comparison, choose a differentiable lift of the map through order $n$ by adjusting the local lifts by smooth vector fields along $v$ using a partition of unity. Relative smooth de Rham complexes in the fiber variables resolve the same constant sheaves over the truncated parameter ring. The differentiable map induces the central pullback on them. The local adjustments change the representative by a total coboundary by the same infinitesimal formula. Subtract the moving holomorphic cylinder. Modulo the top filtration only the overlap primitives remain. They already have factor $\tau^n$, so their degree-$n$ contribution is exactly (5) under the central Hodge identification.

Pair this coefficient with $u^*z$ as in Section 8. The trace of $\delta$ down to $M$ belongs to $H^1(M,g^*T_Q)$, hence comes from $Q$ by (4). The functional used for the trace is now $w\mapsto g^*(\iota_w\alpha)\wedge z$ with $w$ in $g^*T_Q$, pulling back the differential slot. Thus (5) pairs to zero by (2). The flat series from $Q$ itself is orthogonal to $u^*z$ at every order. This contradicts the arithmetic derivative for the two $z$ as before.

### A concrete test for double covers at base order two

Let $u$ be a smooth double cover with smooth branch $\Delta\in|2D_0|$, and let $a_h$ be the 67 central holomorphic images on $M$. Form the two maps
$$
\begin{aligned}
 \Phi:H^1(M,T_M(-D_0))&\longrightarrow
       \bigoplus_h H^1(M,\Omega_M^1(\log\Delta)(-D_0)),\\
 \Psi:H^1(M,T_M(-D_0))&\longrightarrow H^1(M,g^*T_Q(-D_0)).
\end{aligned}
$$
For $\Phi$ contract with each $a_h$ and include ordinary in logarithmic differentials. For $\Psi$ use $dg$. **If $\ker\Phi\subseteq\ker\Psi$, the quadratic arc is impossible.**

Indeed these are the anti-invariant parts of contraction and projection for the cover. In coordinates $z^2=y$ with the other coordinate $x$, the anti-invariant tangent fields have generators $z\partial_x,\partial_z$ whose images under $du$ are $z\partial_x,2z\partial_y$. Anti-invariant one-forms have generators $z\,dx,dz=z\,dy/(2y)$. This gives the indicated sheaves globally using the anti-invariant summand $\mathcal O_M(-D_0)$ of $u_*\mathcal O_N$. At base order two the first derivative of every protected holomorphic input is zero in flat coordinates, so the first parameter deformation must annihilate all 67 by contraction. The inclusion makes its anti-invariant image under $dv$ zero. The invariant part lands in $H^1(M,g^*T_Q)$ and is absorbed by deforming the target by (4). Thus $v$ lifts through order one, which suffices by the preceding argument. This gives a test on $M$ even for covers where the larger surjectivity condition of Section 8 fails.

## 10. Double covers from the source factor

The first low-degree test admits a separate solution at **every** arithmetic order. Let $A_0$ be a nef line bundle on $Q_0=Q$ and let $w:Q'\to Q$ be a double cover with smooth branch $Z\in|2A_0|$. Assume $Q'$ is connected and
$$
      H^0(Z,\mathcal O_Z(Z-2H))=0,                                  \tag{6}
$$
where $H$ is the polarization on $Q_0$. Take the smooth pullback $N=M\times_Q Q'$ with the pulled cylinder. Then no nonconstant arithmetic arc is possible with this smooth central parameter surface.

In particular take $A_0=F_1$ or $F_2$ in Section 5 and two distinct general smooth fibers as $Z$. Each smooth general fiber is a connected copy of the other plane sextic, by the product quotient description. The normal bundle on each branch fiber is trivial, so (6) follows from ampleness. The same proof works for $A_0=mF_i$ with $m>0$ and $2m$ distinct general fibers. We can choose both values regular also for the composite from $M$ by generic smoothness. The branched cover is connected. Another example of (6) is a smooth irreducible $Z$ with $A_0$ ample and $A_0^2<A_0 H$, by the negative restriction degree.

To prove the assertion replace just $Q$ by $Q'$ in the ambient product and pull back its two defining equations. This gives the fiber product $N$. The bundle $w^*H$ is ample since $w$ is finite. The Koszul resolution still applies, since the equations cut out a smooth surface of the expected dimension. The tangent decomposition seen in the local coordinates of Section 9 gives
$$
         w_*T_{Q'}=T_Q(-\log Z)\oplus T_Q(-A_0),
$$
where the first summand consists of fields tangent to the branch. Both summands have no global sections. For the second one use the logarithmic splitting of Section 5, which gives $T_Q\subset T_Q(-\log D)(D)$ by multiplication by a local equation of $D$. The latter splits into classes $-3F_1+F_2,F_1-3F_2$, each of negative degree on one moving fiber even after subtracting $A_0$.

After twisting the first summand by $-2H$, its first cohomology vanishes by (3), (6) and the tangent sequence with quotient $\mathcal O_Z(Z)$. For the second summand repeat Section 5 with $J$ replaced by $J+A_0$. Adding a nef class preserves the ampleness and component degree bounds used there. This proves $H^1(Q',T_{Q'}(-2w^*H))=0$. Thus (4) holds on $N$ for the projection to $Q'$ by the same Koszul bounds. The target may now be irregular. Holomorphic forms still lift to every order on a smooth infinitesimal deformation of a compact Kähler manifold. Indeed, over the order-$n$ base each relative Hodge cohomology group has complex dimension at most $(n+1)h^{p,q}$ by the successive restriction sequences. In total degree $k$ the de Rham dimension is $(n+1)b_k$ by the relative Poincaré lemma. This equals the sum of the upper bounds by the central Hodge decomposition. The Hodge to de Rham spectral sequence therefore forces equality for every group and surjectivity at each restriction, in particular for holomorphic two-forms.

The source pulls back from $Q'$. For a middle image $z$ on $M$ from either other factor, its pullback to $N$ is orthogonal to the entire pullback from $Q'$. Indeed the mixed intersection formula on the new product still has the vanishing factor $\int_{E_k}z_k H_k$ from the unchanged Fermat surface, regardless of the new degree on $Q'$. The two diagonal pairings simply double. Section 7 now gives the contradiction for every $n$.

There is also a useful restriction on branching systems. If $D_0=g^*A_0$ and $H^0(Q,2A_0-2H)=0$, then every branch section on $M$ comes from $Q$. Tensor the Koszul resolution by the ambient pullback of $2A_0$. In a negative term involving $r$ surfaces the lower cohomological bound is $2+2r$ if $Q$ is absent, and at least $2r$ otherwise. Only the terms with $p=2r$ and $Q$ involved could contribute in total degree zero, and there the required $H^0(Q,2A_0-2H)$ is zero. This proves the restriction assertion. In particular the ruling example covers the entire smooth branch system in that class.

### Branch bundles with a contribution from outside the source

Let $D_0$ on $M$ be the restriction of a sum of a nef $A_0$ from $Q$, a nonnegative multiple of $x$ from the plane and ample or trivial line bundles on the six other surfaces. Suppose at least one contribution outside $Q$ is nontrivial. Then
$$
                         H^1(M,g^*T_Q(-D_0))=0.
$$
Indeed, tensor the Koszul resolution as in Section 6 with the additional negative twist. For negative terms all the same bounds hold. Use the vanishing of sections of $T_Q(-A_0)$ and its negative $H$ twists just proved, and the extension of (3) by the nef summand $A_0$. Additional negative factors can only increase the Künneth lower bound. In the ambient term a strictly negative plane or anti-ample surface factor now forces cohomological degree at least two. Consequently Section 8 excludes all smooth double covers of this kind at every arithmetic order, independently of the branch section. The argument also works for smooth cyclic covers by applying it to every nontrivial power in the direct image.

## 11. Cyclic covers involving both rulings

Here is a case where one need not assume that every infinitesimal deformation preserves the projection. Let
$$
        A_0=k F_1+l F_2,\qquad k,l\ge1,\qquad D_0=g^*A_0 .
$$
Take any smooth cyclic cover $u:N\to M$ given by an $m$-th root with smooth branch $\Delta\in |mD_0|$, $m\ge2$. The branch need not come from $Q$. **The pulled cylinder is obstructed for all arithmetic orders.** We use the periods through the orders preceding the first arithmetic motion to control the possible failures to lift $v=g u$.

### Detecting a tangent class by the exceptional chains

Write $E_{\rm exc}$ for the union of the 36 chains on $Q$ and $A'=jA_0$ with $1\le j<m$. First,
$$
  H^1(Q,T_Q(-A'))\longrightarrow
     \bigoplus_{\Gamma\subset E_{\rm exc}}
                  H^1(\Gamma,\mathcal O_\Gamma(\Gamma-A'))          \tag{7}
$$
is injective. The sum runs over the individual exceptional curves. By the tangent sequence for a simple normal crossings divisor it suffices to show vanishing of $H^1(T_Q(-\log E_{\rm exc})(-A'))$. Equivalently by duality use the logarithmic cotangent with poles only on $E_{\rm exc}$ and twist $J'=K_Q+A'$.

For poles on all of $D$ in Section 5 the twisted logarithmic bundle has zero first cohomology. Indeed it splits into the pullbacks of the two line bundles of bidegrees $(7+jk,3+jl)$ and $(3+jk,7+jl)$. The singular cyclic cover has direct image of its structure sheaf equal to the sum of the six bundles of bidegrees $(-r,-r)$ for $0\le r\le5$, by the root equation. The resolution has no higher direct image of its structure sheaf since the singularities are rational double points. Every resulting bidegree has both entries at least $-1$, giving the vanishing.

The residues on the twelve nonexceptional branch transforms are onto on global sections. For the six vertical ones use sections pulled back from the first bidegree just listed. The logarithmic first summand has nonzero residue in its normal direction, multiplied by the ramification index. The transforms map isomorphically to the six fibers. Arbitrary prescribed sections of degree $3+jl$ there can be interpolated independently in the first coordinate since $7+jk\ge5$. These sections have zero horizontal residues. The other summand works in the opposite direction. Taking the kernel of these twelve residues leaves precisely the poles on $E_{\rm exc}$. This proves (7).

The source form $\alpha$ on $Q$ is nowhere zero as a **two-covector** along every exceptional chain. Its character $114114$ on $C\times C$ gives the product of the two forms with adjunction monomials $a_2^3,b_2^3$. At every simultaneous zero of $a_0,b_0$ the remaining coordinates are units. The form is a unit times $da_0\wedge db_0$. The unit is invariant and descends. In the coordinates of Sections 1 and 3,
$$
          da_0\wedge db_0=\tfrac16(du/u)\wedge dw
$$
pulls back to a nonzero constant times $dr\wedge ds$ on each resolution chart. Thus contraction with $\alpha$ identifies the normal bundle of each $\Gamma$ in (7) with $\Omega^1_\Gamma$.

### The branch and the obstruction class

The smooth branch $\Delta$ avoids every curve on $M$ mapping into the chains. Indeed $D_0$ is nef of positive square and has degree zero on each such curve. Such a curve has negative square by the Hodge index theorem. If it were a component of the smooth branch, it would be disjoint from the other components and have square $\Delta$ times that curve, hence zero. Otherwise the zero intersection implies disjointness.

The stronger version of (4) needed here is
$$
 H^1(Q,T_Q(-A'))\ \simeq\
                  H^1(M,g^*T_Q(-g^*A')).                            \tag{8}
$$
This is exactly the Koszul proof in Section 6, using the additional nef twist as in Section 10. In particular all nontrivial character parts of $H^1(N,v^*T_Q)$ come from the left sides of (8), by the cyclic direct image decomposition.

On each such part, contraction with the source form followed by pullback of the differential slot gives an **injection** into $H^1(N,\Omega_N^1)$. To check this, write the target part on $M$ as
$$
           H^1(M,\Omega^1_M(\log\Delta)(-jD_0)).
$$
Locally for $z^m=y$ the generators for this character are $z^j dx,z^j dy/y$, so the map from (8) is ordinary contraction downstairs followed by pullback and inclusion in logarithmic forms. For each $\Gamma$ in (7), take the normalization of a curve on $M$ mapping onto it. Such a curve exists by properness and generic finiteness of $g$. It misses $\Delta$, and $A'$ is trivial on $\Gamma$. Restricting the contracted class to this normalized curve and mapping to its ordinary differentials gives the pullback of the corresponding component of (7) under the normal-to-cotangent identification. Pullback on $H^1(\Omega^1)$ between these smooth curves is injective by positive degree. Thus vanishing forces every component of (7) to vanish, proving the injection.

Finally suppose the arithmetic motion has order $n$. Induct on $1\le b<n$ to lift $v$ through order $b$. Given order $b-1$, apply the discrepancy calculation (5) with $b$ in place of $n$. The arithmetic source is constant through order $b$ in flat coordinates. The comparison series pulled back from the target is invariant for the **central** deck group. Consequently (5) is zero in every nontrivial character. This comparison only uses the coefficient of the first difference, in the central Hodge space. No action on the moving surfaces is assumed. By the injection just proved the obstruction class $\delta$ is invariant. Its invariant part comes from $H^1(Q,T_Q)$ by (4) and can be removed by changing the lift of the target. This completes the induction. Section 9 now excludes the first nonzero arithmetic coefficient.

This calculation leaves branch bundles having nontrivial degrees along the exceptional chains without the vanishing of Section 10, as well as more general parameter covers and reducible limits, to be tested.

## Replay

Run the [single join and one-surface checks](cyclic-surface-single.md#replay), then from the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_regular.py
~~~

The script constructs every assignment in memory, verifies all the indicated Fourier and incidence computations and expands the coefficients of (1) used in the proof. The varieties are specified by general members of the given linear systems. The geometry and the deformation argument are written for review and have not been formalized in Lean.
