# A connected Fermat cycle on one parameter surface

**Results for review.** On the Fermat fiber of the [arithmetic plane](cyclic-two-parameter-simplicity.md), one irreducible smooth projective parameter surface carries an effective family of connected one-cycles with two independent motions. On primitive inputs its cylinder $L$ kills every sector outside $V\oplus\bar V$. Its adjoint product projected to primitive cohomology is
$$
                  -60{,}466{,}176\,\mathrm{pr}_{V\oplus\bar V}.
$$
This includes the off-diagonal equations and all $41+119+26$ protected labels, in particular $A=u^3x^3$. The construction uses positive line multiplicities and has degree $540{,}432$. It is a cycle construction. We make no reducedness or smoothing assertion.

**Both directions out of Fermat are obstructed for this correspondence with smooth parameter surface.** The two relevant derivative entries of $A$ give an identity matrix. A cup product subspace on the surface stays of Hodge type under smooth deformation in the sense of Section 5, and these entries leave that subspace. This excludes every nonconstant arc in the plane, even with ramification and after generically finite parameter covers as specified below. Section 7 extends this obstruction to a component of a semistable degeneration when the boundary curves on it are rational, regardless of contributions on the other components. General singular limits are open. The [protected member](../../data/cyclic-triple-residual/instance.rec) is $(5/7,0)$ with $q=1$. This calculation gives no certificate there.

## 1. A cover with two independent sixth roots

Write $F_T(z)=\sum_{i\in T}z_i^6$ and put
$$
 I=03,\quad J=1245,\quad K_4=014,\quad K_5=015.
$$
Use $\xi^6=-1$, with $\zeta=\xi^2$ primitive of order six. Start on the Fermat surface $E_J$ with homogeneous coordinates $z_1,z_2,z_4,z_5$. Adjoin two roots in homogeneous coordinates of the same weight,
$$
                 y_4^6=-F_{14}(z),\qquad y_5^6=-F_{15}(z).
$$
Equivalently divide each right side by $z_1^6$ to specify the function field. Each root has an order-one branch divisor where the other is unramified. Indeed each pairing of the four slots gives a reduced union of lines with prescribed ratios on its two pairs, and different pairings have no common line. Thus the extension has degree 36. Take a smooth projective model $M$ resolving all maps used below, and use the coordinate scalings of $y_4,y_5,z_1,z_2,z_4,z_5$ by sixth roots modulo common scalar. We can use a resolution of the simultaneous graphs and compute all pairings there.

The $I$ join has endpoints $(\xi,1)$ in slots $0,3$ and $z$ on $J$. For $t=4,5$ take the $K_t$ join through
$$
                Z_0=y_t,\qquad Z_3=y_t/\xi,\qquad Z_J=z .
$$
It meets the same $I$ join. Projecting to its endpoints gives
$$
                  M \longrightarrow Y_t=E_{K_t}\times E_{K_t^c}.
$$
The field of $Y_t$ is the intermediate extension obtained by adjoining $y_t$ alone. One recovers the displayed point from the two projective endpoints by setting $Z_0=\xi Z_3$. Hence the map to $Y_t$ has degree six. Each factor is a smooth plane sextic of genus ten.

## 2. Orbits of joins and actual motions

Take the following initial lines, each with **all** its diagonal translates. The list describes 45 orbits before combining any coincidences.

* Take the $I$ join and the eight neighbors of split $\{i,j\}$ for $i\in I,\ j\in J$. Use the point obtained from the $I$ join by imposing $Z_i=\xi Z_j$.
* For each $K=K_4,K_5$ take its join. For $i\in K,\ j\in K^c$ take the neighbor of split $P=\{i,j\}$ through $Z_i=\xi Z_j$ unless $P=I$, already included. Also take the neighbor of split $Q=K\mathbin{\triangle}\{i,j\}$ through $Z_i=Z_j$, the swapped join.

Splits are unordered, including when the displayed block is replaced by its complement. Each condition in the list is imposed on the named center line. For split $P$ the translation group $G_P$ is the six coordinate scalings modulo the two block scalars, of size $6^4=1296$. On the coordinate torus this acts freely on the line. A pair of crossing orbits meeting initially gives a path from a center line to its translate by scaling the neighboring block by $\zeta$. The path uses the same neighbor, since that block scaling fixes the neighbor as a line. Translate the path to start from any translate of the center. The [replay](cyclic_surface_single.py) computes the subgroup generated this way at each of $I,K_4,K_5$. All 1,296 translates are reached at each center. Every translated neighbor meets a translated center, and the three centers are linked through $I$. Thus the whole support is connected by torus meetings even if one ignores other intersections.

The two parameter motions are actual motions of this family. All maps to join surfaces are generically finite by Section 1 and the [finite crossing construction](cyclic-surface-crossings.md#1-the-two-rulings). In characteristic zero they have full differential rank at general parameters. On the initial $I$ line, two local surface coordinates on $E_J$ vary the four-coordinate endpoint independently modulo that endpoint. At an interior point the two normal vectors are those endpoint variations multiplied by a nonzero line coordinate, independent modulo both endpoints. For every other line use the same calculation separately on its two endpoints. The unordered cycle recovers a chosen line up to finite choice, so the family itself has two-dimensional image. Every degree-six monomial restricts nontrivially on a general line. These checks concern the Fermat fiber.

## 3. Assigning distinct surface characters

Use the [Fermat box and four sectors](cyclic-surface-test.md#1-the-four-large-sectors). Given $h\in V$, let $c=h+\mathbf 1$ and $r_K=\sum_{i\in K}c_i\bmod6$. Choose only an orbit whose line split is active on $h$. On the orbit's initial line the pulled cylinder has the following character under the scalings in Section 1.

1. For a center $K$ use $d=c$. For any of its neighbors specified by $i,j$ use
   $$
                  d=c+r_K(\mathbf e_j-\mathbf e_i)\pmod6 .
   $$
   Scaling the point changes the scale needed on $K$ by the ratio of the $j$ and $i$ scalings. This gives the correction term. Both block sums of $d$ on the center vanish.
2. For $I$ the character is $(0,0,d_1,d_2,d_4,d_5)$. For $K_t$ set $e=d_0+d_3\bmod6$. Use entry $e$ at $y_t$, zero at the other root, and $(d_1,d_2,d_4,d_5)$ on the four remaining slots. We omit the options with $e=0$ from the $K_t$ lists.

No nonvanishing assumption on the corrected digits is needed. The input has all entries nonzero, the join is active, and its map from $M$ is dominant. Thus its normalized pairing is the same positive number **36** by the [single join normalization](cyclic-surface-grids.md#1-curves-and-normalization) on $E_J$ and comparison across the crossings.

Assign one orbit to each of the 186 labels, requiring their surface characters to be distinct even up to sign, and none equal to its own negative. The replay constructs the assignment by augmenting paths in a finite bipartite graph. It reserves the following three edges. Slot order for the surface character is $y_4,y_5,z_1,z_2,z_4,z_5$.

| Label | Center | Line split | Surface character |
|---|---|---|---|
| $300300$ | $014$ | $015$ | $201111$ |
| $313410$ | $015$ | $04$ | $022431$ |
| $430401$ | $015$ | $035$ | $035112$ |

The check gives 372 distinct oriented characters including conjugates. Here are the counts in the deterministic assignment.

| Center | First layer | Middle | Last |
|---|---:|---:|---:|
| $03$ | 3 | 16 | 0 |
| $014$ | 30 | 69 | 18 |
| $015$ | 8 | 34 | 8 |

## 4. Positive multiplicities and the adjoint

For each orbit of split $P$ let $D$ be its assigned labels. Give its translate by $g\in G_P$ multiplicity
$$
           1+2|D|+\sum_{h\in D}
                    \left(\zeta^{c(h)\cdot g}+\zeta^{-c(h)\cdot g}\right).
$$
These are positive integers since the parenthesis belongs to $\{-2,-1,1,2\}$. No choice of representative of $g$ matters, by activity. Count contributions additively if any lines coincide. Ordered line families give an effective algebraic cycle correspondence by addition over a common smooth model.

Every active primitive input gives a nontrivial character of $G_P$, and different active inputs give different characters. Indeed the four entries away from one chosen slot per block determine both missing entries by the zero block sums. Thus summing the lines with these multiplicities gives exactly 1,296 times the initial cylinder on the assigned labels and their conjugates, zero on every other primitive character. The replay expands the integer weights and verifies the entire four-dimensional Fourier transform over $\mathbb Z[\zeta]$ on every orbit.

The degree is $1296(45+2\cdot186)=540432$. Invariance under the diagonal action on $M$ makes the 372 different images orthogonal for the Hermitian pairing. The sign and normalization in Section 3 give the claimed scalar $-36\cdot1296^2$. In particular the 67 protected first-layer forms inject jointly on this **one** surface. This is stronger than the [collection of polygon surfaces](cyclic-surface-polygons.md#2-positive-integer-solution-of-the-fermat-equations) at the expense of large multiplicities.

## 5. A cup product subspace that survives smooth deformation

Let $f:N\to C$ be a map from a smooth projective surface to a smooth curve of genus at least two, with connected fibers. Then
$$
                  U=f^*H^1(C,\mathbb Q)\subset H^1(N,\mathbb Q)
$$
is a Hodge subspace under parallel transport in **any smooth projective deformation** of $N$ locally. Here is a proof that uses no extension of the map.

Let $F$ be a general smooth fiber. The kernel of restriction to $F$ in degree one equals $U$. For a holomorphic form with zero restriction class, restriction is zero as a form and the same holds on all nearby smooth fibers by local triviality. It descends on the smooth locus by connectedness and closedness. At a generic point of a component over a missing value one can use a transverse disk with parameter map $z\mapsto z^m$. Holomorphic pullback excludes every negative Laurent coefficient downstairs. This proves extension, and conjugation gives the other half. The restriction image in $H^1(F)$ is a Hodge subspace so the curve intersection form is nondegenerate on it. Consequently the kernel of cupping with $[F]$ in degree one is also $U$.

Every degree-zero derivation $D$ of the complex cohomology ring preserves $U_\mathbb C$. For nonzero $u\in U_\mathbb C$ choose $v$ independent and symplectically orthogonal to it in the curve space. From $u v=0$ obtain $(Du)v+u(Dv)=0$. Multiply by a third class in $U_\mathbb C$ pairing to one with $v$ and zero with $u$. This gives $(Du)[F]=0$, proving the assertion. The transported Hodge grading, acting by $p-q$ on type $(p,q)$, is such a derivation because the cup product is flat. Its eigenspaces therefore split $U_\mathbb C$ in every nearby fiber.

For two maps as above, the image $T=U_1\cup U_2$ in $H^2(N)$ is consequently a flat Hodge subspace locally, so the quotient carries the induced Hodge filtration. This also applies to the connected-fiber maps obtained by Stein factorization.

## 6. The two directions of the arithmetic plane

Allow $N$ to be a smooth projective model dominating $M$ generically finitely, with the cylinder pulled back. Include $N=M$. Use the two maps to the plane sextic curves in $Y_4$, taking Stein factorizations to curves $C',D'$ if necessary. Both curves have genus at least ten. Let $T$ be the product subspace of Section 5.

The image of the source at Fermat lies in $T$. Indeed both $014$ and $015$ are active on $300300$ and the selected neighbor is the swap of slots $4,5$ on the $014$ join. Its image is pulled back from $H^{2,0}(Y_4)$, a space of products of one-forms. In contrast the images of $313410$ and $430401$ pair to zero with $T$, even after the allowed parameter covers.

To see this first on $M$, both characters are nontrivial on scaling $y_5$, while pullbacks from $Y_4$ are fixed. For the assertion on covers, the degree-six cyclic extension of $Y_4$ from $y_5$ stays of degree six after the product cover $C'\times D'\to Y_4$. In fact on the affine chart $y_4=1$ the equation is
$$
                     y_5^6=-(z_1^6+z_5^6).
$$
The two functions $z_1,z_5$ are nonconstant coordinates on the separate curve factors. There are simple zeros along divisors dominating both factors, since at general such points both coordinates are unramified and nonzero. A product of finite curve covers is unramified generically along those divisors. Valuation one proves irreducibility after base change. Thus $N$ dominates the resulting irreducible fiber product, where the order-six action fixes the product cover. Compute pairings on a common resolution, then multiply by the degree from $N$. The nontrivial characters pair to zero with all products from $C',D'$. Each still has nonzero self-pairing with its conjugate. In particular neither image is in $T$.

Suppose the correspondence extends over a nonconstant arc with a smooth projective family of parameter surfaces, central cylinder as above. It suffices that its class induce a horizontal map of Hodge structures with the given central value. Write
$$
             F=F_0+\tau^n(sS+bB)+O(\tau^{n+1}),\quad n>0,\quad(s,b)\ne(0,0).
$$
Apply the cylinder and then the quotient by $T$ to the varying residue of the fixed numerator $A$ in filtration $F^3$. The resulting section belongs to $F^2$ of the quotient. In flat coordinates its constant term is zero. By horizontality its terms of orders $1,\ldots,n-1$ are zero, and its order-$n$ term is given by the central map on the source derivative. Dividing by $\tau^n$ shows that this coefficient must lie in the **central** $F^2$ of the quotient.

By the [Fermat symbol formula](cyclic-two-parameter-simplicity.md#connection-and-reduction-at-fermat), the middle component before applying the cylinder is represented up to a common nonzero factor by $A(sS+bB)$ in the Fermat box. Terms requiring Jacobian reduction cannot affect the middle component. In the two indicated positions the coefficient matrix is
$$
 \begin{array}{c|rr}
        & S & B\\ \hline
 313410 & 1 & 0\\
 430401 & 0 & 1
 \end{array}
$$
from the terms $013110$ and $130101$. Pair the resulting order-$n$ class with the conjugates of those two middle images. The pairings ignore $T$ and kill $F^2$ by type. All other labels give zero by the orthogonality in Section 4, which persists under pullback. The two nonzero diagonal pairings force $s=b=0$, a contradiction. This uses the source itself and allows arbitrary $n$.

## 7. Isolating one component of a semistable degeneration

There is a local strengthening of the preceding result. Use a projective semistable model of the parameter surfaces over the arc, smooth total space, reduced simple normal crossings central fiber. Assume a correspondence as in the [specialization test](cyclic-surface-test.md#5-degenerating-the-surface), so the cylinder on a flat input of the smooth fourfold family is given by restriction of a class on the total space. Suppose **one** central component is $N$ as in Section 6 with the indicated cylinder. Let $D$ be the union on $N$ of its intersections with other components.

**If every irreducible curve of $D$ is rational, this degeneration is impossible.** There is no restriction on the other components' cylinders. It suffices more generally that every holomorphic one-form on $N$ restrict to zero on every component of $D$. We give the details because the cohomology of one component need not be the cohomology of a nearby fiber.

### Carrying the two pencils to a nearby surface

Denote the connected-fiber maps in Section 6 by $f_i:N\to C_i$ and their degree-one subspaces by $U_i$. Their product is dominant and generically finite. Every curve in $D$ is contracted by both, since holomorphic forms on either base curve have no common zero. The classes of the boundary curves are independent in $H^2(N)$. Indeed they are orthogonal to the pullback of an ample class from $C_1\times C_2$, of positive square. The Hodge index theorem makes the intersection form negative definite on their span in the space of divisor classes. A relation between distinct curves would give two disjointly supported effective combinations of the same class. A nonzero effective combination has nonzero class by ampleness on $N$, hence negative square, whereas the two combinations intersect nonnegatively. This proves independence.

Take a compact core $R$ of $N\setminus D$ by deleting a small open regular neighborhood of $D$. By the degree-one localization sequence,
$$
                         H^1(N)\simeq H^1(R).
$$
Indeed the possible residues map to the classes of the boundary curves just shown independent. Equivalently the group with supports in degree two is generated freely by the components, by duality with $H_2(D)$. Also $H^1(N,D)\to H^1(N)$ is surjective. A degree-one class can be represented by a sum of holomorphic and antiholomorphic forms, which restrict to zero on each boundary curve and integrate to zero also around paths in their union. This argument allows loops in the incidence graph of $D$.

Choose a linear section to relative cohomology. On $U_i$ choose it by pulling back from $H^1(C_i,f_i(D))$. We can make both choices since $U_1\cap U_2=0$ by generic finiteness of the product map. In particular the degree-two cup relations of each individual curve hold for the relative lifts, since $H^2(C_i,f_i(D))\to H^2(C_i)$ is an isomorphism.

Relative classes can be represented with compact support away from $D$. Enlarge the core if needed to contain the supports in its interior. The family is smooth over this core and can be trivialized there over a small disk. On a nearby smooth surface $N_\tau$ extend the supported classes by zero. Denote the resulting copy of $H^1(N)$ by $W_N$ and the kernel of restriction to the core by $K_0$. Restriction splits the sum
$$
                     H^1(N_\tau)=W_N\oplus K_0,\qquad W_N K_0=0 .
$$
The last cup product vanishes since a class zero on the core can be represented away from the chosen supports. The lifted spaces are flat over the punctured disk by the local trivialization. Fourfold products of lifted one-forms integrate exactly as on $N$. Products and relations in compactly supported cohomology transport by extension by zero, so the two individual curve cup relations hold on $N_\tau$ too.

### The lifted products are Hodge subspaces

Let $\Delta$ be any degree-zero derivation of the complex cohomology ring of $N_\tau$. For $k\in K_0$ and $v,w\in W_N$, differentiating $kv=0$ and multiplying by $w$ gives $(\Delta k)vw=0$. Pair with another member of $W_N$. Taking $v,w$ to come from two curve classes pairing to one on $C_i$ shows that the $W_N$ component of $\Delta k$ pairs to zero against all of $H^1(N)$ on a general fiber of $f_i$. By Section 5 it lies in both $U_i$, hence is zero. Thus $\Delta$ preserves $K_0$. Now the $K_0$ part of $\Delta v$ annihilates $K_0$ by differentiation and annihilates $W_N$ by the mixed cup relation. It must vanish by hard Lefschetz on the smooth surface $N_\tau$, pairing in degree one with an ample class. This proves preservation of $W_N$.

The argument with two symplectically orthogonal classes in Section 5 now applies inside $W_N$. Use the lifted curve relations and test the resulting degree-three identity by pairing with $W_N$, using equality of fourfold products. Thus the lifted $U_i$ are preserved by $\Delta$. Taking the Hodge grading proves that the transported product $T_\tau$ is Hodge. It is nondegenerate for the intersection pairing since on $N$ the product of the two maps is generically finite, and the pairing on $H^1(C_1)\otimes H^1(C_2)$ is nondegenerate. Denote its flat orthogonal projector by $P_\tau$, and the corresponding projector on $N$ by $P_N$.

### A flat endomorphism isolates the component

Let $L_\tau$ be the full nearby cylinder. On the primitive fourfold cohomology take the endomorphism $R_\tau$ given by
$$
              (R_\tau a,b)_X=(P_\tau L_\tau a,P_\tau L_\tau b)_{N_\tau}
$$
with the ordinary bilinear intersection forms. This is a flat Hodge endomorphism on the punctured disk. In flat coordinates its value is obtained by replacing the right side by
$$
                         (P_N L_N a,P_N L_N b)_N .
$$
Indeed pairing the cylinder with any supported product involves only the trivialized core. The cylinder class on a flat input extends over the total model, hence restricts to the same class on that core. The product pairing is constant and nondegenerate, proving the formula for the projection. This step removes all dependence on the other components.

At Fermat the resulting operator $R$ takes the source class to $-c$ times itself, where $c=60{,}466{,}176\deg(N/M)>0$, by Sections 4 and 6. It kills both specified middle inputs because they are orthogonal to $T$. We can therefore apply $R+c\,\mathrm{id}$ to the varying source residue. This gives a section of $F^3$ away from zero, with constant term zero in flat coordinates. The fourfold stays smooth so its filtration extends across zero. Divide by $\tau^n$ as before. The order-$n$ coefficient must belong to $F^3$ at Fermat. By self-adjointness, pairing it with the conjugates of the two middle inputs gives $c$ times the two original derivative pairings, which force $s=b=0$. This proves the strengthening.

Thus an attempted semistable realization with this component must have some boundary curve on it detecting a holomorphic one-form. The argument leaves such boundaries, and other possible choices of the Fermat correspondence, unresolved.

## Replay

From the repository root with assertions enabled, run the [two-center checks](cyclic-surface-double-stars.md#replay), then

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_single.py
~~~

The script constructs the witness in memory. Its function $\,\mathrm{match}()$ returns the assignment by label, and Section 4 specifies every line multiplicity. The geometric arguments are for mathematical review and have not been formalized in Lean.
