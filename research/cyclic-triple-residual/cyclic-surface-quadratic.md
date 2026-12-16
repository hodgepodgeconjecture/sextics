# Second-order periods at the exceptional curves

**Results for review in characteristic zero.** Take the [degree-540,432 Fermat family](cyclic-surface-single.md) with its specified assignment. In the [positive-genus boundary problem](cyclic-surface-boundary.md) consider an arithmetic arc
$$
        F=F_0+\tau^2(sS+bB)+O(\tau^3),\qquad (s,b)\ne(0,0).
$$
There is a new rank obstruction on a single component of the semistable parameter surface. It is independent of the neighboring cylinder. It applies to actual families of cycles with a total correspondence, without assuming that a covering group acts on the deformation.

At a smooth double cover with two simple branch points on a $45$ exceptional curve the local period is a product of the obstruction to moving a rational curve and the **difference of two branch derivatives**. This includes the first variation of the holomorphic forms. The two prescribed tests $030003,010113$ require the two arithmetic velocities in that same local formula. A cancellation gives a joint test on **all 67** holomorphic inputs, even on the ones with only simple vanishing along the exceptional curve.

For the global statement use eight sets of 216 centers on the model specified below. For any smooth generically finite parameter cover $N\to M$ with the stated cylinder, write $v:N\to W$ for the map to the surface before blowing up the centers and $D$ for the reduced double locus on $N$. Assume $D$ avoids the preimages of the exceptional curves, as it does for a general fiber of any of the four projections. A necessary condition for this quadratic arc is
$$
                 h^0\big(N,\Omega^1_{N/W}(D)\big)\ \ge\ r(s,b).       \tag{1}
$$
Here $\Omega^1_{N/W}$ is the cokernel of $v^*\Omega^1_W\to\Omega^1_N$. The bound is as follows.

| Leading velocity up to scale | $r(s,b)$ |
|---|---:|
| $S$ | 23 |
| $B$ | 24 |
| $S+B$ | 33 |
| $S+bB$, $b\ne0,1$ | 34 |

For smooth cyclic covers Section 6 gives a bound directly on the branch. For a double cover with two transverse branch points on each exceptional curve, Section 7 uses the normalization of the branch after blowdown. In particular, if that branch is irreducible with nonnegative degree of $L_0-F_{\rm bd}$ on it in the notation there, the quadratic arc is impossible. The result leaves cases with sufficiently many relative differentials, as well as higher arithmetic orders, to be tested. It gives no certificate for the [fixed member](../../data/cyclic-triple-residual/instance.rec).

## 1. The surface and the eighth cut

Use the notation and the local smooth charts of [Section 4 of the boundary calculation](cyclic-surface-boundary.md#4-exceptional-curves-detect-the-arithmetic-motion). In addition to its seven cuts use $12$ from the product $Y_4$. On the chart $y_4=1$ the equations there are
$$
       z_1=z_2=0,\qquad z_4^6=-1,\quad z_5^6=1,\qquad y_5^6=-1 .
$$
The other root has six unramified choices. The $12$ cut on $Y_5$ has the same local base ideal, and no assigned protected middle label with both corrected digits zero. All other maps are regular at these points as for $45$. This cut detects $S$ only, which is useful for the joint rank calculation. The eight sets are disjoint. Take a smooth model $W$ resolving the remaining indeterminacies away from these charts, and let $M$ blow up the 1,728 specified smooth points of $W$. Denote its exceptional curves by $E_p$.

Let $N$ be a smooth component of a reduced simple normal crossings central parameter fiber in a smooth threefold $\mathcal S$ over the disk. Let $u:N\to M$ be a generically finite surjective morphism with cylinder pulled back from the assigned correspondence. The identity and further blowups are permitted. Put $v=\pi u$ for the blowdown $\pi:M\to W$. We use the [total correspondence setup](cyclic-surface-test.md#5-degenerating-the-surface), for example the pullback of a flat family on a Hilbert scheme. The nearby parameter fibers are smooth projective surfaces. No other component is constrained. We require $D$ to miss $u^{-1}(\bigcup E_p)$. One may also run a subset of the tests using only the centers with this property, leaving the other blowups in the base $W$.

Let $H_{\mathrm{top}}$ be the 67-dimensional protected holomorphic input space at Fermat, in fourfold bidegree $(3,1)$. Write $\eta_{0,h}$ for its cylinder on $N$. Holomorphic two-forms on $M$ come from $W$ by birational invariance. Thus
$$
                   \eta_{0,h}=v^*\alpha_h,\qquad
                   \alpha_h\in H^0(W,K_W).
$$
Near $p$ take coordinates $x,y$ centered there and write $\alpha_h=f_h(x,y)\,dx\wedge dy$. We also write $x,y$ for the pulled functions. The subsequent arguments concern each input separately and are linear in $h$.

## 2. The mixed component of a stationary cylinder

The first arithmetic derivative vanishes, so modulo $\tau^2$ the fourfold is the constant family with its given coordinates. For any of the fixed degree-six numerators take the varying residue and its cylinder two-form $\eta_{\tau,h}$. There is a holomorphic section
$$
              \omega_h\in H^0(N,\Omega^2_{\mathcal S}|_N)
$$
with tangential component $\eta_{0,h}$. On the smooth part of the map to the disk take local product charts and let $V_i$ be the lift of $\partial_\tau$ holding the local surface coordinates fixed. Put $\theta_i=(\iota_{V_i}\omega_h)|_{T N}$. Then
$$
 \theta_i-\theta_j=\iota_{V_i-V_j}\eta_{0,h},\qquad
 \eta_{\tau,h}=\eta_{0,h}+\tau\,d\theta_i+O(\tau^2)                  \tag{2}
$$
in chart $i$. Only the central first jet has been asserted.

Here is a construction and verification. Let $\mathcal X$ denote the fourfold family. Take the absolute class of the correspondence in $H^3(\Omega^3)$ of $\mathcal S\times_{\rm disk}\mathcal X$, smooth since the projection to $\mathcal S$ is smooth. Restrict the sheaf and class to $N\times X_0$. Along this product the cotangent bundle splits as the sum of the two pullbacks of $\Omega^1_{\mathcal S}|_N$ and $\Omega^1_{X_0}$. Indeed the first-order trivialization of $\mathcal X$ gives the splitting in the fourfold directions even at a crossing of the parameter fiber. Take the component with two parameter slots and one fourfold slot and pair its $H^3(X_0,\Omega^1_{X_0})$ factor with $h\in H^1(X_0,\Omega^3_{X_0})$. This gives $\omega_h$. Restricting to tangential forms gives the usual cylinder by compatibility of the cycle class with restriction and the flat family. This construction uses the absolute class, which carries information not specified by a map of local systems on the punctured disk alone.

For the differential identity, work over a small Stein chart of the smooth part and restrict modulo $\tau^2$, using Kähler differentials there, so $\tau\,d\tau=0$. Now the product with $X_0$ is trivial in the fourfold direction. Project the absolute class onto the same fourfold factor. Its two parameter slots give a closed two-form on the thickened chart. In detail, the cycle class is killed in coherent cohomology by exterior differentiation, as follows from the closed integration current of the cycle. Restriction to the differential complex of the thickening commutes with $d$. In the indicated projection the only other possible term comes from exterior differentiation on $X_0$, which is zero on its Hodge cohomology by the compact Kähler decomposition. The product computation is the ordinary coherent cohomology of $X_0$ with coefficients in forms on the Stein chart. The relative part of this two-form is the first jet of the cylinder by the same projection and base change. The residue section is constant to this order in the trivialization. Its mixed part is $d\tau\wedge\theta_i$. Closedness gives (2).

At a double curve, in coordinates $\tau=ab$ with $N$ given by $b=0$, take $a^{-1}\partial_b$ along $N$. This has only a simple pole. More generally the simple normal crossings equation gives a lift with at most a simple pole on each boundary component. Contracting with $\omega_h$ gives $\theta_i$ meromorphic along $D$ with these pole bounds. The difference in (2) belongs to the image of $v^*\Omega^1_W(D)$ since $\eta_{0,h}=v^*\alpha_h$. Consequently there is a single linear map
$$
   \sigma:H_{\mathrm{top}}\longrightarrow H^0(N,\Omega^1_{N/W}(D)),
                      \qquad h\longmapsto [\theta_i].                \tag{3}
$$

## 3. Cancellation at any contracted curve

Let $C$ be an irreducible curve on $N$ disjoint from $D$, contracted by $v$ to a point $p$. Integrate on its normalization and transport it differentiably to the nearby smooth fibers in a neighborhood of $C$. Write $P_C(h)$ for the coefficient of $\tau^2$ in the integral of $\eta_{\tau,h}$. The period is well defined from the topological transport and the total cylinder. We claim
$$
                    \ker\sigma\ \subseteq\ \ker P_C .                \tag{4}
$$

Suppose $\sigma(h)=0$. On charts near $C$ write $\theta_i=A_i\,dx+B_i\,dy$ with holomorphic coefficients. These are unique since $v$ is generically finite in characteristic zero. Set $c=f_h(0,0)$. In chart $i$ extend $x,y$ constantly in the chart parameter. On the transported normalized curve their first displacements are $\tau X_i,\tau Y_i$ to first order, where $X_i,Y_i$ are smooth functions. One may take the derivative along a real radius of the disk since the period is holomorphic. For two charts their differences are $(V_j-V_i)x,(V_j-V_i)y$ on the curve. Thus by (2)
$$
             A=A_i-cY_i,\qquad B=B_i+cX_i
$$
are well-defined smooth functions on the normalization, where $A_i,B_i$ are now restricted to the central curve. In comparing the coefficients of $dx,dy$ first compare on the surface by generic independence and then restrict.

The coefficient of order two of the transported differential on this curve is
$$
              c\,dX_i\wedge dY_i+dA_i\wedge dX_i+dB_i\wedge dY_i .   \tag{5}
$$
Indeed the two central functions are constant on the curve, the first variation is $d\theta_i$, and the second-order holomorphic coefficient restricts to zero on the central complex curve by type. When $c\ne0$, multiplying (5) by $c$ gives **exactly** $dA\wedge dB$, because $dA_i\wedge dB_i=0$ on the curve. It integrates to zero. When $c=0$ the $A_i,B_i$ are themselves global holomorphic functions on the compact normalization and are constant. This proves (4).

The $c\,dX_i\wedge dY_i$ term is important. Dropping it would lose the inputs which vanish only to first order on a blowup. The proof permits singular or positive-genus curves upstairs and does not require them to deform as algebraic curves.

## 4. The two branch points at one exceptional curve

Suppose now $u$ is a smooth double cover meeting $E_p$ in two transverse branch points. Its inverse image $C$ is a rational curve of self-intersection $-2$. The branch after blowdown has an ordinary node. Choose analytic coordinates at $p$ straightening its branches to $xy=0$, and absorb a unit in the square root. The two charts upstairs along $C$ are
$$
 \begin{array}{lll}
 x=t,&y=t u^2,&C=(t=0),\\
 x=w v^2,&y=w,&C=(w=0),
 \end{array}
 \qquad v=1/u,\quad w=u^2t .
$$
In this section $u,v$ denote local coordinates. At first order in the moving parameter we can arrange
$$
           w=u^2t+\tau\gamma u+O(t\tau,\tau^2)
$$
on the overlap along $C$. Indeed the normal displacement modulo changes on the two disks is a Čech representative in $H^1(\mathbb P^1,\mathcal O(-2))$. The nonnegative powers from $u^2$ times a function on the first disk and the nonpositive powers from a function on the second leave just the term in $u$. The needed first-order product charts can be taken on slightly enlarged disks in the displayed coordinates by lifting the coordinates on Stein neighborhoods. Any tangential displacement plays no role in the computation. With this convention $\gamma=0$ is precisely liftability of $C$ to first order.

Since $\eta_{0,h}=2cu t\,dt\wedge du+O(t^2)$, the $\theta_i$ agree as covectors on $C$. Their tangential restriction vanishes since $C$ is rational. Their common conormal coefficient is a section of $\mathcal O(2)$. On the first chart write
$$
    \theta_1=(a_0+A u+a_2u^2+O(t))\,dt
                      +(t B(u)+O(t^2))\,du
$$
and on the other chart use $a_2+A v+a_0v^2$ and $B'(v)$ in the corresponding positions. The prime labels the second chart. The normal difference of the two lifts in (2) is $\gamma/u$ in the $t$ coordinate. Comparing the $du$ coefficients gives
$$
             B(u)+B'(1/u)=2a_2u+2A+2a_0/u+2c\gamma .
$$
Write $B_0=B(0)$, $B'_0=B'(0)$. Thus $B(u)=B_0+2a_2u$, $B'(v)=B'_0+2a_0v$ and
$$
                     B_0+B'_0=2A+2c\gamma .                         \tag{6}
$$
The two branch curves upstairs have equations $u=0$ and $v=0$ in the respective charts. The relative differential in (3) maps to $\Omega^1_{N/M}$, whose components here are multiples of $du$ and $dv$ on those curves. These components vanish at the two points and have derivatives $B_0,B'_0$ with respect to $t,w$.

To compute the period join the two local disks $t=0$ and $w=0$ by a thin strip over a positively oriented equator in $u$. Each disk contributes zero because it is complex. In the first chart the other edge is at $t=-\tau\gamma/u+O(\tau^2)$. The coefficient of $dt\wedge du$ on this strip through the needed order is
$$
                 2cu t+\tau(B_0-A)+O(t^2,t\tau,\tau^2).
$$
Integrate first across the strip from the first disk to the second and then around the equator. The order-two coefficient is
$$
 \begin{aligned}
         P_C(h)&=2\pi i\,[c\gamma^2-\gamma(B_0-A)]\\
               &=-\pi i\,\gamma\,(B_0-B'_0).                        \tag{7}
 \end{aligned}
$$
The orientation here is that of the complex curve, taking the first disk inside the equator. The replacement of local charts by first jets affects only higher terms. This is the promised cancellation. In particular a nonzero arithmetic test forces both a nonzero lifting obstruction and unequal derivatives. The two residual coefficients in (7) can also be read using the anti-invariant part of the local one-forms under $u\mapsto-u$. The [replay](cyclic_surface_quadratic.py) verifies the two-chart calculation and (5).

## 5. The arithmetic matrix

On each $E_p$ choose a curve $C$ on $N$ mapping onto it. Such a curve exists by properness and generic finiteness. The total cylinder on a flat fourfold input restricts on the transported curve with constant integral, as in the [boundary test](cyclic-surface-boundary.md#4-exceptional-curves-detect-the-arithmetic-motion). Hence the second-order period on a varying residue is the central pairing against the fourfold derivative. A component mapping with degree $d_C$ multiplies the pairing on $E_p$ by $d_C$. This calculation uses the actual fourfold velocity, with no derivative of a moving lift of the parameter cover.

On the fourfold only the unreduced middle part of multiplication by $sS+bB$ matters. The common nonzero scalar depends on residue normalization. All terms reducing to higher Hodge filtration integrate to zero on $C$. For each center $K$ and cut $P$, select the assigned middle labels $y$ and their conjugates with both corrected digits zero as in the [exceptional character calculation](cyclic-surface-boundary.md#4-exceptional-curves-detect-the-arithmetic-motion). For each such oriented $y$ the row on the 67 columns $h$ is
$$
                         [Z^{y-h}](sS+bB),
$$
with negative exponents giving zero. Remove zero rows. These are the actual period rows up to invertible operations on their span. Indeed, the 216 points in the set form a single orbit of the six coordinate scalings modulo common scalar, of order $6^5$. Each selected middle image pairs nontrivially at **every** point of that orbit. Its values vary by its character, trivial on the point stabilizer, and the oriented characters are distinct. Finite Fourier inversion thus recovers the displayed individual rows up to nonzero scalars. The same reasoning works after dividing each period by its positive covering degree. The replay checks the stabilizers of order 36 and the distinct characters. No equivariant action on $N$ is required.

For cut $45$ the vanishing order on $M$ of a holomorphic image with character $(e_4,e_5,d_1,d_2,d_4,d_5)$ is $d_4+d_5-1$. On either product the two coordinate orders are $d_4-1,d_5-1$ by adjunction, with one extra order from the blowup. The two product charts are both unramified at the center. The numbers of inputs of orders one through seven are respectively $11,17,10,18,7,3,1$. The following table gives all eight nonzero arithmetic entries, including the actual conjugate digits.

| First input | Order on $M$ | Middle label | Coefficient |
|---|---:|---|---|
| $001230$ | 4 | $311340$ | $s$ |
| $003003$ | 7 | $133104$ | $b$ |
| $010113$ | 5 | $043113$ | $b$ |
| $030003$ | 4 | $043113$ | $s$ |
| $041010$ | 4 | $041313$ | $-b$ |
| $100104$ | 3 | $133104$ | $b$ |
| $100131$ | 5 | $403131$ | $s$ |
| $300120$ | 3 | $403131$ | $s$ |

In particular in the transverse double-cover case, (7) for $030003$ and $010113$ must give the same nonzero point-dependent multiplier times $s$ and $b$ respectively, including the factor two for $C\to E_p$. For each of the remaining 59 columns the arithmetic answer is zero, so if $\gamma\ne0$ the two derivatives in (7) agree.

The full [exact replay](cyclic_surface_quadratic.py) gives the following ranks. The last column assumes $sb(s-b)\ne0$.

| Center | Cut | Rows | $S$ | $B$ | $S+B$ | Other mixed |
|---|---|---:|---:|---:|---:|---:|
| 014 | 02 | 8 | 8 | 5 | 8 | 8 |
| 014 | 05 | 4 | 4 | 3 | 3 | 4 |
| 014 | 13 | 7 | 5 | 7 | 7 | 7 |
| 014 | 34 | 3 | 3 | 2 | 3 | 3 |
| 014 | 45 | 5 | 3 | 3 | 5 | 5 |
| 015 | 04 | 4 | 3 | 4 | 4 | 4 |
| 015 | 35 | 3 | 2 | 2 | 3 | 3 |
| 014 | 12 | 2 | 2 | 0 | 2 | 2 |
| **Joint** | | **36** | **23** | **24** | **33** | **34** |

These are characteristic-zero ranks. For $s=1$, elimination over $\mathbb Q(b)$ gives joint rank 34 with a minor $-b^{13}(b-1)^4$. Separate exact computations at $0,1,\infty$ give maximal minors equal to $-1$. The same check on each block finds minors supported only at the same possible exceptional slopes. Thus no complex directions are skipped. By (4) the joint map factors through (3), proving (1).

## 6. Turning the rank into a branch test

Suppose $u:N\to M$ is the cyclic cover given by an $m$-th root of a section of $mL$ with smooth branch $\Delta$, $m\ge2$. Let $F_{\rm bd}$ denote a divisor on $W$ avoiding the centers, with $D\le v^*F_{\rm bd}$. For a general double fiber take the corresponding general fiber downstairs, or its image fiber if using Stein factorizations. This section also works for empty boundary with $F_{\rm bd}=0$.

The smooth branch cannot contain $E_p$. Otherwise its intersection with $E_p$ would be $-1$, impossible for an $m$-divisible class. Thus $u^{-1}E_p$ is reduced, since it is a Cartier divisor generically unramified over $E_p$. It need not be smooth. Every one of its components maps finitely onto $E_p$. Now the sequence of relative differentials for the two maps gives
$$
                 u^*\Omega^1_{M/W}\longrightarrow
                 \Omega^1_{N/W}\longrightarrow\Omega^1_{N/M}\longrightarrow0 .
$$
The first arrow is injective. Indeed $u^*\Omega_M^1\to\Omega_N^1$ is injective by generic étaleness and local freeness, and one quotients by the same image from $W$. For the blowup $\Omega^1_{M/W}$ is the sum of $\Omega^1_{E_p}$ on the exceptional curves, directly from the two blowup charts. Its pullback has no sections, also after twisting by $D$, by the negative degrees and reducedness. Therefore (3) injects on its image into the space of sections of $\Omega^1_{N/M}(D)$.

In coordinates $z^m=q$ near a branch component the relative differential module is generated by $dz$ with $z^{m-1}dz=0$. Its direct image is the sum of the bundles $\mathcal O_\Delta(-jL)$ for $1\le j<m$, using $z^{j-1}dz$ in a local frame. With the bound on $D$ this proves
$$
   \boxed{\displaystyle
          \sum_{j=1}^{m-1}h^0\big(\Delta,\mathcal O_\Delta(\pi^*F_{\rm bd}-jL)\big)
                        \ \ge\ r(s,b).}                             \tag{8}
$$
The same argument can use only the branch components meeting the tested exceptional curves. If a section vanishes along those components of the relative module, it is zero on a neighborhood of the curves being tested, which suffices in (4). For instance the arc is excluded if on each relevant branch component $G$ we have $L\cdot G>\pi^*F_{\rm bd}\cdot G$. Even a nonnegative degree $e$ contributes at most $e+1$ on a smooth connected component. A single $45$ curve with zero relative sections in its neighborhood already contradicts the two distinguished inputs if the global section bound forces this local vanishing.

## 7. Differences on the normalization in the two-point case

Suppose $m=2$ and the branch meets every tested $E_p$ in two transverse points. Write
$$
             L=\pi^*L_0-\sum_p E_p,\qquad
             \Delta_0=\pi(\Delta)\in |2L_0|,\qquad
             U=\mathcal O_W(F_{\rm bd}-L_0).
$$
The map $\nu:\Delta\to\Delta_0$ is the normalization at the 1,728 nodes. The same setup works for just a subset of points if all other blowups are retained on $W$. The branch may be disconnected before blowdown.

By Section 4 the section in (8) vanishes at both preimages of every node for **all** inputs. Subtracting these points leaves sections of $\nu^*U$. In the chart $x=t,\ y=t u^2$ the local square root of $xy$ is $tu$ and the relative generator is $du$. Thus dividing the relative coefficient by $t$ gives the value $B_0$ in the original root frame on the branch $y=0$. In the other chart the same root is $wv$ and the value is $B'_0$. A common change of frame rescales the difference. Consequently the linear map of all the periods factors through
$$
 J:H^0(\Delta,\nu^*U)\longrightarrow \bigoplus_p U|_p,\qquad
             J(a)_p=a(p_+)-a(p_-)
$$
followed by diagonal multiplication as in (7). The normalization sequence now yields the sharper bound
$$
 \boxed{\displaystyle
       h^0(\Delta,\nu^*U)-h^0(\Delta_0,U|_{\Delta_0})
                           =\operatorname{rank} J \ \ge\ r(s,b).}    \tag{9}
$$
For irreducible $\Delta_0$ the degree of $\nu^*U$ must therefore be at least $r(s,b)-1$. This excludes all cases with
$$
               F_{\rm bd}\cdot\Delta_0-\tfrac12\Delta_0^2
                                 < r(s,b)-1.
$$
For several components one may sum the individual upper bounds for sections before subtracting the descended sections. If a branch point pair fails even the one-node difference test, then (7) is zero there. This alone is impossible at any of the seven original cuts.

There is also a test from the ambient surface. Every section of $K_W+3L_0-F_{\rm bd}$ restricts by adjunction to a section of $\omega_{\Delta_0}\otimes U^{-1}$. At a node the two residues on the normalization are opposite. Up to a nonzero scalar in the chosen local frames, the first residue is the value of the section at the node, by the equation $xy=0$. Multiply by a section of $\nu^*U$ and apply the residue theorem on the normalization. Thus the evaluation space at the nodes annihilates $\operatorname{im}J$ after invertible diagonal rescaling. In particular its rank is at most the number of nodes minus $r(s,b)$. A section isolating a single node of an active cut would already contradict (7). This gives a way to test special branch systems when degree alone is insufficient.

## Replay

Run the [original boundary checks](cyclic-surface-boundary.md#replay-and-scope), then from the repository root with assertions enabled use

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_quadratic.py
~~~

The program checks the local coefficient identities, all 67 columns, the stabilizers and the exact polynomial ranks. The arguments linking the computations to families of cycles are written for review and have not been formalized in Lean.
