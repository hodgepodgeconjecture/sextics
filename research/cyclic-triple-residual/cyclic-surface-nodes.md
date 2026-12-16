# Numerical exclusions for covers of the six-line surface

**Result for review over $\mathbb C$.** Use the original [degree-540,432 Fermat assignment](cyclic-surface-single.md), the model of its parameter surface below and a smooth double cover of that model. Assume the double locus on this component of a semistable parameter degeneration is a smooth general fiber of one of the four curve projections after Stein factorization, or is empty. At each of the specified blowup points allow the branch to miss the exceptional curve or meet it transversely in two points. Suppose the **numerical class of the branch after blowdown** is invariant under the coordinate scalings. Then the [quadratic arithmetic arc](cyclic-surface-quadratic.md) is impossible, for every nonzero velocity and any neighboring cylinder.

Invariance of the class is sufficient. The branch can be reducible, can contain boundary curves of the six-line arrangement, and need not be preserved by any particular nonidentity scaling as a divisor. Sections 5 and 6 treat higher intersection multiplicities, including all 3,456 small multiplicity profiles on the ten orbits for cyclic covers of any degree. The boundary curves of the plane arrangement used in the proof are distinct from the double locus of the semistable degeneration.

## 1. The six lines and their cover

Use the coordinate order $y_4,y_5,z_1,z_2,z_4,z_5$ of the [single-surface construction](cyclic-surface-single.md#1-a-cover-with-two-independent-sixth-roots). Their sixth powers give a plane, with coordinates $U=z_1^6,V=z_4^6,W'=z_5^6$. The linear forms are
$$
             -U-V,\quad -U-W',\quad U,\quad -U-V-W',\quad V,\quad W'.
$$
Their lines are the six edges joining four points $A,B,C,D$ in general position. These letters are local to the plane calculation. In the displayed order the edges are $AB,CD,AC,BD,AD,BC$. For example the three lines through $A$ come from $y_4,z_1,z_4$. The [incidence replay](cyclic_surface_nodes.py) computes the four triple and three double points.

Blow up the four vertices to get $T$. Use $H$ for the plane class and $E_i$ for the four exceptional divisors on $T$. The other six boundary curves have classes $L_{ij}=H-E_i-E_j$. All ten curves have square $-1$. Write
$$
                          \rho:W\longrightarrow T
$$
for the normalized cover in the function field of the original surface. It is smooth of degree $6^5=7776$. In fact the five ratios of sixth powers to a fixed one have independent classes modulo sixth powers by their valuations at the five lines. The deck group is the coordinate scalings modulo scalar. Where just two lines cross the cover has local coordinates giving sixth powers in the two directions. At a triple point there are three vanishing root coordinates, subject locally to a relation of their sixth powers with nonzero coefficients. The other root choices are étale units. Blow up the cone vertex. The scale and projective directions give a smooth chart over the blown up plane. In a direction chart the scale maps by sixth power, and the direction curve maps by the ratio of two sixth powers. At the six marked points over each special direction this again gives two independent sixth powers in local coordinates. These charts are finite over $T$ and give its normalization.

Each of the ten boundary curves pulls back with multiplicity six on 36 disjoint curves of degree 36 and genus ten. Over a vertex these are the Fermat direction curves just described. Over the proper transform of an edge, the remaining five forms restrict, up to constant multiples, to three forms in two variables, with two duplicated ratios. The root choices for the two ratios give 36 components and the three distinct directions give a Fermat curve. The closures are disjoint by the vertex charts. If $R$ is one component and $J$ its base boundary curve, then
$$
             6R^2=\rho^*J\cdot R=36J^2=-36.
$$
Each of the three corner points of $J$ has six preimages on $R$, and each corner has 216 preimages on $W$.

The four maps to plane sextic curves correspond to the pencils of lines through $A,B,C,D$ respectively. For a chosen vertex $i$ put $P_i=H-E_i$. The full fiber $F_{\rm bd}$ on $W$ over a general point of the associated sextic satisfies
$$
                   36 F_{\rm bd}\ \equiv\ \rho^*P_i .                 \tag{1}
$$
Indeed the plane pencil is the composite with the degree-36 sixth-power map of that sextic. We use numerical equivalence here. This fiber misses all the corner preimages. On a further cover its pullback contains any chosen general connected fiber over the point. For empty double locus one may use the same upper bound on poles.

## 2. Resolving the assignment

The product endpoint maps are regular on $W$ by construction. For the remaining two-slot neighbors the [base ideal](cyclic-surface-boundary.md#4-exceptional-curves-detect-the-arithmetic-motion) is given by one coordinate from each endpoint. The following list gives the corner sets to blow up. A vertex in the table denotes its exceptional divisor on $T$.

| Center | Cut | Corner | Arithmetic use |
|---|---|---|---|
| 014 | 02 | $E_B,L_{BD}$ | Both |
| 014 | 05 | $E_B,L_{BC}$ | Both |
| 014 | 13 | $E_A,L_{AC}$ | Both |
| 014 | 34 | $E_A,L_{AD}$ | Both |
| 014 | 45 | $L_{AD},L_{BC}$ | Both |
| 015 | 04 | $E_D,L_{AD}$ | Both |
| 015 | 35 | $E_C,L_{BC}$ | Both |
| 014 | 12 | $L_{AC},L_{BD}$ | $S$ only |
| 015 | 13 | $E_C,L_{AC}$ | Unused |
| 015 | 02 | $E_D,L_{BD}$ | Unused |

For example in the $014$ product, a zero in slot $0$ of the first endpoint collapses the other triple at $B$ in the plane. Its direction is recorded on $E_B$, and slot $2$ of that direction vanishes on $L_{BD}$. For cuts $12$ and $45$ both products use the same ideals. The other cuts away from slots $0,3$ either coincide with these or correspond to two coordinates at a triple point. In the latter case the common scale cancels on the cone blowup and the two remaining direction coordinates cannot both vanish on the Fermat curve. The swapped triple maps are regular by permutation, and the $03$ maps use the four coordinates $z$ with fixed scalings and permutations. This verifies that blowing up the ten indicated orbits once gives a model $M$ resolving all the assignments. The last two orbits can be included in the blowdown in the [period test](cyclic-surface-quadratic.md#3-cancellation-at-any-contracted-curve) without using any period rows from them.

Write $\Delta$ for the smooth branch on $M$ and $\Delta_0$ for its image on $W$. Under the assumed alternatives at the exceptional curves, $\Delta_0$ is reduced with only ordinary nodes, at precisely the centers with two transverse branch points. If any point in the first seven rows lacks a node, the cover has an unramified sheet near that exceptional curve and the [persistence obstruction](cyclic-surface-boundary.md#4-exceptional-curves-detect-the-arithmetic-motion) applies. Thus every point in those seven rows must be a node. No such requirement is used for the last three rows.

## 3. Positivity on the branches through the $45$ nodes

Numerical invariance gives
$$
      \Delta_0\equiv\rho^*G,\qquad G=aH-\sum_i b_i E_i
$$
with rational coefficients. Average a divisor representative over the finite group. Every orbit of prime divisors in the average is a rational multiple of a pullback, by equal ramification indices over each prime downstairs. In particular the statement of the result only needs this numerical pullback property.

If a base boundary curve $J$ contains $n$ of the seven required corners, each $R$ over it contains $6n$ required nodes. If $R$ is not a component of $\Delta_0$, each gives intersection multiplicity at least two. If it is a component, its square is $-6$ and at each node the other branch contributes one. Thus
$$
                  36 G\cdot J=\Delta_0\cdot R\ge 6(n-1).
$$
Each vertex divisor occurs at least once. Each of $L_{AD},L_{BC}$ occurs **three times**. We obtain
$$
             b_i\ge0,\qquad
             a-b_A-b_D\ge 1/3,\qquad a-b_B-b_C\ge 1/3.               \tag{2}
$$

We claim that $G-P_i/18$ is numerically a combination of the ten boundary curves with **strictly positive coefficients**, for any $i$. Write it as $a'H-\sum_j c_j E_j$, so $a'=a-1/18$ and $c_j=b_j-\mathbf1_{j=i}/18$. From (2) we have
$$
     a'>0,\qquad \max_j\max(c_j,0)<a',\qquad
                 \sum_j\max(c_j,0)<2a' .
$$
Choose numbers $d_j$ strictly between $\max(c_j,0)$ and $a'$ with sum $2a'$, possible by these inequalities. There are positive edge weights $w_{jk}$ with incident sums $d_j$. Indeed $(d_j/a')_j$ is in the relative interior of the polytope $0\le x_j\le1$, $\sum x_j=2$. Its vertices are the six pair indicator vectors, since two fractional entries permit a perturbation and a single fractional entry is impossible. An interior point is a convex combination using all six, by first taking a small positive fraction of their barycenter. Multiplying by $a'$ gives the weights. Now
$$
              G-P_i/18=\sum_{j<k}w_{jk} L_{jk}+\sum_j(d_j-c_j)E_j .
$$

Every irreducible nonboundary curve on $T$ has strictly positive intersection with this combination. It has nonnegative intersection with every component and meets at least one, since $H=L_{jk}+E_j+E_k$ has positive degree on it. The two boundary curves through the $45$ corner also have strictly positive intersection, by (2) and $P_i\cdot L_{jk}\le1$. Hence every irreducible component $Z$ of $\Delta_0$ passing through a $45$ node satisfies
$$
         (\Delta_0/2-F_{\rm bd})\cdot Z
               =\tfrac12\rho^*(G-P_i/18)\cdot Z >0 .                \tag{3}
$$
Here finiteness of $\rho$ ensures that $Z$ maps onto a curve. This argument does not require positivity on components disjoint from the tested nodes.

## 4. Contradiction and scope

Because $\Delta$ is twice the root class, $\Delta_0$ is also twice a class $L_0$ on $W$. The [normalization test](cyclic-surface-quadratic.md#7-differences-on-the-normalization-in-the-two-point-case) supplies sections of $\nu^*\mathcal O_W(F_{\rm bd}-L_0)$ on the normalization of $\Delta_0$. The same local division removes the two ramification points at every other node in the last three rows of the table, even if its arithmetic pairing is zero. At a center with no node there is nothing to divide. Thus this is the indicated line bundle for the **full** blowdown to $W$.

By (3) the sections are identically zero on every normalized component through a $45$ node. Both values there are zero. The second-order formula forces both $030003$ and $010113$ periods to vanish. They detect respectively $s$ and $b$ times a common nonzero factor. This contradicts the assumed nonzero velocity.

This proves the claimed exclusion for this model and branch geometry. It permits arbitrary gluing to the neighboring component under the total cycle hypotheses. It does not address non-invariant numerical classes in general or higher arithmetic orders. It gives no certificate for the [protected member](../../data/cyclic-triple-residual/instance.rec).

## 5. Higher multiplicities

Keep $M\to W\to T$ as above. Let $u:N\to M$ now be a smooth cyclic cover of degree $m\ge2$, with smooth branch $\Delta\in |mL|$. At each of the 2,160 blowup points $p$ write $B_p$ for the exceptional curve on $M$ and $r_p=L\cdot B_p$. Assume transverse branch intersections, allowing disjointness. Thus $r_p\ge0$ and there are $mr_p$ distinct branch points on $B_p$. Write
$$
            L=\pi^*L_0-\sum_p r_p B_p,\qquad
            L_0\equiv\tfrac16\rho^*Q,\qquad Q=aH-\sum b_i E_i.
$$
Here $\pi:M\to W$. The second equality in numerical classes is again just the hypothesis that the class after blowdown is invariant. The letters $a,b_i$ now refer to $Q$. The numbers $r_p$ need not be constant on an orbit.

The quadratic arc is impossible in each of the following cases.

* **Any cyclic degree, without boundary components.** Assume $\Delta_0$ contains no component over the eight curves $E_A,E_B,E_C,E_D,L_{AC},L_{AD},L_{BC},L_{BD}$. For some integer $r\ge1$ require $r\le r_p\le 2r$ over the seven required corners, and $0\le r_p\le 2r$ over the other three.
* **Boundary components allowed.** For any $m\ge2$, assume $r\le r_p\le 2r$ at all ten corner sets for some integer $r\ge2$. The argument also works for $m\ge4$ with $r=1$, and for $m=3$ when every $r_p=1$. For $m=2$ and all $r_p=1$ use Sections 3–4.

The proof needs two steps. First exclude relative differentials on the nonboundary branch components. Then use the covering curves over the exceptional lines to control the boundary components as well.

### An effective divisor comparison on $M$

Let $R$ be a component over a boundary curve $J$ on $T$ and $\widetilde R$ its strict transform. Use $n_J$ for the number of the **ten** blown up corners on $J$. It is two on each vertex and three on each of the four lines in the list of eight. Each such $R$ meets six centers per incident corner. Therefore
$$
          6Q\cdot J=L_0\cdot R
                =L\cdot\widetilde R+\sum_{p\in R}r_p .              \tag{4}
$$
If $\widetilde R$ is in $\Delta$, then $L\cdot\widetilde R=\widetilde R^2/m=-6(1+n_J)/m$ by smoothness of the branch. Otherwise $L\cdot\widetilde R\ge0$.

Set $R_{\max}=\max r_p$ and $w=R_{\max}/2$. The sum of the eight base boundary classes is $4H-\sum E_i$. For the vertex $i$ of the double fiber define
$$
         Q'= Q-\tfrac16 P_i-w(4H-\textstyle\sum E_j)
             =a'H-\sum c_j E_j.
$$
We check the three strict inequalities of Section 3 for $a',c_j$. These imply that $Q'$ is a strictly positive combination of all ten boundary curves.

In the first case (4) gives $b_A,b_B\ge2r$, $b_C,b_D\ge r$, and $Q\cdot L_{AD},Q\cdot L_{BC}\ge3r$. In particular $a\ge6r$, $a-b_j\ge4r$ and $2a-\sum b_j\ge6r$. Since $w\le r$,
$$
        a'\ge2r-1/6,\quad a'-c_j\ge r-1/6,\quad
        2a'-\sum c_j\ge2r-1/6 .
$$
Only $c_i$ can be negative and then by at most $1/6$, which gives the required inequalities also with positive parts.

In the second case $b_j\ge2r-3/m$ and $Q\cdot L_{jk}\ge3r-4/m$ for each of the four listed edges. Therefore
$$
 \begin{aligned}
 a'&\ge 7r-10/m-4w-1/6,\\
 c_j&\ge 2r-3/m-w-1/6,\\
 a'-c_j&\ge5r-7/m-3w-1/6,\\
 2a'-\sum c_j&\ge6r-8/m+(R_{\max}-r)/6-4w-1/6 .
 \end{aligned}
$$
For the last bound use the opposite pair $AD,BC$ or $AC,BD$ containing an edge with a center of maximum multiplicity. The six-center sum in (4) on a component through this point improves by at least $R_{\max}-r$. For $r\ge2$ all four bounds are strictly positive. The worst endpoints are $r=2,m=2,R_{\max}=4$ since the bounds decrease with $R_{\max}$ and at $R_{\max}=2r$ increase with $r,m$. For $r=1$, $R_{\max}=1$ and $m\ge3$ substitute $m=3$. For $r=1$, $R_{\max}=2$ and $m\ge4$ the worst case $m=4$ has bounds $1/3,1/12,1/12,0$. The last equality can be handled by putting weight $w-\epsilon$ on each vertex and $w+\epsilon$ on each of the four lines, for $\epsilon=1/100$. Now $a'$ decreases by $4\epsilon$, each $c_j$ decreases by $3\epsilon$, and the last bound increases by $4\epsilon$. All required inequalities are strict. At each blown up corner the sum of the two weights remains at least $2w$, so the same effective comparison below holds with the adjusted weights and their incident sums.

At every blown up corner two of the eight boundary curves meet. Thus
$$
 L-\pi^*F_{\rm bd}\ \equiv\
       \tfrac16\pi^*\rho^*Q'
       +w\sum_{\text{eight types}}\widetilde R
       +\sum_p(2w-r_p) B_p ,                                       \tag{5}
$$
where every component over each listed type is used. This follows from (1) and the ramification index six. The last coefficients are nonnegative. Every nonboundary component $Z$ of $\Delta$ has strictly positive intersection with (5) by the argument of Section 3. It has positive intersection with $L$ as well since the fiber class is nef. The relative sections of the [cyclic branch test](cyclic-surface-quadratic.md#6-turning-the-rank-into-a-branch-test) in $\mathcal O_\Delta(\pi^*F_{\rm bd}-jL)$ all vanish identically on $Z$ for $1\le j<m$. Any component through a $45$ center that maps into the base boundary must be of type $AD$ or $BC$. This already finishes the first case by the $45$ periods.

### Zeros on the covering curve over a center

For the second case let $C_p=u^{-1}(B_p)$. It is a smooth connected curve, by simple branching of the defining root at the $mr_p$ points. Riemann–Hurwitz gives
$$
                            \deg K_{C_p}=-2m+mr_p(m-1).
$$
The local $\theta_i$ of the [stationary cylinder](cyclic-surface-quadratic.md#2-the-mixed-component-of-a-stationary-cylinder) agree on $C_p$ as covectors. The central form contains the exceptional equation as a factor because it comes from $W$. Their restriction to the curve is thus a global holomorphic one-form, and $D$ is disjoint from the curve.

At most two branch points there lie on strict transforms of the arrangement boundary. Every other point is on a nonboundary component, on which all relative sections were just proved zero. Near each such point $\theta_i$ therefore comes from $u^*\Omega_M^1$ as a sheaf of modules. In a local parameter $z$ on the curve the projection is $z\mapsto z^m$. Thus the restricted one-form vanishes to order at least $m-1$ at each of those points. The resulting count is
$$
                (mr_p-2)(m-1)=\deg K_{C_p}+2 .
$$
It follows that the restricted one-form vanishes identically. At the remaining points its vanishing kills the values of **all** the relative sections too. Indeed take a branch equation $q$ and the equation of $B_p$ as transverse local coordinates. On the cover $q=z^m$. On $C_p$ the coefficients of $dz,z\,dz,\ldots,z^{m-2}dz$ modulo $z^{m-1}$ are precisely the relative values on the branch, up to trivialization.

Any branch component $\widetilde R$ over $AD$ or $BC$ passes through 18 of these points, one on each corresponding exceptional curve. For character $j=1$ its relative coefficient belongs to a line bundle of degree
$$
              (\pi^*F_{\rm bd}-L)\cdot\widetilde R\le 1+24/m<18 .
$$
Hence this coefficient is zero identically there. For $m=2,3$ the same holds for every $1\le j<m$, since $1+24j/m\le17$. For higher $m$ we finish using the following additional local calculation.

### First derivatives in each cyclic character

Use a $45$ point $p$, put $E=B_p$, $C=C_p$, $q=u|_C$ and $r_*=r_p$. Write $h$ for either $030003$ or $010113$. The central two-form has order at least two on $C$, by the [order calculation](cyclic-surface-quadratic.md#5-the-arithmetic-matrix). Consequently the $\theta_i$ glue as sections of $\Omega_N^1$ modulo the **square** of the ideal of $C$, by the difference formula (2) of the period calculation. One may take characters of this first jet on the central surface. Exterior differentiation followed by restriction of the ambient two-covector to $C$ is well defined on these jets.

Number the characters by $z\mapsto\zeta_m z$ on the root. The invariant component of $d\theta|_C$ vanishes because
$$
                         (q_*(K_N|_C))_0=K_M|_E=\mathcal O_E(-1).
$$
For $1\le j<m$ the corresponding bundle is
$$
                    (q_*(K_N|_C))_j
                        =\mathcal O_E((m-j)r_*-1).                    \tag{6}
$$
Indeed $u$ is finite flat and formation of the direct image of $K_N$ commutes with restriction to $E$. In a branch chart where $C$ is $t=0$ and the branch coordinate downstairs is $y=z^m$, the generator upstairs in character $j$ is $z^{j-1}dz\wedge dt=dy\wedge dt/(m z^{m-j})$. This gives (6).

The $j$ component of $\theta|_C$ is conormal by the preceding zero count. It therefore comes from a section of $\mathcal O_E(1-jr_*)$ by the projection formula for $\mathcal O_C(-C)=q^*\mathcal O_E(1)$. When $jr_*>1$ it is zero. The first jet in this character is then locally $t$ times a one-form. At any of the at least $mr_*-2$ branch points from nonboundary components the relative coefficient is identically zero near the point. The one-form after division by $t$ also has zero relative coefficient, since $t$ is a nonzero divisor on the relative module there. Its restriction to the covering curve is divisible by $z^{m-1}dz$. Differentiating the original jet shows that the coefficient of $z^{j-1}dz\wedge dt$ vanishes at that point. More explicitly one may project local representatives to character $j$ on a deck-stable chart. Their images in $\Omega_{N/M}^1$ there vanish, and dividing by $t$ preserves this. A multiple of $z^{m-1}$ of character $j$ has coefficient divisible by $y$ after factoring off $z^{j-1}$. Thus (6) has at least $mr_*-2$ distinct zeros downstairs. This is strictly more than $(m-j)r_*-1$ for $jr_*>1$.

The remaining case is $j=r_*=1$. Its relative coefficient vanishes near **every** point of $C$ by the degree bound for $j=1$ and the earlier nonboundary result. Consequently the jet comes from the sheaf $u^*\Omega_M^1$ on $2C$. To check this using representatives, any ambiguity divisible by $t^2$ upstairs that is in $u^*\Omega_M^1$ is divisible by $t^2$ in that subsheaf as well, by the same nonzero divisor argument. On a blowup chart $x=t,\ y=t s$ the jet can be written
$$
                       a\,dt+t b\,ds\pmod {t^2}
$$
with $s$ pulled up from $E$, since the tangential component downstairs on $C$ lies in $q^*\Omega_E^1$ and has no sections. Equivalently it is $(a-sb)dx+b\,dy$. The two coefficients evaluated on $C$ are globally defined functions. Indeed in the chart $t'=st,\ s'=1/s$ the coefficient of $ds'$ divided by $t'$ becomes $a-sb$ on $C$, and that of $dt'$ becomes $a/s$. These functions are constant by compactness, hence zero in a nontrivial character. It follows that $d\theta|_C$ vanishes in this last character also, since $x,y$ are constant along $C$.

This proves $d\theta|_C=0$ as an ambient two-covector for the two tests. The second-order period must vanish. In a local differentiable transport the central form has at least two powers of the curve equation and its frame restricts to zero on the curve by type, so its contribution has order at least three. The linear term has vanishing covector at zero, so after its factor of $\tau$ it too contributes only from order three. The quadratic holomorphic coefficient restricts to zero by type. The [two arithmetic hits](cyclic-surface-quadratic.md#5-the-arithmetic-matrix) nevertheless have a nonzero common multiplier times $s,b$ on this curve. This proves the contradiction for all stated cyclic degrees.

The inequalities in (5) are sufficient tests and do not classify all possible systems. In particular they do not decide general non-invariant classes, large variations among the $r_p$, or the higher-order deformation problem.

## 6. All 3,456 small multiplicity profiles on the ten orbits

Keep the hypotheses of Section 5, including numerical invariance on $W$. Assume now that $r_p$ is constant on each of the ten orbits in Section 2. Equivalently here the numerical class of $L$ is invariant on $M$. **For any cyclic degree $m\ge2$, no quadratic arc is possible when $0\le r_p\le2$.** This includes branch components over the arrangement. As before the branch divisor itself need not be invariant.

Indeed if an exceptional curve over one of the first seven corners is unbranched, its inverse image consists of disjoint copies of the exceptional line, and the persistence obstruction applies. Thus in table order the profile $r$ has its first seven entries in $\{1,2\}$ and its last three in $\{0,1,2\}$. This leaves $2^7 3^3=3456$ profiles. We give the finite tests and their [integer replay](cyclic_surface_profiles.py).

### Divisor comparisons with individual weights

Use the following order on the eight types and let $I$ be the $10$ by $8$ incidence matrix from the table.
$$
       (E_A,E_B,E_C,E_D,L_{AC},L_{AD},L_{BC},L_{BD}).
$$
Let $n_J=\sum_p I_{pJ}$, where $p$ indexes the ten rows here. Because all the multiplicities are constant on orbits, (4) gives the same $L\cdot\widetilde R$ for all components over $J$. Membership in the branch is equivalent to strict negativity. Hence either all or none occur. Let $e_J$ be one in the first case and zero otherwise. If any incident $r_p$ is zero then $e_J=0$. We have
$$
       m Q\cdot J\ \ge\ \ell_J=m(r^t I)_J-(1+n_J)e_J,                \tag{7}
$$
with equality whenever $e_J=1$. For a bound independent of membership we can replace $e_J$ by its largest allowed value, using only the zero entries of $r$.

For $m=2$, divide out the simple zeros of the relative coefficient at the two branch points over **every** center with $r_p=1$, as in the [two-point calculation](cyclic-surface-quadratic.md#4-the-two-branch-points-at-one-exceptional-curve). This calculation is local near the exceptional curve and holds regardless of higher multiplicities elsewhere. Put $k_p=0$ at these centers and $k_p=r_p$ otherwise. For $m\ge3$ simply put $k_p=r_p$ everywhere.

Choose nonnegative weights $w_J$ with $Iw\ge k$. The sufficient test is that
$$
                Q'=Q-P_i/6-\sum_J w_J J
$$
has strictly positive intersection with each of the ten classes
$$
 \mathcal T=\{P_A,P_B,P_C,P_D,\ 2H-\sum E_j,\ H\}
                  \ \cup\ \{2H-\sum_{j\ne v}E_j:v=A,B,C,D\}.
$$
This implies the three strict inequalities of Section 3. Indeed the first four tests bound the individual coefficients $c_j$ by $a'$, and $H$ gives $a'>0$. If there are at most two positive $c_j$ their sum is already less than $2a'$. For three or four use the corresponding test in $\mathcal T$.

For $m=2$ the divisor whose positivity is needed after division is $L+\sum_{r_p=1}B_p-\pi^*F_{\rm bd}$. For $m\ge3$ use $L-\pi^*F_{\rm bd}$ as before. In either case (5) now has coefficient $(Iw)_p-k_p$ at the exceptional curve, and coefficient $w_J$ on each strict boundary transform of type $J$. Here each orbit is expanded into its 216 points. Thus a successful test forces every relative section to vanish on the nonboundary components. The argument of Section 5 then gives a contradiction at $45$. It only uses covering curves over centers with $r_p>0$, since every incident center on an included boundary component has positive multiplicity.

For each $T'\in\mathcal T$ enumerate its representations $T'=\sum d_J J$ with $d_J\in\{0,1\}$. The numbers of representations in the displayed order are $2,2,2,2,2,4,3,3,3,3$. Take $b(T')=\max_d d\cdot\ell$, a lower bound on $m Q\cdot T'$. A representation supported entirely on included types has to attain this bound, by equality in (7). If it does not, the membership pattern is impossible.

For weights $w=x/10$ the exact sufficient inequalities are
$$
        m\Big(6\sum_J x_J(T'\cdot J)+10\max_i(T'\cdot P_i)\Big)
                            <60 b(T')\qquad(T'\in\mathcal T).
$$
The replay uses the integral grid $w_J\in\{0,1,2\}$ and sixteen additional vectors in tenths. For $m\ge3$ the bound $b(T')/m$ is nondecreasing with $m$ using the same upper estimates for $e_J$. Every one of the 3,456 profiles passes already at $m=3$ with those estimates.

For $m=2$ the comparison without specifying membership handles 3,408 profiles. For each of the other 48, inspect all $2^8$ possible membership vectors, in the following order.

| Reason for exclusion | Number of profile and membership pairs |
|---|---:|
| An included type meets a center with $r_p=0$ | 2,768 |
| Divisor comparison using the membership vector | 9,327 |
| Inconsistent equality in (7) | 166 |
| Six-point period rank below | 25 |
| Additional conic below | 2 |
| **Total** | **12,288** |

### Two independent periods at six points on a single curve

An included component over a vertex or line has relative coefficient of degree at most $1+3(1+n_J)$ before division. This follows from (4) and $\pi^*F_{\rm bd}\cdot\widetilde R\le1$. Each incident corner with $r_p=1$ removes six points. If all incident corners have $r_p=1$, the residual degree is negative for either type. On a line component with at least two such corners the residual degree is at most one. Its space of sections has dimension at most one, since two independent sections of degree at most one would give a map of degree one to the projective line on a genus-ten curve.

Take a corner with both types included, one with all incident multiplicities one and the other a line with at least two incident multiplicities one. Fix one component over this latter line. At the six points of the corner on it, the other branch gives zero, even if the six opposite components are different. The [difference formula (7)](cyclic-surface-quadratic.md#4-the-two-branch-points-at-one-exceptional-curve) therefore bounds the rank of these six period rows by one, allowing for arbitrary pointwise factors from the curve obstructions and choice of frames.

In each case used the rank is at least two. In the table a line denotes the type on which the six points are taken. The vertex specifies a generator scaling the three root coordinates of its incident edges by a primitive sixth root. This generator preserves each component over the line because it fixes points on it at the indicated vertex, where the components are disjoint. It acts transitively on the six points over the tested corner. Indeed the stabilizer at that corner is generated by the two incident inertias, and the three generators are independent modulo scalar, checked in the replay.

| Cut | Line | Generator | Inputs if $s\ne0$ | Inputs if $s=0$ |
|---|---|---|---|---|
| 02 | $BD$ | $D$ | $001023,021003$ | $100014,100131$ |
| 04 | $AD$ | $A$ | $003003,021300$ | $001230,010140$ |
| 05 | $BC$ | $C$ | $104001,120111$ | $021210,100311$ |
| 34 | $AD$ | $D$ | $001023,030300$ | $003210,111021$ |
| 45 | $AD$ | $A$ | $001230,030003$ | $003003,041010$ |
| 45 | $BC$ | $B$ | $001230,030003$ | $003003,010113$ |

Each column of a chosen pair hits just one nonzero middle character in the given direction. In the $s\ne0$ column neither input has a $B$ contribution. The two characters restrict differently to the generator, so the two vectors of six periods are independent by the [arithmetic matrix calculation](cyclic-surface-quadratic.md#5-the-arithmetic-matrix). We use this orbit only for the known arithmetic periods downstairs. There is no equivariance hypothesis on the covering deformation.

### The final conic

The two remaining pairs have profile $2121211000$ and membership vectors $00000110$ or $11000110$. Choose plane coordinates with $A,B,C$ the coordinate vertices and $D=(1,1,1)$. Consider the smooth conic
$$
                             xy-yz+z^2=0.
$$
It avoids $C,D$, is tangent to $AC$ at $A$ and $BD$ at $B$, and passes through $AD\cap BC=(0,1,1)$. Thus on $T$ its transform $U$ has class $2H-E_A-E_B$ and passes through precisely the three blown up corners with $r_p=2$. At each it has multiplicity one, so $\rho^*U$ has multiplicity six at every preimage, by the local sixth powers in both coordinates. It misses the corner $04$.

Use the weights $(1,1,0,0,1,1,1,1)/2$ and subtract $U$ as well in $Q'$. Each corner with $r_p=2$ receives weight one from the incident boundary and one from the conic. The replay verifies all ten strict inequalities with the extra term, in both cases. In the effective comparison on $M$ this adds $1/6$ times the strict transform of $\rho^*U$. Thus the relative sections vanish on every nonboundary branch component except possibly those lying over $U$.

At $04$ the $AD$ type is included and $E_D$ is absent. The second branch is nonboundary and cannot lie over $U$. Its relative section vanishes identically, and $AD$ has two incident multiplicities one. The six-point argument for $04$ now applies unchanged. This finishes the exclusion.

The orbit assumption in this section matters. For example (7) with equality on a whole included type would require further justification with different multiplicities at the 216 points. The arguments leave such variable cases beyond Section 5, non-invariant branch classes in general and higher arithmetic orders open.

## Replay

Run the [quadratic period calculation](cyclic-surface-quadratic.md#replay), then from the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 research/cyclic-triple-residual/cyclic_surface_nodes.py
python3 research/cyclic-triple-residual/cyclic_surface_profiles.py
~~~

The first replay checks the incidences, the cuts, orbit sizes, intersection counts and endpoints of the numerical bounds. The second checks all multiplicity profiles, degree comparisons, the six-point character pairs and the conic. Both use exact arithmetic. The cover geometry and the deductions from the inequalities are written for mathematical review.
