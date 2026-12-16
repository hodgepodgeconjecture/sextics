# Nodal double covers without numerical invariance

**Results for review in characteristic zero.** Use the [degree-540,432 assignment](cyclic-surface-single.md), the [six-line model](cyclic-surface-nodes.md#1-the-six-lines-and-their-cover) $M\xrightarrow{\pi}W\xrightarrow{\rho}T$, and the [total correspondence and quadratic period hypotheses](cyclic-surface-quadratic.md#1-the-surface-and-the-eighth-cut). The double locus on this component of the semistable parameter surface is a smooth general fiber of any of the four curve projections after Stein factorization, or empty. The neighbor is arbitrary. Let $N\to M$ be a smooth double cover with smooth branch meeting each exceptional curve transversely in two points or missing it. On $W$ the branch after blowdown is a reduced nodal divisor
$$
                       \Delta\ \sim\ 2L_0 .
$$
Its normalization is the branch on $M$. We make **no invariance assumption** on $\Delta$ or its numerical class.

Suppose the leading change of fourfold is $\tau^2(sS+bB)$ with $s\ne0$. This includes the line to the protected member. Throughout this note $F$ denotes the full general fiber on $W$ used to bound poles. For empty double locus any of the same four bounds suffices. For a numerical class $X$ on $W$ let $\bar X$ be its average under the $6^5$ coordinate scalings modulo common scalar. Set
$$
                  V(X)=\bar X^2-X^2=-(X-\bar X)^2 .
$$
This is nonnegative by the Hodge index theorem. The following are necessary conditions.

* Of the 1,728 required nodes, at least **1,620** must have a nonzero branch derivative on a component outside the arrangement for at least one input.
* The branch class must satisfy **$V(\Delta)\ge5412$**. Even after retaining five additional sets of differences of divisors over the arrangement, the remaining squared norm must be at least **4,042** for each of the six choices in Section 4.
* On the protected $S$ line at least **21 of 23** independent period directions must be supplied by evaluations outside the arrangement, in the sense of Section 1. When one irreducible curve supplies all such evaluations, the two lower bounds in the preceding bullet improve to **6,942** and **5,476**.
* A separate bound is **$V(\Delta)>\frac{27}{50}(\bar\Delta-2F)^2$**. Only this proportional bound uses an orbifold surface inequality.

In particular the quadratic arc is impossible if $L_0$ is numerically the sum of an invariant class and **any subset of the 360 individual arrangement curves**, with no requirement to take whole orbits. The same holds for real coefficients lying in an interval of length one within each type. The invariant summand can even be replaced by an arbitrary class from one of the six 30-dimensional spaces in Section 4. This includes classes with trivial stabilizer. The conditions do not exclude all numerical classes. They give no certificate for the [fixed instance](../../data/cyclic-triple-residual/instance.rec).

## 1. Where a branch derivative is required

Use the [corner table](cyclic-surface-nodes.md#2-resolving-the-assignment) and first eight rows in its order. Each row has 216 centers. For this calculation denote a type on $T$ by a vertex or edge without its $E$ or $L$ prefix. The order on the ten types is
$$
                     A,B,C,D,AB,AC,AD,BC,BD,CD .
$$
There are 36 disjoint curves $R$ on $W$ over each type $J$, all of genus ten and square $-6$. Each meets six centers per incident corner. The full pole bound has $36F\equiv\rho^*P_i$ with $P_i=H-E_i$, so $F\cdot R\le1$.

The [seven two-direction rows](cyclic-surface-boundary.md#4-exceptional-curves-detect-the-arithmetic-motion) are active. At $12$, input $001410$ has just one nonzero hit, with coefficient proportional to $s$. This forces a node there as well. Indeed without a node the inverse image of the exceptional line consists of two disjoint lines of square $-1$, contradicting persistence. We use no activity requirement at the last two corner sets.

On the normalization $\nu$ of $\Delta$ the mixed coefficients give sections
$$
                     a_h\in H^0(\nu^*\mathcal O_W(F-L_0)).
$$
At any active node the row of periods, as a linear functional of the 67 inputs $h$, is a common nonzero scalar times $a_h(p_+)-a_h(p_-)$. This is the [two-point formula and normalization test](cyclic-surface-quadratic.md#7-differences-on-the-normalization-in-the-two-point-case). One divides also at any nodes over the two unused corners, by the same local formula. For $b=0$ the joint rank is 23. We keep track of the individual rows since their distribution over the 36 curves gives information lost in the rank alone.

Write $Z$ for the sum of the **nonarrangement** irreducible components of $\Delta$ on whose normalization at least one $a_h$ is nonzero. Write $Y=\Delta-Z$. Degree on each component gives
$$
                  \Delta\cdot Z\ \le\ 2F\cdot Z .                       \tag{1}
$$
Here $\Delta$ itself occurs on the left. Replacing it there by its orbit average would not be justified.

If a curve $R$ of the arrangement is in the branch and has $n$ required incident corners then $\Delta\cdot R\ge-6+6n$, counting the other local branch at each node. For $n\ge2$ all the relative sections vanish on it. At each of the six corners
$$
                     02,\ 05,\ 13,\ 34,\ 45,\ 12
$$
both types have $n\ge2$. Call these the six selected corners. At all $6\cdot216$ points at least one branch belongs to $Z$.

### The two remaining corners

At $04$ the line $AD$ has three required corners, but the vertex $D$ has only one. If its curve $R$ is included, $\Delta\cdot R\ge0$. The degree of the relative bundle on it is at most one. Its sections have dimension at most one, since two independent sections would give a map to the projective line of degree at most one on a genus-ten curve. The same situation occurs at $35$ on $C$.

Fix one vertex curve $R$. The six points on it over the indicated corner form a single orbit under scaling the slot corresponding to $CD$, namely $y_5$. Indeed this is scaling one of the two nonzero direction coordinates at the marked points of the vertex Fermat curve. Each input in the following table hits a single middle character with nonzero $S$ coefficient and zero $B$ coefficient. The exponents are for the action of this sixth root, using the [arithmetic matrix](cyclic-surface-quadratic.md#5-the-arithmetic-matrix).

| Cut | Vertex | Inputs | Exponents | Maximum number of proportional rows among the six |
|---|---|---|---|---:|
| 04 | $D$ | $003003,131001$ | $2,1$ | 1 |
| 35 | $C$ | $030300,100014$ | $1,5$ | 2 |

The ratios of the two nonzero columns have these repetition counts by taking the gcd of the exponent difference with six. If a point has no contributing nonarrangement branch, the vertex curve alone must supply the difference. All such rows on the same $R$ must be proportional, even with point-dependent nonzero factors. Thus at least five points on each $D$ curve, and four on each $C$ curve, need a contributing nonarrangement branch. This argument uses the symmetry of the **known periods on the original surface**. The proposed smoothing needs no group action.

The resulting count is $1296+36(5+4)=1620$. It gives the following lower bounds on $Z\cdot R$.

| Bound | $A$ | $B$ | $C$ | $D$ | $AB$ | $AC$ | $AD$ | $BC$ | $BD$ | $CD$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| On each curve, $6l_J$ | 12 | 12 | 4 | 5 | 0 | 12 | 12 | 12 | 12 | 0 |
| Mean over a type, $6r_J$ | 12 | 12 | 4 | 5 | 0 | 12 | 17 | 16 | 12 | 0 |

At $AD,BC$ only the mean uses the extra five and four points. A single line curve sees points on several different vertex curves. Each contribution to these bounds is at least one even in case of tangency, and a node with two branches in $Z$ counts at least twice.

### How much of rank 23 must come from $Z$

For $s=1,b=0$ let $V_Z$ in the dual of the 67 inputs be the span of evaluations of $a_h$ on the normalized components of $Z$, taking all points. Trivializations only rescale the evaluations. The six selected corners give a subspace $V_0\subset V_Z$ of dimension **20** by the [replay](cyclic_surface_asymmetric.py). Modulo $V_0$ just three more nonzero arithmetic rows occur after Fourier separation.

| Cut | Middle label | Exponent on $y_5$ |
|---|---|---:|
| 04 | $313113$ | 2 |
| 04 | $434001$ | 1 |
| 35 | $403014$ | 5 |

These rows are independent modulo $V_0$. At each individual $D$ curve the six actual rows at $04$ span the same two new dimensions modulo $V_0$, since the two characters restrict differently and their multipliers are nonzero. At most one dimension comes from the vertex curve. The line curve contributes zero. Thus $V_Z/V_0$ meets this two-dimensional space in at least one dimension and $\dim V_Z\ge21$. If any $D$ curve is absent from the branch or has identically zero relative coefficients, the two new dimensions both belong to $V_Z$ modulo $V_0$. Any such inactive $C$ curve adds the separate $35$ dimension as well. Thus each of the two vertex types with an inactive curve increases this lower bound by one, up to 23.

Let $c$ be the number of components of $Z$ and put $e=(F-L_0)\cdot Z\ge0$. The total section dimension on their normalizations is at most $e+c$. In particular $e\ge21-c$ on the protected line. If $Z$ is irreducible then **$e\ge40$**. Indeed by (2) below the four maps to the plane sextics have sum of degrees
$$
                  36(k+H)\cdot Q\ge402 .
$$
At least one has degree at least 101 and Riemann–Hurwitz gives genus at least 910. For $e<40$ the line bundle with at least 21 sections is special by Riemann–Roch and Clifford's inequality gives $h^0\le1+e/2<21$. Applying Clifford for $e<44$ gives $e\ge44$ if both extra dimensions are forced. These degree bounds improve the absolute tests in Section 5 by adding $2e$ to the required lower bounds, since (1) has slack exactly $2e$.

## 2. The numerical calculation on the plane

Write $k=-K_T=3H-\sum E_i$. The ten types are the $(-1)$-curves of the blown up plane and their sum is $2k$. Use the intersection form $\operatorname{diag}(1,-1,-1,-1,-1)$ in coordinates $aH-\sum b_i E_i$. Put
$$
          \bar Z=\tfrac16\rho^*Q,\quad q_J=Q\cdot J,\qquad
          \mathcal P=\{Q:q_J\ge r_J\text{ for all }J\}.
$$
Averages are pullbacks by the finite quotient, as in the [invariant case](cyclic-surface-nodes.md#3-positivity-on-the-branches-through-the-45-nodes). The mean intersection over $J$ is $6q_J$, so $Q\in\mathcal P$. We have
$$
             \bar Z^2=216 Q^2,\qquad 2F\cdot Z=72P_i\cdot Q .
$$

Here are details for reproducing the finite inequalities. The polyhedron $\mathcal P$ has 11 vertices, obtained by taking the feasible solutions of the independent sets of five equalities. The recession cone is pointed since the types span. Intersecting independent sets of four homogeneous equalities and testing both directions gives its ten rays, generated by
$$
     \mathcal T=\{P_i\}_{i=A}^D\ \cup\
         \{2H-\textstyle\sum E_i,\ H\}\ \cup\
         \{2H-\textstyle\sum_{j\ne i}E_j\}_{i=A}^D .
$$
In particular an invariant class coming from an effective nonarrangement curve has its plane class in this cone by nonnegative intersection with each type.

The [replay](cyclic_surface_asymmetric.py) uses the following elementary convention. Homogenize with a last coordinate $t$. Use the 11 rows $(Q,1)$ from vertices and ten rows $(T',0)$ from rays. Every $(Q,1)$ in question is a nonnegative sum of the rows, with the vertex coefficients summing to one. For linear tests evaluate on the rows. For a quadratic lower bound $c$ evaluate the symmetric bilinear form on **every pair** of rows, requiring at least $c$ for two vertex rows and at least zero otherwise. Expanding a nonnegative combination proves the desired bound. In particular
$$
                 k\cdot Q\ge67/6,\qquad
                 Q^2\ge(839/450) k\cdot Q .                          \tag{2}
$$

## 3. A proportional obstruction

For this section use [Langer, *Logarithmic orbifold Euler numbers of surfaces with applications*, Theorem 0.3](https://arxiv.org/pdf/math/0012180). The absolute bounds below are independent of this theorem.

The canonical formula is $K_W=\rho^*(K_T+\frac56\sum J)=\frac23\rho^*k$ in rational classes. In particular $K_W$ is ample, using the anticanonical class on the plane blown up at four points in general position. The open complement of the ten curves in $T$ has Euler number $7-(20-15)=2$. Each open boundary curve has Euler number $-1$, and there are 15 corners. Therefore
$$
    c_2(W)=2\cdot6^5-10\cdot6^4+15\cdot6^3=5832,\qquad
    K_W^2=17280,\qquad 3c_2(W)-K_W^2=216.
$$
Let $d=72 k\cdot Q$. Then $K_W\cdot Z=12d$ and (2) gives $d\ge804$ and $\bar Z^2\ge(839/150)d$.

Apply the stated theorem to $(W,\alpha Z)$, $\alpha=1/4$. The support is at worst nodal, including possible self-nodes. The pair is log canonical and a multiple of $K_W+\alpha Z$ is effective. If $n_Z$ counts the nodes of $Z$ alone, the sum of $2g-2$ over its normalized components is $K_W\cdot Z+Z^2-2n_Z$. At each node the weighted multiplicity and weighted number of branches are both $2\alpha$. Thus the theorem gives
$$
   0\le 216+\alpha\big(K_W\cdot Z+(3-\alpha)Z^2-(6-3\alpha)n_Z\big).
$$
Dropping the last improvement gives
$$
                   -Z^2\le\tfrac4{11}(12d+864)\le(3504/737)d .
$$

Let $U=\bar\Delta-2F$. If $U^2>0$ then $U$ and $\bar Z$ are in the same positive cone, as is seen by intersecting with $K_W$ using $\Delta\ge Z$ and $K_W\cdot F=288$. By (1) and Cauchy–Schwarz in the negative definite orthogonal complement of the invariant classes,
$$
      \sqrt{V(\Delta)V(Z)}\ \ge\ U\cdot\bar Z\
                                  \ge \sqrt{U^2\bar Z^2}.
$$
Consequently
$$
    V(\Delta)\ \ge\ \frac{839/150}{839/150+3504/737}U^2
                   =\frac{618343}{1143943}U^2>\frac{27}{50}U^2 .
$$
For $U^2\le0$ the strict final inequality follows from the absolute bound below.

## 4. Keeping individual fiber components

We prove the absolute bounds in parallel for two projections $\Pi$ in the numerical divisor space of $W$.

* The first is the group average.
* For the second, take any perfect matching $\mathcal M$ of the ten types, pairing only types that meet. There are six such matchings. Keep the invariant part and the additional five-dimensional space at each of the five matched corners defined below. Thus the projection retains 30 dimensions in total.

Write $V_\Pi(X)=(\Pi X)^2-X^2$. In each case $\Pi$ is orthogonal for the intersection form and the discarded space is negative definite. In formulas for the group average put $\mathcal M=\varnothing$.

### The groups of six curves

The incidence between the curves over any meeting types $J,K$ consists of six disjoint complete bipartite graphs on six plus six vertices. Here is a check using the coordinate scalings. In the six slots in the [plane calculation](cyclic-surface-nodes.md#1-the-six-lines-and-their-cover), the inertia for a line is generated by scaling that slot. For a vertex it is simultaneous scaling of its three incident slots. The node over a corner has stabilizer generated by the two corresponding inertias, of order 36. The stabilizer $G_J$ of each component over $J$ has order $6^5/36=216$. It contains its own inertia and those of the three neighboring types, since the neighboring inertias fix points on it. These generators have annihilator of order 36 among characters, hence generate $G_J$.

The replay checks that $(G_J+G_K)^\perp$ in the character group is cyclic of order six for each corner, with disjoint sets of nontrivial characters for distinct corners. Thus $G_J+G_K$ has index six, and $G_J\cap G_K$ has order 36 and is the point stabilizer. The points form one orbit. Two components with a common point have a unique such point, by this stabilizer equality. The cosets of the sum subgroup give the six groups on either side, with every pair incident within a group. Each of the 15 corners is treated this way, including the five not blown up.

For one corner, write $U_t$ for the sum of the six curves on the $J$ side in group $t$, and $U'_t$ for the corresponding $K$ side. Here $t$ runs over six values. We have $U_t^2=(U'_t)^2=-36$ and $U_t\cdot U'_t=36$, with zero pairings across different groups. The classes $U_t+U'_t$ are numerically equal, since their differences have square zero and are orthogonal to the invariant ample class. The space of sums $\sum u_t U_t$ with $\sum u_t=0$ has dimension five. These spaces are orthogonal to the invariant part and to each other by the distinct character sets, also closed under inversion.

For $Z$ the contribution of this corner to $\Pi Z$ is
$$
                      \sum_t u_t U_t,\qquad
                u_t=q_J-Z\cdot U_t/36 .
$$
In fact $\bar Z\cdot U_t=36q_J$ and the $u_t$ sum to zero. By the equality for $U_t+U'_t$, $Z\cdot U'_t/36=q_K+u_t$. For a matched type the intersection $(\Pi Z)\cdot R$ is the mean of $Z\cdot R$ in its group of six, since no other matched corner uses this type. For the plain average take all 36 together.

Set $x_J=q_J-l_J$. The pointwise bounds in Section 1 give
$$
            -x_K\le u_t\le x_J,\qquad \frac16\sum_t u_t^2\le x_Jx_K .
$$
The second inequality follows by summing $(x_J-u_t)(x_K+u_t)\ge0$. Consequently
$$
           (\Pi Z)^2\ \ge\ 216\left(Q^2-\sum_{JK\in\mathcal M}x_Jx_K\right).
                                                                         \tag{3}
$$

## 5. Accounting for the other branch at a node

Let $w$ count nodes over the six selected corners where **both** local branches are in $Z$, including self-nodes. At the other $1296-w$ points one branch belongs to $Z$ and the other to $Y$. The three types $A,BC,BD$ meet each selected corner exactly once between them. Hence
$$
                     w\le216\sum_{J=A,BC,BD}(q_J-r_J).                \tag{4}
$$
Indeed the excess over the forced intersections of Section 1 counts the second branch at least once. At $BC$ the baseline includes the 144 required points from $35$, disjoint from the selected corners.

We claim
$$
              2(\Pi Z)\cdot Y-Z\cdot Y \ \ge\ 1296-w-\epsilon ,
           \quad
           \epsilon=\begin{cases}66&\mathcal M=\varnothing,\\
                                  104&\text{perfect matching}.
                     \end{cases}                                     \tag{5}
$$

**Nonarrangement components of $Y$.** For such a component $C$, put $\bar C=\rho^*T'/6$, so $T'$ lies in the recession cone of Section 2. Write $c_J=T'\cdot J$. At a matched corner the coefficients $v_t$ for $C$ are analogously in $[-c_K,c_J]$. The mean of $u_t v_t$ is at most both $x_J c_K$ and $x_K c_J$, by multiplying the appropriate nonnegative linear factors and using the zero means. Use their arithmetic mean as an upper bound. We obtain
$$
   2(\Pi Z)\cdot C\ \ge\
     216\left(2 Q\cdot T'-\sum_{JK\in\mathcal M}(x_J c_K+x_K c_J)\right)
                \ \ge\ 216\sum_{J\in\mathcal I} c_J,                   \tag{6}
$$
where $\mathcal I$ consists of all types except $AB,CD$. The last inequality is checked on the 21 rows for $Q$ and ten rays for $T'$ as in Section 2. The right side is the number of intersections, with multiplicities, with all curves over $\mathcal I$. Every intersection of $C$ with $Z$ is an ordinary node of the branch over one of the ten blown up corners. Both incident types are in $\mathcal I$. This gives at least $2Z\cdot C$ on the right of (6). After subtracting $Z\cdot C$ we have counted at least all the required mixed nodes on $C$.

**Arrangement components of $Y$.** In a group of $a$ curves of type $J$ let $b$ of them be in $Y$ and $m$ be the sum of $Z\cdot R$ over those $b$. Here $a=36$ or $6$. Put $p_J$ equal to six times the number of selected corners on $J$, and $h_J$ equal to six times the number of all blown up corners on it. Each included curve meets $Z$ at most $h_J$ times, again because every intersection is a transverse node. Thus $6b l_J\le m\le b h_J$. We need count at most $b p_J$ mixed nodes here. The shortfall in (5) from this group is at most
$$
            b p_J + m-\frac{2b}{a}\big(m+(a-b)6l_J\big).
$$
Check its maximum for $0\le b\le a$ integral and both endpoints of the interval for $m$. For $a=36$ and $J=AD,BC$, use instead $2(6r_J)-h_J\ge p_J$ from the known full mean, giving no shortfall there. Summing the resulting maxima times $36/a$ over the types gives $1177/18<66$ for the plain average and $104$ for the matchings. This proves (5).

### The absolute bounds

By expanding the two squares and using (1),
$$
 \begin{aligned}
   V_\Pi(\Delta)
     &= V_\Pi(Y)+(\Pi Z)^2-\Delta\cdot Z
                         +2(\Pi Z)\cdot Y-Z\cdot Y\\
     &\ge (\Pi Z)^2-2F\cdot Z+1296-w-\epsilon .
 \end{aligned}
$$
By (3) and (4) a lower bound before subtracting $\epsilon$ is
$$
   216\left(
      Q^2-\sum_{JK\in\mathcal M}x_Jx_K
      -P_i\cdot Q/3+6-\sum_{J=A,BC,BD}(q_J-r_J)
   \right).                                                         \tag{7}
$$
In the homogenized test of Section 2 the paired entries involving a ray are all nonnegative. Over all four choices of $i$ the minimum entries on pairs of vertex rows are 5,478 for the plain average and $4638,5178,4758,4146,5130,4146$ for the six matchings in replay order. This proves
$$
             \boxed{V(\Delta)\ge5412,\qquad
                   V_\Pi(\Delta)\ge4042\ \text{for every matching}.}
$$
These are sufficient lower estimates. No sharpness is claimed.

### A zero count on the protected line

Assume $b=0$ and $Z$ irreducible. There is a linear combination of the 67 inputs annihilating $V_0$ but not $V_Z$, by the strict dimension increase in Section 1. Its section on the normalization of $Z$ is nonzero. At each of the $1296-w$ selected nodes with one branch on $Z$, its difference is zero and the section on the other branch is zero. This gives distinct zeros on the normalization and hence
$$
                              e\ge1296-w .
$$
The same argument for reducible $Z$ counts only the zeros on components where the chosen section is not identically zero.

Keep the $2e$ slack in (1). We can now replace $1296-w$ in the bound for $V_\Pi$ by $a(1296-w)$ for any $0\le a\le3$. Count both ends of each selected corner as in (4), using the same baseline intersections including the two extra vertex cuts. This gives
$$
            w\le108\sum_{J=A,B,AC,AD,BC,BD}(q_J-r_J).
$$
In (7) replace $6-\sum_{J=A,BC,BD}(q_J-r_J)$ by
$$
                  a\left(6-\tfrac12\sum_{J=A,B,AC,AD,BC,BD}(q_J-r_J)\right).
$$
Use $a=3$ for the group average and $a=7/3$ for a matching. These choices keep all paired entries involving rays nonnegative. The vertex pair minima are now $7008$ and $5808,6078,5928,5580,5958,5580$, respectively. Subtracting the same corrections yields
$$
                 \boxed{ V(\Delta)\ge6942,\qquad V_\Pi(\Delta)\ge5476 .}
$$
Only the contributing part $Z$ has been assumed irreducible here. The rest of the branch can still be reducible.

## 6. Consequences for asymmetric classes

First, every root class in one of the 30-dimensional spaces in Section 4 fails the matching bound. More generally one may add any class whose orthogonal remainder has squared norm less than $4042/4$, since $\Delta\sim2L_0$.

Here is a second application without any residual symmetry requirement. Suppose
$$
              L_0\equiv L_{\rm inv}+\sum_R c_R R,
$$
where $L_{\rm inv}$ is numerically invariant and, separately within each type, the real coefficients $c_R$ have range at most one. The assertion concerns a representation of the numerical class. No component is required to occur in the branch itself. Subtract the mean of the coefficients of each type, leaving coefficients $v_R$. These represent $L_0-\bar L_0$. The variance bound for numbers in an interval of length one gives $\sum_R v_R^2\le360/4=90$.

To bound the negative intersection form on this presentation, at each type view its 36 coefficients as a mean-zero vector $v_J$. For one incident corner take the orthogonal projection $v_{J,K}$ to the vectors constant within the six groups there, with the ordinary Euclidean inner product. At a fixed type these projections for the three neighbors have orthogonal images on the mean-zero space by the character calculation in Section 4. Therefore $\sum_K\|v_{J,K}\|^2\le\|v_J\|^2$.

For each corner the incidence matrix consists of six all-ones blocks of size six, hence only these projected vectors contribute and its operator norm is six. The off-diagonal terms of the negative intersection form are bounded above, per corner, by $6(\|v_{J,K}\|^2+\|v_{K,J}\|^2)$. The diagonal contributes $6\sum_R v_R^2$. This gives
$$
            V(\Delta)=4V(L_0)\le4\cdot12\cdot90=4320<5412.
$$

For example choose just one curve over each of $A,B,C$ and add their sum to an invariant root class. The numerical class records the three choices by intersection with the disjoint negative curves of these types. Fixing a chosen curve over a vertex requires equal scalings on the three slots not incident at the vertex, by its stabilizer in Section 4. For these three vertices the only common scaling is scalar, trivial in the group. These classes can even be realized by nodal systems of the required kind. Add a sufficiently high invariant very ample twist on $W$ to the root class. For the doubled system prescribe vanishing to order two at each of the 1,728 points and ordinary tangent cones there, and avoid all other centers. Surjectivity on fixed finite jets and generation away from the prescribed points follow from Serre vanishing and global generation of high twists of the fixed ideal. Bertini gives smoothness elsewhere. Blowing up yields smooth transverse branch with the required even class. The obstruction is to the arithmetic motion.

### Dimension of the span of all arrangement components

The same incidence calculation gives a useful exact decomposition. On coefficients with zero mean within each of the ten types, use the 15 pairs of five-dimensional group spaces on the two sides of the corners. These pairs are mutually orthogonal in coefficient space. On each pair the negative intersection matrix is
$$
                    6\begin{pmatrix} I&-I\\-I&I\end{pmatrix}.
$$
Indeed only the common corner couples its two group spaces. On the remaining $360-10-2\cdot15\cdot5=200$ coefficient dimensions the matrix is $6I$. Thus the image of the 360 curves in numerical classes has dimension **280**, comprising the five invariant dimensions, 75 dimensions of corner differences and 200 further dimensions. A vector in the radical on the mean-zero space is numerically zero by orthogonality to an ample invariant class and the Hodge index theorem. The constant vectors by type span the pullback of the plane classes.

### Allowing both variations at once

In fact $L_{\rm inv}$ in this last test can be **any class in a single matching space** of Section 4. Fix its projection $\Pi$ and set $X^\perp=X-\Pi X$, with inner product $\langle X^\perp,Y^\perp\rangle=-X^\perp\cdot Y^\perp$. There are four matchings for which (7) minus 104 gives more than 4,320. For these the same upper bound on $V_\Pi(\Delta)$ works immediately, since projecting away additional negative directions only decreases the squared norm.

For the two matchings containing the corner $AB,CD$ we retain the nonnegative term $V_\Pi(Y)$ in Section 5. Let
$$
      E=216\sum_{J=A,B,C,D}(q_J-l_J),\qquad
      U_1=\tfrac12\sum_{R\ {\rm over\ vertices}}c_R R .
$$
In (7) subtract $E$ as a further linear term. The exact same pairwise test, now including the 104 correction, gives 3,958 and 3,982. Thus
$$
              V_\Pi(\Delta)-V_\Pi(Y)-E\ge3958.                       \tag{8}
$$

The left side is bounded above by completing the square. From $\|Y^\perp-U_1^\perp\|^2\ge0$ and $\Delta=Z+Y$ we have
$$
    V_\Pi(\Delta)-V_\Pi(Y)
           \le V_\Pi(\Delta-U_1)+2\langle U_1^\perp,Z^\perp\rangle.
$$
The last term is $\sum c_R(\Pi Z-Z)\cdot R$ over vertex types. Shift the $c_R$ separately into $[0,1]$ in each type, which does not affect this pairing. It is at most $E$ because $Z\cdot R\ge6l_J$ and the sums of the intersections with $\Pi Z$ and $Z$ agree within each type.

In $\Delta-U_1$ the four vertex coefficient ranges have been reduced to three quarters of the previous ranges. Applying the same Euclidean estimate as above gives
$$
         V_\Pi(\Delta-U_1)\le4\cdot12\cdot9\big(6+4(3/4)^2\big)
                                 =3564 ,
$$
contradicting (8). This proves the combined exclusion for every matching. The unrestricted part must be in one matching space, with no such assertion for a sum of arbitrary classes from different matchings.

## 7. Scope and replay

Apart from the additional rank, degree and zero count estimates explicitly for the protected line, these tests apply also for $b\ne0$ as long as $s\ne0$, since both inputs in each of the two local tests and the chosen $12$ input have zero $B$ coefficient. For the pure $B$ direction these particular estimates are not asserted. Classes beyond the inequalities, other types of ramification and arithmetic orders greater than two remain open. The [normalization rank and adjunction conditions](cyclic-surface-quadratic.md#7-differences-on-the-normalization-in-the-two-point-case) still apply to any remaining nodal candidate.

Run the [six-line checks](cyclic-surface-nodes.md#replay), then from the repository root with assertions enabled run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_asymmetric.py
~~~

The program checks the arithmetic characters, stabilizers, incidence counts, polyhedron and all pairwise inequalities using exact arithmetic. The geometric arguments are for review and have not been formalized in Lean.
