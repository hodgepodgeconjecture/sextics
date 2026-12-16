# A nodal double cover at a reducible fiber

**Result for review over $\mathbb C$.** Keep the [total correspondence and quadratic period assumptions](cyclic-surface-quadratic.md#1-the-surface-and-the-eighth-cut) for the degree-540,432 assignment, with the [six-line model](cyclic-surface-nodes.md#1-the-six-lines-and-their-cover) $M\to W\to T$. The double locus is a smooth general fiber of one of the four projections after Stein factorization, or empty. Take a smooth double cover of $M$ with smooth branch meeting each exceptional curve transversely in two points or missing it. Denote the branch after blowdown to $W$ by $\Delta\sim2L_0$. The leading fourfold change is $\tau^2(sS+bB)$ with $s\ne0$, including the protected line. The neighbor is arbitrary.

The following table gives **separate exclusions**, one for each row. Write $P_i=H-E_i$ for the plane pencil specifying the pole bound $F$ on $W$. With empty double locus any row may be used. A type is one of the ten boundary curves on $T$, written without the prefix $E$ or $L$. The two types $J,K$ in the row satisfy $J+K=P_i$ in numerical classes. They meet at the indicated active corner.

| Pencil | Cut | Pair of types | Points requiring a contribution outside the arrangement, at least |
|---|---|---|---:|
| $P_A$ | $04$ | $D,AD$ | 180 |
| $P_B$ | $35$ | $C,BC$ | 144 |
| $P_C$ | $05$ | $B,BC$ | 216 |
| $P_C$ | $13$ | $A,AC$ | 216 |
| $P_D$ | $02$ | $B,BD$ | 216 |
| $P_D$ | $34$ | $A,AD$ | 216 |

For one row, let $g_J,g_K$ generate the two order-six inertia groups, acting on $W$ by coordinate scalings. For instance, for a vertex one scales the three incident slots together. Put $B_J=\sum_{R\ {\rm over}\ J} R$ and similarly for $K$. There are 36 curves in each sum. At a corner the incidence between these two sets consists of six complete bipartite graphs with six vertices on each side. The three neighbors of a type give three different partitions into groups of six.

**Theorem.** Suppose the numerical class of $\Delta$ is fixed by $g_J$ and $g_K$. The quadratic arc is impossible under either of the following conditions.

1. For each of $J,K$, and for each of its three partitions, the six sums of $\Delta\cdot R$ over the six groups are equal.
2. Over at least one of the two optional corners $C,AC$ and $D,BD$, the set of actual nodes is invariant under both $g_J$ and $g_K$. This includes a full or empty set there.

The first alternative allows arbitrary node choices on both optional sets. The second allows unequal sums. The branch, the root bundle, the smoothing and the cylinder need no equivariant structures.

For an **irreducible branch on the protected line**, [Section 7](#7-irreducible-branch-on-the-protected-line) gives additional exclusions using order-three elements. With unrestricted coefficients at one type and an invariant summand, 28 of the 40 choices of type and pole pencil are excluded. The other 12 have large necessary degree bounds. [Section 6](#a-single-contributing-curve-allowing-other-components) excludes 22 choices with zero group sums if only the contributing nonarrangement part is irreducible.

### Subspaces excluded in the 280-dimensional span

Use the [decomposition of the numerical span of the arrangement](cyclic-surface-asymmetric.md#dimension-of-the-span-of-all-arrangement-components). For each row the first alternative excludes all root classes of the form
$$
     L_0\equiv L_{\rm inv}+\sum_{R\ {\rm over}\ J,K} a_R R
$$
where $L_{\rm inv}$ is invariant under the whole deck group and, within each of the two types, the coefficients sum to zero on every group in each of the three partitions. There is **no bound on the coefficients**. This is a 45-dimensional space, with five invariant dimensions and two independent sets of 20 further dimensions. Either set can be used alone. For the second alternative the coefficients over $J,K$ may be completely arbitrary. This gives 70 dimensions.

Indeed the two inertias preserve every individual curve over $J$ and $K$, since the groups are abelian and a curve over either type meets a fixed curve of the other inertia. Coefficients of zero group sums at a type contribute to intersections at that type by $-6$ times the coefficients themselves and make zero contribution on every other type. On a single type the three five-dimensional group spaces and the constant space leave $36-15-1=20$ dimensions. For the larger space include the corner differences on the five corners incident to $J$ or $K$, counting their common corner once. These contribute $5\cdot5=25$ dimensions. The [replay](cyclic_surface_inertia.py) also checks by characters that this is the entire subspace fixed by both inertias inside the 280 dimensions. The theorem itself does not require membership in that span.

## 1. Incidence and periods used in the proof

We use the [resolved corner list](cyclic-surface-nodes.md#2-resolving-the-assignment) and [local period and degree tests](cyclic-surface-asymmetric.md#1-where-a-branch-derivative-is-required). In particular the following facts hold.

* All 1,728 points in the eight active corner sets are nodes of $\Delta$. The other nodes can only be among the 432 points in the two optional sets. The divisor is reduced and nodal, with possible self-nodes.
* Each point counted in the last column of the table has at least one local branch on a nonarrangement component $Q$ with
  $$
                           \Delta\cdot Q\le 2 F\cdot Q .                \tag{1}
  $$
  This follows from the nonzero section on its normalization of the pullback of $F-L_0$. At $04$ and $35$ the only possible contributions from the arrangement are from the vertex, $D$ and $C$ respectively. The six-point character calculation gives at least five and four of the six points per vertex curve requiring a nonarrangement contribution. In particular a point lacking such a contribution must have the vertex curve in $\Delta$.
* Each arrangement curve $R$ has square $-6$ and contains six points per incident corner. If $R$ is in $\Delta$, then $\Delta\cdot R=n_R-6$, where $n_R\le18$ counts the actual nodes on it. If absent, its intersection is at least $2n_R$.

The [six groups at a corner](cyclic-surface-asymmetric.md#the-groups-of-six-curves) also give
$$
                 B_J+B_K\equiv6F,\qquad U_t+U'_t\equiv F.             \tag{2}
$$
Here $U_t,U'_t$ are the sums on opposite sides of group $t$. Indeed $\rho^*J=6B_J$ and $36F\equiv\rho^*P_i$. The six sums $U_t+U'_t$ are numerically equal. Their pairwise differences have square zero and are orthogonal to an invariant ample class. Apply the Hodge index theorem.

Each inertia fixes its own reduced boundary pointwise. Locally at the intersection write $x=0$ for $J$ and $y=0$ for $K$ upstairs, with generators multiplying $x$ and $y$ independently by primitive sixth roots. On any corner set a generator fixes all points if its type occurs there, and otherwise has orbits of length six. This last assertion follows by intersecting the cyclic group with the point stabilizer generated by the two inertias of that corner. All 150 checks are included in the replay.

## 2. One side must account for most of the points

Say a component $Q$ is missing from a translate $g\Delta$ if it is not contained in its support. For $g$ a nonidentity power of $g_J$, when $Q$ is a nonarrangement component of $\Delta$ missing from $g\Delta$,
$$
                \Delta\cdot Q=(g\Delta)\cdot Q\ge B_J\cdot Q.         \tag{3}
$$
Indeed $g\Delta$ contains $gQ$. A local equation of $gQ$ restricts on $J$ to the equation of $Q$ up to a unit, since $g$ fixes $J$ upstairs pointwise. Thus the local intersection ideal of $Q,gQ$ is contained in that of $Q$ and the reduced boundary. Sum the lengths. This uses numerical invariance only in the equality. The same applies to $K$.

Let $Q$ satisfy (1) and pass through one of the 216 points of our row. By (2) we have $F\cdot Q>0$ and at least one of $B_J\cdot Q,B_K\cdot Q$ exceeds $2F\cdot Q$. Suppose it is $B_J$. Then every $g_J^a Q$ is in $\Delta$. At the point, a nonaxis tangent has orbit of size six, impossible for the two tangents of a node. With an axis tangent the local branch must be preserved, by distinctness of the two tangents. A branch tangent to $x=0$ would be fixed pointwise, since the finite-order local action on that smooth branch has derivative one. This would make it the boundary curve itself.

Consequently $Q$ is smooth at the point, fixed as a curve by $g_J$, and tangent to $y=0$. Write its equation $y=f(x)$. Invariance gives $f(\zeta x)=f(x)$ and hence contact at least six with $y=0$. No nonidentity $g_K^a Q$ can be in $\Delta$, since it would have that same tangent and would have to coincide locally with $Q$. This is impossible by the pointwise fixed curve argument for $K$. Thus $B_K\cdot Q\le 2F\cdot Q$ and the choice of the large side is unique on this entire component. At every point of the chosen corner on $Q$, each $g_K^a\Delta$ for $1\le a\le5$ has intersection at least **seven** with $Q$, from the contact of order at least six and the other branch of the node.

Let $X_J$ sum the nonarrangement components satisfying (1) through the chosen corner with large side $J$. Define $X_K$ symmetrically. No component occurs in both. Let $n_J,n_K$ count the points of this corner on the two sums. Each sum has at most one branch at each such point. Their counts add to at least the last column in our table.

### Counting the optional nodes

We give the bounds on $X=X_J$, with $n=n_J$. Interchange the letters for $X_K$. For each nonidentity power of $g_K$ use $X$ missing from the translated divisor, in the sense that no component of $X$ occurs in it. Compute
$$
          X^2=\tfrac15\sum_{a=1}^5 X\cdot(g_K^a\Delta)
                                  - X\cdot(\Delta-X).                \tag{4}
$$
The subtraction counts ordinary mixed nodes, one branch in each part. At the active points this gives at least six per chosen point and at least one per other mixed node. Equivalently we may count five per chosen point plus one per active mixed node.

On an optional orbit of length six with $r$ mixed nodes, each of the $r$ sees at least two in the translated intersection for at least $r-1$ of the five powers. Its orbit therefore costs at most $r-2r(r-1)/5\le6/5$ after subtraction. If we want an extra unit of credit per mixed node for a specified subcollection of $\Delta-X$, subtract that credit too. The cost is at most $2r-2r(r-1)/5\le18/5$. If the specified subcollection is preserved by $g_K$, at each credited point the translated divisor contains that other branch for all five powers. For $s'$ credited points the cost is now at most
$$
           r+s'-\big(2r(r-1)+s'(6-r)\big)/5\le9/5 .
$$
Any optional orbit consisting entirely of nodes incurs no loss, even with an extra unit of credit. Fixed points are included in this rule.

Let $w$ bound the total size of the optional $g_K$ orbits that contain both nodes and nonnodes. One can always use $432$. If $K$ occurs in an optional corner one can use $216$. For $c$ credited mixed nodes anywhere we have
$$
        X^2\ge\max(6n-w/5,\ 5n+c-3w/5).                               \tag{5}
$$
For a $g_K$-invariant subcollection replace $3w/5$ by $3w/10$.

Apply the latter improvement with $c=X_J\cdot X_K$ in both directions, since each sum is fixed by its own generator. For each lower bound $N=216,180,144$ on $n_J+n_K$, the smaller count is at most 15 if the sum is exactly $N$. More generally the **larger count** must be at least $N-15$ even when the sum exceeds $N$. To see this, decrease the counts to total $N$. If the larger original count was less than $N-15$, both decreased counts would still be at least 16. For each $16\le m\le N/2$ and $0\le c\le2160$ the replay verifies
$$
 \begin{gathered}
        b(m,c)b(N-m,c)>c^2,\\
        b(j,c)=\max(6j-432/5,\ 5j+c-648/5).
 \end{gathered}
$$
Both lower bounds are positive. This contradicts the Hodge index theorem, since the two effective sums then have positive square and lie in the same positive cone. The bound 2,160 counts all possible mixed nodes.

From now on relabel the pair so $X=X_J$ is the larger side. Thus $n\ge201,165,129$ respectively. From the seven contacts and (1)–(3),
$$
                2F\cdot X\ge7n,\qquad B_J\cdot X\ge4F\cdot X .       \tag{6}
$$

## 3. How many curves of type J are absent?

Let $m$ count the curves over $J$ absent from $\Delta$. Always $m\ge4$. Otherwise three of the six groups on this side contain all the missing curves. Each of those three contributes at most $F\cdot X$ by (2), since $X$ has no arrangement components. The other 18 curves contribute at most 18 each since they are in the branch. This contradicts (6), as $F\cdot X\ge7\cdot129/2>18^2$.

Under the first alternative of the theorem we have **$m\ge8$**. In fact
$$
                B_J\cdot\Delta\ge B_J\cdot X-216\ge14n-216,
$$
since only the 36 curves of square $-6$ in $B_J$ can bring negative terms. Thus the common sum $S$ for a group is greater than 120. Every group contains an absent curve, as an included curve has intersection at most 12 and all intersections are nonnegative on this type.

On the 36 curves the three six-group partitions are rows, columns and sums $x+y$ in $(\mathbb Z/6)^2$, up to relabeling. To check this, the stabilizer of a component is generated by the inertia of its type and of the three neighbors by the [character calculation](cyclic-surface-asymmetric.md#the-groups-of-six-curves). For each neighbor the order-six character group common to the two stabilizer annihilators gives the partition. The replay enumerates the values of a generator for each of the three groups and checks the triples have the form $(x,y,\pm x\pm y)$.

Six absent curves would form a transversal. The sum of the row and column labels of a transversal is zero modulo six, while the sum of the third labels is three. If there are seven, each partition has just one group with two absent curves. Any absent curve alone in a group has intersection at least $S-60>S/2$. A double group cannot contain two such large entries. Consequently at least one entry belongs to the double group of all three partitions. Removing that entry gives the same impossible transversal. This proves the claim.

## 4. Components missing from translates

For this section translate by $g_J$, the inertia which preserves $X$. We use two reduced subdivisors of $\Delta$.

* $G$ consists of components missing from **at least one** of the five nonidentity translates.
* $D$ consists of components missing from **all five**.

Here $D$ denotes a subdivisor of the branch, unrelated to the double locus. We have $D\le G$, the complement $\Delta-G$ is invariant as a divisor, and $X$ is in that complement.

Write $a_G,a_D$ for the sums of local multiplicities at all active nodes of $G,D$ respectively. We claim
$$
               a_D\ge6m,\qquad a_G\ge6m\,h_J ,                       \tag{7}
$$
where $h_J$ is the number of active corners incident to $J$.

At any required point on an absent curve of type $J$, at least one local branch belongs to $G$. Indeed, if the full orbits of both components are present then the tangent pair must be invariant. Only the coordinate axes are possible and the tangent along the fixed curve would force that curve to be included. This proves the second inequality.

At a point of the chosen corner on an absent curve we can say more. If $X_K$ occurs, its component is missing from all five translates by Section 2. If $X_J$ occurs then that branch is fixed by $g_J$ and tangent to $K$. No nonidentity power can carry the other branch to either branch of the node. It cannot go to the tangent of $K$, and fixing its own tangent would force it to be the absent $J$ curve by the derivative-one argument. Thus the other component is in $D$. If neither sum occurs, the vertex curve must supply the contribution at $04$ or $35$. It must then be the $K$ curve, since $J$ is absent. This again leaves one fixed branch tangent to $K$ and gives the same conclusion. There are six points on each absent curve, proving (7).

### Two bounds using the optional orbits

Use $v$ as a bound on the total size of optional $g_J$ orbits with both nodes and nonnodes. We can take $v=216$ if $J$ occurs in one optional corner or under the second alternative of the theorem. Otherwise take $432$.

Divide the intersections $X\cdot G$ into two counts. Include in $c$ all active intersections and all optional intersections whose whole $g_J$ orbit consists of intersections of $X$ and $G$. Call the remaining count $y$. Write $t,u$ for the corresponding counts for $X\cdot D$, using the same division of points. Then
$$
     X\cdot G=c+y,\qquad X\cdot D=t+u,\qquad
     0\le t\le c,\quad 0\le u\le y,\quad c+y\le2160,\quad y\le5v/6.
$$
Indeed if one point of an orbit is in $X\cap G$, then $X$ is smooth there and on the entire orbit. The complementary divisor $\Delta-G$ is invariant and consists locally only of $X$ at each of those points. Therefore the nodes on this orbit are exactly the intersections of $X$ with $G$.

We have
$$
             G^2\ge\max(a_G,c).                                      \tag{8}
$$
For each component $Q$ of $G$ choose a power $g$ for which $Q$ is missing from $g\Delta$. Then $G\cdot Q=(gG)\cdot Q$, and there are no common components on the right. At each active point on $Q$, the multiplicities of $G$ and $gG$ agree since the node set is full and $\Delta-G$ invariant. The local intersection with $gG$ is at least the multiplicity of $Q$. At each optional intersection counted in $c$ on $Q$, the translate $gG$ also meets $Q$. Sum these estimates on all components.

Using all five powers gives the stronger estimate on $D$ below.
$$
 \begin{aligned}
        D^2 &\ge\max(a_D,t)\\
            &\quad+\max\left(-v/5+6y/25+14u/25,\ 8u/5-2v/3\right).
 \end{aligned}                                                       \tag{9}
$$
To prove this, use (4) with $D$ in place of $X$ and $g_J$ in place of $g_K$. On an active or full node orbit the translated intersection pays at least twice the multiplicity of $D$ at each node before subtracting $D\cdot(\Delta-D)$. This leaves at least the multiplicity. In particular these orbits pay for $\max(a_D,t)$.

An optional orbit with both nodes and nonnodes and no $X\cap G$ costs at most $6/5$ by the first count in Section 2. On such an orbit with $r$ intersections of $X$ and $G$, let $d$ of these belong to $X\cap D$. Here $1\le r\le5$. The translated divisors all contain $X$, which pays the subtraction at each of the $d$ points. There is an additional contact at each for at least $r-1$ powers. There are no further nodes on that orbit. For $0\le d\le r\le5$ the elementary bounds are
$$
          d(r-1)/5\ \ge\
          \max\left(-6/5+6r/25+14d/25,\ 8d/5-4\right).
$$
The right side for $r=d=0$ equals the preceding lower bound $-6/5$ for an orbit with no $X\cap G$. Sum each estimate separately over at most $v/6$ orbits. This proves (9).

## 5. The two Hodge index comparisons

Use the following rows of lower bounds $n_0,a,b$ on $n,a_D,a_G$ and upper bounds $v,w$ on the optional orbit sizes. The order of the cases matters.

| Case | $n_0$ | $a$ | $b$ | $v$ | $w$ |
|---|---:|---:|---:|---:|---:|
| Can take $v=216$ | 129 | 24 | 24 | 216 | 432 |
| Otherwise, one of $02,05,13,34$ | 201 | 48 | 48 | 432 | 432 |
| Otherwise, $04$ or $35$ | 129 | 48 | 144 | 432 | 216 |

The first row only needs $m\ge4$. In the remaining rows the theorem's first alternative applies and $m\ge8$. In the last row the dominant side $J$ must be the line, since the vertex occurs in an optional corner. This gives $h_J=3$ and $K$ occurs in an optional corner, so $w=216$ suffices.

Set
$$
 \begin{aligned}
       x&=\max(6n_0-w/5,\ 5n_0+c-3w/5),\\
       z&=\max(a,t)+\max(-v/5+6y/25+14u/25,\ 8u/5-2v/3).
 \end{aligned}
$$
By (5), (8) and (9) we have $X^2\ge x>0$, $G^2\ge\max(b,c)$ and $D^2\ge z$. The credit in (5) now uses the general cost for an arbitrary subcollection. No invariance of $G$ under $g_K$ is assumed. Orthogonal projection onto the positive class $X$ requires
$$
             (c+y)^2\ge x\max(b,c),\qquad (t+u)^2\ge xz .             \tag{10}
$$
For the second inequality the case $z\le0$ is automatic.

The [integer replay](cyclic_surface_inertia.py) enumerates $c,y$ in the stated ranges satisfying the first inequality. For each pair, minimize $xz-(t+u)^2$ for $0\le t\le c,\ 0\le u\le y$ in integers. Split at $t=a$ and $u=(35v+18y)/78$, the two changes of affine formula. On each rectangle the expression is concave, so only integer endpoints are needed, rounding both ways at the second split. Up to $\min(a,c)$ the minimum in $t$ is at that upper endpoint. In table order the minima of **250 times** the difference are
$$
                         887400,\qquad 1036224,\qquad 344808.
$$
All are positive, contradicting the second inequality. This proves both alternatives of the theorem.

## 6. When the pole pencil is different

The following estimates also apply without (2). First let the numerical class of $\Delta$ be invariant under both inertias at **any** active corner. If a contributing nonarrangement component $Q$ goes through it, some translate under these two inertias must be absent from $\Delta$. Otherwise the local branches of its orbit would have to be among the two branches at the node. The only possible tangents are the axes, and each axis is pointwise fixed by one of the generators. The derivative-one argument would make $Q$ an arrangement component.

Take $g$ in this subgroup with $Q$ missing from $g\Delta$. At all active nodes $g\Delta$ still has multiplicity two. Write $N(Q)$ for the sum of multiplicities of $Q$ at those nodes. We obtain
$$
               F\cdot Q \ge N(Q)+(F-L_0)\cdot Q,\qquad
               (F-L_0)\cdot Q\ge0 .                                 \tag{11}
$$
Indeed $\Delta\cdot Q=(g\Delta)\cdot Q\ge2N(Q)$. This estimate counts all active nodes on $Q$, even away from the corner that forced a missing translate.

For example, suppose $L_0$ is an invariant class plus arbitrary coefficients on the 36 curves of a single type. All inertias at corners incident to that type preserve the class. Let $Z$ be the sum of the contributing nonarrangement components as in the [asymmetric calculation](cyclic-surface-asymmetric.md#1-where-a-branch-derivative-is-required). Adding (11) once per component concerned gives the following lower bounds, for every pole pencil.

| Type | $A$ | $B$ | $C$ | $D$ | $AC$ | $AD$ | $BC$ | $BD$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $F\cdot Z$ | 432 | 432 | 144 | 180 | 432 | 612 | 576 | 432 |

If $Z$ is irreducible on the protected line, any one of these eight hypotheses gives **$F\cdot Z\ge2916$**. Indeed $N(Z)\ge1620+w_0$ where $w_0$ counts the six selected cuts' nodes with both branches on $Z$, and the [zero count](cyclic-surface-asymmetric.md#a-zero-count-on-the-protected-line) gives $(F-L_0)\cdot Z\ge1296-w_0$.

### A single contributing curve, allowing other components

Suppose $Z$ is irreducible, $b=0$ and the intersection sums in the first alternative of the theorem are equal for **all** types. Call a type $J$ usable here if it occurs in an active pair $J,K$ and both generators preserve the numerical class of $\Delta$. Include the active pairs $AD,BC$ and $AC,BD$ for this purpose. We claim that
$$
                        B_J\cdot Z<2F\cdot Z                         \tag{13}
$$
for every usable type, even when $J+K$ is different from the pole pencil.

Indeed $\Delta\cdot Z<2F\cdot Z$ by the positive degree of $F-L_0$ on $Z$. If (13) fails then (3) alone forces all six $g_J$ translates of $Z$ into $\Delta$. At the chosen corner every point requiring an outside contribution lies on $Z$. The tangent argument of Section 2 applies at each, so $Z$ is $g_J$-invariant and missing from every nonidentity $g_K$ translate of the branch. Use $X=Z$ in (4) and (5), with $n$ at least 216 on the six selected cuts or at least 180 and 144 on the two others, respectively. There is no need to split the contributions between two sums.

Here we replace (6) by $B_J\cdot X\ge2F\cdot X\ge\Delta\cdot X\ge7n$. This still gives $B_J\cdot\Delta\ge7\cdot144-216>6\cdot120$. The grid argument therefore forces $m\ge8$ directly, without using the pencil equality for $m\ge4$. The proof of (7) applies since $X$ is present at every point needing a nonarrangement contribution. Equations (8)–(10) now give the same contradiction. For $45$ and $12$ use the row for the 216-point cuts if $v$ cannot be reduced to 216. This proves (13).

If two or three usable plane types sum to the pole pencil or the pencil plus a boundary type, (13) is impossible. Their intersections with $Z$ sum to at least $6F\cdot Z$. For an invariant summand plus an arbitrary vector of zero group sums at **one** type, this excludes the following 22 choices. The replay enumerates the usable types from the chosen type and its three neighbors.

| Type carrying the coefficients | Excluded pole pencils for irreducible $Z$ |
|---|---|
| $A$ | $P_A,P_C,P_D$ |
| $B$ | $P_B,P_C,P_D$ |
| $C$ | $P_B$ |
| $D$ | $P_A$ |
| $AC$ | $P_B,P_C,P_D$ |
| $AD$ or $BC$ individually | All four |
| $BD$ | $P_A,P_C,P_D$ |
| $AB$ or $CD$ individually | None from this test |

## 7. Irreducible branch on the protected line

Here assume $\Delta$ **itself** is irreducible and $b=0$. It is necessarily nonarrangement and $Z=\Delta$. The [rank and degree test](cyclic-surface-asymmetric.md#how-much-of-rank-23-must-come-from-z) gives $(F-L_0)\cdot\Delta\ge44$, as no vertex curve belongs to $\Delta$. Write $d=F\cdot\Delta$. Thus $\Delta^2\le 2d-88$.

For a type $R$ occurring at an active corner, use the notation
$$
  N_R=\#\{\text{active centers on }B_R\},\quad
  b_R=B_R\cdot\Delta,\quad
  A_R=\Delta\cdot g_R^2\Delta-\Delta^2,\quad c_R=7000-2N_R .
$$
Here $g_R^2$ has order three. We no longer require any numerical invariance. The branch cannot be preserved as a divisor by $g_R^2$. At an active node on $B_R$ it would have to preserve both tangents, and then the branch tangent to the fixed curve would itself be fixed pointwise. Thus the two irreducible divisors in the intersection are distinct.

At an active point on $B_R$ their intersection is at least the local intersection of $\Delta$ with $B_R$ **plus two**. If neither branch is tangent to $B_R$ this is just the lower bound four from the two multiplicities. If one is tangent, its intersection with its translate is at least its contact order with $B_R$, by the same local equation argument as in (3). The three remaining pairs of branches contribute at least one each. Elsewhere on $B_R$ use (3)'s local estimate alone, and at active points off $B_R$ count four. Consequently
$$
 \begin{aligned}
      \Delta\cdot g_R^2\Delta &\ge b_R+4\cdot1728-2N_R,\\
      A_R &\ge b_R+c_R-2d,\qquad b_R\ge 2N_R .
 \end{aligned}                                                       \tag{12}
$$
In particular invariance of the numerical class under **one** of these order-three elements forces $d\ge3500$.

### Pair and triple inequalities

For a set $I$ of active types put $A_I=\sum_{R\in I}A_R$. The following are independent necessary inequalities.

* Take any edge $ij$ among $AC,AD,BC,BD$ and use $I=\{i,ij\}$ with pole pencil $P_j$, or exchange $i,j$. The sum of the two plane classes is $P_j$. Thus (12) gives $A_I\ge2d+\sum_{R\in I}c_R\ge11840$. This also works at the two optional corners, since each of their **types** occurs at an active corner.
* For the same edges use $I=\{i,j,ij\}$ with **any** pole pencil $P_p$. The sum is $H=P_p+E_p$, giving $A_I\ge b_p+\sum_{R\in I}c_R$.
* For any vertex $i$, take $I$ to consist of $i$ and the two edges in the list through $i$. Use the pole pencil $P_i$. The sum of the three classes is $P_i$ plus the remaining edge $CD$ for $i=A,B$ or $AB$ for $i=C,D$. This gives $A_I\ge\sum_{R\in I}c_R$.

For each triple the bound is at least 17,976. Here each equality among plane classes gives an equality on $W$ by taking a sixth of the pullback. In particular $P_p$ contributes $6d$.

### Subspaces and perturbations

Inside the 280-dimensional span the common fixed subspace of the indicated order-three elements has dimension **96** for each pair and **64** for each triple. In every case it is excluded, since all the corresponding $A_R$ would be zero. More generally let the root class be a class fixed by the indicated elements plus $\sum a_Q Q$ over the 360 arrangement curves. The same exclusion holds when the coefficient ranges within each type are at most **$6/5$ for a pair** or **$13/10$ for a triple**.

Here is the norm calculation. The fixed part contributes zero to $A_I$, including its cross terms by invariance of the intersection form. Center the coefficients by type, which also changes only the invariant part. On a character $\chi$ let $m_I(\chi)$ count the elements $g_R^2$, $R\in I$, on which $\chi$ is nontrivial. Since a nontrivial cube root has real part $-1/2$, the multiplier on the negative intersection form for $A_I$ is $3m_I(\chi)/2$. Use conjugate characters together. In coefficient space the negative intersection form has eigenvalue six on the 20 residual dimensions per type and operator norm twelve on each pair of group spaces at a corner, by the [intersection matrix](cyclic-surface-asymmetric.md#dimension-of-the-span-of-all-arrangement-components).

For each type $T$ take the maximum $M_T$ of $m_I$ on its residual characters and $2m_I$ on the three incident sets of corner characters. The [replay](cyclic_surface_inertia.py) computes these using the six slots modulo six. A character is trivial on $g_R^2$ exactly when its pairing with the generator is zero modulo three. The sum $\sum_T M_T$ is 24 for each of the eight pairs and 32 for each of the eight triples. Counting the characters with $m_I=0$ once in numerical space, with five invariant dimensions, gives the stated dimensions.

For range at most $r$ the squared Euclidean norm of the centered vector at each type is at most $36r^2/4=9r^2$. The orthogonal coefficient decomposition and $\Delta\sim2L_0$ now give
$$
                 A_I\le4\cdot\tfrac32\cdot 6\cdot9 r^2\sum_T M_T .
$$
For pairs $7776(6/5)^2<11840$, and for triples $10368(13/10)^2<17976$. The estimates concern a representation of the numerical class. The individual arrangement curves need not actually occur in the branch.

### The 40 single-type choices

Take $L_0$ numerically invariant plus arbitrary coefficients at one type, **without** a zero-sum condition. The table gives the results for an irreducible branch. An integer is a necessary lower bound on $d$, with no assertion of existence.

| Type | $P_A$ | $P_B$ | $P_C$ | $P_D$ |
|---|---:|---:|---:|---:|
| $A$ | Excluded | 12488 | Excluded | Excluded |
| $B$ | 12488 | Excluded | Excluded | Excluded |
| $C$ | Excluded | Excluded | Excluded | 12704 |
| $D$ | Excluded | Excluded | 12704 | Excluded |
| $AC,AD,BC,BD$ individually | Excluded | Excluded | Excluded | Excluded |
| $AB,CD$ individually | 3500 | 3500 | 3500 | 3500 |

For a line in the four-edge list, the two endpoint inertias and its own inertia fix its individual curves. Apply the edge triple. For a vertex use the vertex triple and the two pairs through it. For $AB,CD$ use (12) at either endpoint.

For the remaining vertex case let $i'$ be its partner in $AB$ or $CD$, and $j,k$ the other two vertices. With pole pencil $P_{i'}$, the plane identity
$$
                  2E_i+L_{ij}+L_{ik}=P_{i'}+E_{i'}+L_{jk}
$$
gives $2b_i+b_{ij}+b_{ik}\ge6d+2N_{i'}$. The three active types on the left have $A_R=0$. Hence $d\ge c_i+(c_{ij}+c_{ik})/2+N_{i'}$, as recorded. In these four cases even the divisor itself must be preserved by the **full** inertia at the inactive edge $ii'$. Otherwise (3) gives $b_{ii'}\le\Delta^2\le2d-88$ by numerical invariance under its generator. Together with (12) at $i$ this contradicts $b_i+b_{ii'}=6d$.

## 8. Scope and replay

The argument of Sections 1–5 is local to one active corner whose two types sum to the prescribed pencil. In particular the two 20-dimensional summands must correspond to **the same row**. It does not exclude all sums of the 200 directions, arbitrary numerical classes, arbitrary ramification, or higher orders of the arithmetic arc. With empty double locus one may choose any of the four pencils, giving all eight types incident to the active corners individually. Sections 6 and 7 give additional tests without the pencil equality. The 28 single-type exclusions in Section 7 assume irreducibility of the branch. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) is still open.

After the [asymmetric checks](cyclic-surface-asymmetric.md#7-scope-and-replay), run from the repository root with assertions enabled

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_inertia.py
~~~

The script checks the stabilizers, grid coordinates, dimensions, active pairs, orbit costs, integer inequalities, and all 40 single-type choices in Section 7. The geometric deduction is a written argument for review and has not been formalized in Lean.
