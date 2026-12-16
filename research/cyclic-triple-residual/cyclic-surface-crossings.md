# Joining lines from two different Fermat partitions

**Result for review.** On the [arithmetic plane](cyclic-two-parameter-simplicity.md), the [specialization test](cyclic-surface-test.md#5-degenerating-the-surface) excludes another kind of connected limit. At Fermat take a torus point admitting two crossing partitions into Fermat blocks. The resulting two rulings supply twelve lines. Allow arbitrary nonnegative multiplicities on them, including zeros. These cycles can see each of the 186 protected character labels separately while killing the 67 even first-layer labels. Yet they satisfy a four-label inequality incompatible with a common positive normalized total. A second inequality works even if some parameter components carry diagonal four-line grids instead. All claims concern the degeneration test, with no solution of the [fixed instance](../../data/cyclic-triple-residual/instance.rec).

## 1. The two rulings

Use the coordinate order, blocks, monomial characters $c=h+\mathbf1$ and normalized pairings $d_h$ of the [polygon calculation](cyclic-surface-polygons.md#1-scope-and-trace-formula). Take distinct splits $I|I^c$ and $K|K^c$ among the 25 of sizes $2+4$ or $3+3$. Require all four intersections to be nonempty and write them in a square
$$
\begin{pmatrix} A & B \\ C & D\end{pmatrix}
=\begin{pmatrix} I\cap K & I\cap K^c\\ I^c\cap K & I^c\cap K^c\end{pmatrix}.
$$
Here $A,B,C,D$ denote blocks only. Write $F_L=\sum_{i\in L} Z_i^6$. A point $z$ with all coordinates nonzero and
$F_I=F_{I^c}=F_K=F_{K^c}=0$ has block values $(a,-a,-a,a)$ for $A,B,C,D$, with $a\ne0$ since at least one cell is a singleton. These points form surfaces. Indeed starting from general projective endpoints for the $I$ split, the ratio of the two scales has sixth power specified by $F_K=0$, with both terms nonzero. The same argument applies starting from $K$. On any surface component both projections to the corresponding join parameters are generically finite onto a component, since each has finite fibers on this open set.

In the span of the four block vectors take the smooth quadric
$$
   (\lambda\mu z_A,\ \lambda\nu z_B,\ \eta\mu z_C,\ \eta\nu z_D),
       \qquad [\lambda:\eta],[\mu:\nu]\in\mathbb P^1 .
$$
The Fermat equation restricts to $a(\lambda^6-\eta^6)(\mu^6-\nu^6)$. The six lines with $\mu/\nu=\zeta^j$ are $I$ joins translated by scaling the $K$ block. Those with $\lambda/\eta=\zeta^j$ are $K$ joins translated by scaling $I$. Lines from opposite sides meet at torus points. Any subset using both sides is connected. Starting at a torus intersection, further switches between these same two splits at torus points give only these lines, since the join for a specified split through such a point is unique.

Work on a smooth projective model of the parameter surface, resolving the maps to block directions and to the line spaces. As usual finite covers and choices of labels are harmless, and a map of smaller image contributes zero to the pairings. The **sum of the twelve cylinders is zero on primitive cohomology**. Indeed the quadric family is a family in $\mathbb P^5$ built from the four projective block directions. Its intersection with Fermat stays proper everywhere after resolution, since a singleton block gives a nonzero coefficient. The intersection is a relative Cartier divisor flat over the base, with the twelve lines as generic cycle. Its class is the restriction of the quadric correspondence from the ambient space. The induced map on $H^4(X_0)$ factors through the ambient Gysin map, which kills primitive classes. This proves the identity globally, including for middle-layer inputs.

## 2. Seven possible pairs of frequencies

Let $r_L=\sum_{i\in L}c_i\bmod6$ and $k_L=\min(r_L,6-r_L)$ using representatives in $0,\ldots,5$. Put multiplicity lists $u_j,v_j$ on the $I,K$ rulings respectively. Set $U(r)=\sum_j u_j\zeta^{jr}$ and similarly $V(r)$ for $v$. Each individual ruling has the normalization from the [join self-intersection](cyclic-surface-grids.md#1-curves-and-normalization), times the degree of the parameter map. These two constants agree. In fact for a character active on both sides the six translates on each side all have identical cylinders on that character, so the two initial cylinders are opposite by the preceding identity. Such a character exists by assigning positive entries summing to three on each of the four cells, possible since their sizes are at most three. Both initial cylinders on this character are nonzero by dominance.

It follows that $d_h$ divided by one common positive factor has the following values.

| $(k_I,k_K)$ | Value |
|---|---|
| $(0,0)$ | $\lvert U(0)-V(0)\rvert^2$ |
| $(0,k)$ with $k=1,2,3$ | $\lvert U(k)\rvert^2$ |
| $(k,0)$ with $k=1,2,3$ | $\lvert V(k)\rvert^2$ |
| Both nonzero | $0$ |

Real multiplicities justify identifying opposite frequencies. Each of the seven entries that occurs for an even first-layer label is forced to zero. On the remaining entries the argument below even allows independent nonnegative values.

These possibilities are sharp for testing one label at a time with effective cycles. For $(0,0)$ use different positive constant lists. To isolate $(0,k)$ use $v_j=3$ and
$$
                         u_j=3+\zeta^{jk}+\zeta^{-jk}.
$$
These are positive integers with total 18 on each side. Only the frequency pair $k,-k$ survives, by summing geometric series. Exchange the lists for $(k,0)$. The replay checks that the available entries together hit every one of the 186 labels. These are statements about cycles with multiplicities, without asserting the existence of flat smoothings of them.

## 3. Obstructions to the common scalar

For all 195 unordered crossing pairs, remove the entries killed by the 67 even first-layer tests. Only 50 pairs have any remaining entry on the protected sector. The 146 remaining entries have 132 distinct indicator vectors on its 186 labels. The [replay](cyclic_surface_crossings.py) tests the following inequalities on every such vector. They therefore hold for all the multiplicities above, with normalization as in Section 2.
$$
\begin{aligned}
 d_{113331} &\ge d_{113001}+d_{113034}+d_{113304},\\
 d_{113331}+d_{403221} &\ge d_{023223}+d_{043443}+d_{113421}.
\end{aligned}
$$
All displayed labels belong to $V$. The second inequality also holds on every [diagonal grid](cyclic-surface-grids.md#2-exact-search-at-fermat) passing the even tests. Of the 8,605 grid patterns, 700 pass vanishing when zero protected first-layer trace is allowed. In units of the single-join normalization the left minus the right is zero for 668 of them, four for four, and sixteen for 28.

The second inequality contradicts equal strictly positive totals, even after summing over a mixture of these types on **different** central parameter components. It allows arbitrary ramification. The inequality need not hold for sums of unrelated configurations on the same component, where cross terms enter. It does include all cross terms among the twelve lines on the specified quadric.

For reduced curves using both rulings and no other structure, choosing $p$ lines and $q$ lines gives degree $p+q$ and arithmetic genus $(p-1)(q-1)$. Hence at the Hilbert polynomial of a nodal polygon the only such possibility is $p=q=2$. Together with the [polygon obstruction](cyclic-surface-polygons.md#6-exhausting-lengths), this excludes a degeneration entirely to the two reduced classes, allowing different choices on different components. Cases with zero contribution to all tested pairings may be added. The [star calculation](cyclic-surface-stars.md) treats switches among many partitions through one central line. More general graphs and arbitrary endpoint maps remain outside these claims.

Run the [polygon replays](cyclic-surface-polygons.md#replay), then run the following from the repository root with assertions enabled.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_crossings.py
~~~
