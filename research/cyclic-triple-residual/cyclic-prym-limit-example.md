# A connected singular model attaining both ranks

**Result for review.** There is a connected projective simple normal crossings threefold $Y$ with a map to the Fermat fourfold $X_0$ having the following properties in the notation of the [two rank tests](cyclic-prym-limit-rank.md).

* The ordinary restriction $R_0$ is injective on the primitive sum of types $(3,1),(2,2),(1,3)$.
* The image dual to the pairing $P_0$, projected to primitive cohomology, is exactly the invariant space of the diagonal group $K$ of order six. It contains the entire protected pair and excludes the entire volume sector, including the middle layer.
* Nevertheless this map does not lift even to first order over the pencil. In fact it cannot be a central map of a flat family over **any** ramified base change of the pencil.

This gives a test case for the [singular lifting criterion](cyclic-prym-lci.md). The construction adapts the [Fermat polygons](cyclic-surface-polygons.md) to abstract maps, allowing repeated sheets and working with the cohomology of the whole threefold. The obstruction below uses deformations of the threefold itself. We make no assumption that its fibration or any of the polygons persists. Prepared with OpenAI Codex assistance.

## Ranks before gluing

Write $Z=(u,v,T,x,y,w)$. Take a split $I,J$ of the coordinates of sizes $3+3$ or $2+4$. Let $C_I,C_J$ be the Fermat sextics in the corresponding coordinate spaces, allowing six points in size two, and $B=C_I\times C_J$. Use the bundle of lines
$$
            Q=\mathbb P_B\big(\mathcal O(-1,0)\oplus\mathcal O(0,-1)\big),
                   \qquad p\colon Q\to B .
$$
The map $f$ takes a point on the ruling over $(a,b)$ to $(s a,r b)$ in $X_0$. For size two there are six components, mapping to the cones cut by $Z_i=\eta Z_j$, $\eta^6=-1$, for the pair $I=\{i,j\}$. Use all of them. Write $A_f=f_*p^*$ on $H^2(B)$.

For a box monomial $m$ of degree $6,12,18$ use the full diagonal character $c=m+\mathbf 1$ modulo six. Then the corresponding one-dimensional line belongs to the image of $A_f$ exactly when
$$
                           \sum_{i\in I}c_i=0\pmod6.                 \tag{1}
$$
Indeed a block scalar acts trivially on $B$, proving necessity. For sufficiency each factor has the corresponding character in middle cohomology by the Fermat box description, using the character functions on the six points in size two. Apply the [join self-intersection calculation](cyclic-surface-grids.md#1-curves-and-normalization). Blowing up the two disjoint endpoint loci in $X_0$ embeds $Q$ as the strict transform of the block sextic. Its normal has degree $6-6-6=-6$ on a ruling, and the extra cohomology of the blowup has no character with all entries nonzero. Thus $p_*f^*A_f=-6$ in this character. Classes in $H^2(Q)$ beyond $p^*H^2(B)$ are generated componentwise by the relative hyperplane class. They give no primitive contribution because they are invariant under rotation of each variable of the larger block. This also applies to the two base hyperplane classes.

The [enumeration](cyclic_prym_limits.py) gives these counts for the protected pair. The last column uses both types of split.

| Numerator degree | Ten splits of size $3+3$ | Fifteen splits of size $2+4$ | Union |
|---:|---:|---:|---:|
| 6 | 51 | 54 | 67 |
| 12 | 184 | 226 | 238 |
| 18 | 51 | 54 | 67 |

In particular **no limit supported just on the ten joins of size $3+3$ can work**, even allowing covers or multiplicities, for a family with nearby protected detection. This follows from ordinary restriction in the two rank tests. For example, the 16 missing degree-six labels have exponent pattern $(4,1,1,0,0,0)$. The cones alone also fail. Together the two lists cover every primitive box line in these three degrees. The top and bottom Hodge lines always pull back to zero on smooth threefolds.

## Two simultaneous partial rotations

Let $g$ generate $K$ with weights $(2,0,0,3,3,1)$ modulo six. Factor it as $g_Ig_J$ by keeping its weights on the indicated block and setting the others to zero. For each split, take 24 copies of $Q$ with maps in the following cyclic order, concatenating the rows for $l=0,\ldots,5$.
$$
                     g^lf,\qquad g^lf,\qquad g^lf,\qquad g^lg_I f .   \tag{2}
$$
Glue the first copy to the second along the sections $s=0$, the second to the third along $r=0$, the third to the fourth along $s=0$, and the fourth to the next first along $r=0$, always by the identity on $B$. The maps agree because the change by $g_I$ occurs where its block vanishes, and the change by $g_J$ occurs where the other block vanishes. The last row closes up because $g^6=1$.

Each connected part is a projective simple normal crossings variety. The two sections on each component are disjoint. One can construct the gluing by the closed pushout with functions equal on the two copies of each section. Locally this is the ordinary double crossing over the smooth section. An ample bundle on $Q$ taken identically on the copies descends, and ampleness can be checked on the finite surjective normalization. Alternatively use high powers, prescribing common restrictions to the disjoint sections and independent sections vanishing there on each component, to give a projective embedding. The maps to $B$ agree.

Classes from $B$ therefore have total Gysin
$$
                   \sum_{l=0}^5 g_*^l(3+g_{I*})A_f .               \tag{3}
$$
Conversely the restrictions of a class on the union to its components have equal base classes modulo the hyperplane classes of the two factors. This follows by restricting to each common section in turn and using the projective bundle formula. The possible differences contribute no primitive part as above. Thus (3) gives exactly the primitive projection of the paired image, after projecting its output. The coefficient $3+g_{I*}$ is invertible on every character, since all the eigenvalues of $g_{I*}$ have modulus one. The remaining sum is six times the projector to $K$-invariants. Using all the connected components of $B$ in size two is important for (1) and (3).

Taken over the splits, these images give the claimed equality. In the three primitive degrees the invariant dimensions are $80,304,80$. Indeed invariance means $(m_u-m_w)\equiv0\bmod3$ and $m_x+m_y+m_w$ odd. Requiring also $c_T\ne0\bmod3$ cuts out the protected pair. The $K$-character of the volume is nontrivial. There are no invariant top or bottom Hodge lines.

## Connecting the construction

One can keep (3) unchanged on primitive cohomology while making a single connected projective source. Choose the size-three split $(u,v,T)\mid(x,y,w)$ as the central piece. For every other connected piece choose a point of its first copy and a point of the first copy of the central piece with the same image, away from the two sections. Use distinct points. Such choices have positive dimension. For two different size-three splits it suffices to set the sixth powers of the two exchanged variables equal and balance the two triples. For a cone take the required pair of coordinates with cancelling sixth powers and balance the other coordinates on both sides. If the pair is in a single triple the third coordinate there is zero, and both triples can still be nonzero.

Blow up the chosen points and identify each corresponding pair of exceptional planes by a projective isomorphism. The maps agree since each plane is contracted to the chosen image. This adds disjoint ordinary double surfaces. To see projectivity, take sufficiently high powers of the previous ample bundles and subtract each exceptional divisor once on its component. The resulting bundles are ample and match on the old sections as well as on the new planes, where both restrict to $\mathcal O(1)$. The old base classes still give independent global tests. Their restrictions to the new planes vanish, so they extend by zero to the other pieces by Mayer–Vietoris. The extra exceptional classes in degree two push to zero. This proves the equality for the connected source. Ordinary restriction is detected on its smooth components by proper descent, hence gives the unglued ranks.

## Why the map still fails to move

Here is a useful general obstruction for a simple normal crossings source with disjoint double surfaces. Let $Q'$ be a component. If on every double surface $D$ touching $Q'$ one has
$$
             H^0(D,N_{D/Q'}\otimes N_{D/Q''})=0,                  \tag{4}
$$
where $Q''$ is the other component, then in any formal deformation the crossings near $Q'$ stay locally trivial, and $Q'$ itself deforms as a component to all orders.

Indeed in a chart $ab=0$, after local triviality through the previous order, the new term modulo coordinate changes is a function on $a=b=0$ times the new parameter power. The functions transform as a section of the normal product. This follows by changing the two local equations by units, or from the hypersurface presentation of the first cotangent cohomology sheaf. To see independence from previous choices, automorphisms of the truncated product reducing to the identity preserve the two branches and lift to automorphisms one order further. In coordinates, the images of $a,b$ are respectively multiples of $a,b$ by units, as follows by restricting their product to each branch and using that the corresponding coordinate is a nonzerodivisor there. Lift these units and the other coordinate functions. Thus (4) permits local trivializations extending the previous ones. Their transitions preserve the branches and induce the stated deformation of $Q'$. The argument works equally on a ramified disk with its own uniformizer.

For the size-three components in (2) the two normal products are $\mathcal O(-2,2)$ and $\mathcal O(2,-2)$ on a product of two plane sextic curves. Neither has sections. Blowing up the points away from these double surfaces leaves them unchanged, and the new normal products are $\mathcal O_{\mathbb P^2}(-2)$. Thus any first-order deformation of the map also lifts the central component with split $(u,v,T)\mid(x,y,w)$. This contradicts the [two fifth-power conditions on a ruling](cyclic-prym-maps.md#two-checks-on-the-scope) for $S$.

Even after ramification each general ruling of this component deforms to all orders. Its normal bundle on the component is $\mathcal O_{\mathbb P^1}^{\oplus2}$ since it misses the point blowups, so the embedded obstruction group on that ruling vanishes. The map of the lifted ruling to projective space gives a line over every truncated base. Indeed the pullback of $\mathcal O(1)$ has two generating sections lifting a basis on the central line and zero first cohomology, and the six coordinate sections generate its free space of sections by reduction. The resulting linear line lies in the moving sextic since the degree-six binary monomials remain independent sections by reduction and flatness.

Each such central line must therefore be in the closure of the line scheme over the generic point of the pencil, by the formal points on the relative Grassmannian. The generic line scheme has dimension one by the [fixed-member bound](cyclic-line-dimension.md). Its closure over a curve has special fiber of dimension at most one, since each component dominates the curve. The general rulings here form a surface of distinct lines. This contradiction rules out even ramified motion. A different gluing needs genuine deformations at some of the double surfaces, or a different source of the classes.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_limits.py
~~~

The replay uses only the standard library. It enumerates the box characters, checks the action and evaluates every active multiplier in (2) in the sixth cyclotomic ring. The counts and nonvanishing checks are exact. The geometric conclusions use the indicated arguments, not a computation of deformations.
