# Lines meeting a common Fermat line on the coordinate torus

**Result for review.** On the [arithmetic plane](cyclic-two-parameter-simplicity.md) the [specialization test](cyclic-surface-test.md#5-degenerating-the-surface) excludes the following class, even with arbitrary ramification. At Fermat start with one central join of split $I$. Take any collection of joins of **any crossing splits** through points of this line with all coordinates nonzero. Allow arbitrary multiplicities on the lines, also on the center. We call this a star. The different crossing splits need not be fixed across the parameter components. A component can even carry a [diagonal four-line grid](cyclic-surface-grids.md#2-exact-search-at-fermat) instead. We require the stated form of the general cycle on each contributing surface component. We do not require a reduced Hilbert limit for this test.

For every such component killing the 67 even first-layer labels,
$$
 d_{113331}+d_{430221}+d_{443001}
 \ \ge\
 d_{023223}+d_{113421}+d_{410001}+d_{443331}.                       \tag{1}
$$
The seven labels are in $V$, with $410001$ in the first layer, $443331$ in the last and the other five in the middle. Here $d_h$ is the [normalized pairing](cyclic-surface-polygons.md#1-scope-and-trace-formula) on the full Fermat character of the monomial $h$. Summing (1) with positive central multiplicities contradicts equal positive totals. No claim is made about existence of a certificate on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec).

## 1. Parameter space and the zero frequency

Use the [two-ruling calculation](cyclic-surface-crossings.md#1-the-two-rulings). Write $J=I^c$, with $|I|=2$ or $3$. Order all the lines after a finite cover. The central line has endpoints $a,b$ on a component $M$ of $E_I\times E_J$. Work first over a general point of $M$. For each crossing split $K$ the six torus intersections with the locus admitting a $K$ join are transitively permuted by scaling $I$ by sixth roots. They are given by the six values of $\lambda$ in
$$
              \lambda^6=-F_{K\cap J}(b)/F_{K\cap I}(a)               \tag{2}
$$
at the point $(\lambda a,b)$, in chosen rational representatives. Both sums are nonzero generically. Two splits differing by complementation give the same lines. In fact there is a singleton among the four cells, so a torus intersection never has both sums zero. If the map to $M$ has smaller image then all these choices are still finite and all its pairings integrate to zero. We assume dominance from now on.

We may therefore compute on a smooth projective model of the field obtained by adjoining the needed sixth roots, one choice for each split. The parameter surface maps generically finitely to this model after further finite cover, and the degree scales every pairing equally. Resolve the rational maps to the projective join spaces. All relations of cycles used here hold already on the dense open and give the stated cylinder identities by the join correspondences. When using finite group actions one may resolve the graph of all the maps and their translates equivariantly. Equivalently compute pairings after pullback to a common resolution of the finitely many graphs.

Fix an input character $c=h+\mathbf1$ modulo six and put $r_L=\sum_{j\in L} c_j\bmod6$ for a block $L$. A line of split $K$ is active when $r_K=0$. Use one normalization for the whole star, dividing by the positive single-join factor including the degree to $M$. This same factor applies to each active neighboring line by [comparison with the central line](cyclic-surface-crossings.md#2-seven-possible-pairs-of-frequencies).

If $r_I=0$, every active neighboring line has cylinder **opposite to the central cylinder** on this input. This follows from the quadric identity separately for each crossing split. Let $u$ be the central multiplicity and $v_K$ the sum of the six multiplicities for $K$. The normalized contribution is
$$
                          \left|u-\sum_{K:r_K=0}v_K\right|^2 .        \tag{3}
$$
Only crossing $K$ are included. In particular this expression keeps cross terms among different quadrics.

## 2. Separating the nonzero frequencies

Suppose $r_I\ne0$. Group crossing splits into pairs $K,H$, where $H$ is $I\mathbin{\triangle}K$ up to complement. Such a pair specifies the same unordered cut of $I$ and the same unordered cut of $J$. For each of its two splits choose an initial line. Index its six lines by scaling the $I$ slots by $\zeta^j$, $\zeta$ a primitive sixth root. If the multiplicities are $m_j$, their cylinder on $h$ is that of the initial line times $\sum_j m_j\zeta^{jr_I}$. The initial choices within each pair will be specified below.

**Distinct pairs are orthogonal for the sesquilinear pairing on this input.** Here are the details, including cases where (2) is already a sixth power. Characters mentioned in this argument are for automorphisms acting on the parameter space. Distinct characters have zero integrated pairing with one another after conjugating the second, by invariance of integration.

* For $3+3$ each pair is specified by a singleton $i$ of the first triple and $j$ of the second. We may use $K=\{i,j\}$. The ratio $\lambda$ is a constant times $b_j/a_i$ for either split because the complementary sums differ by a sign. All lines are rationally defined over $M$. Under coordinatewise scalings by $g$ in the sixth roots of unity, the scaled join is obtained by the ambient action $g$ followed by scaling $I$ by $g_j/g_i$. The pulled class has character
  $c+r_I(\mathbf e_j-\mathbf e_i)$, where $\mathbf e_l$ is the $l$th unit vector. This character is trivial on the two block scalars and distinguishes all pairs for $r_I\ne0$.
* For $2+4$ fix the first endpoint, one of six points. When the cut of $J$ is a singleton $j$ against a triple, the same argument with the scalings of $J$ alone gives character $c_J+r_I\mathbf e_j$. It distinguishes the four singleton cuts. These classes come from $M$.
* For the remaining $2+4$ cuts, the three partitions $J=C\sqcup C'$ into pairs contribute independent sixth roots of $F_C(b)$ in projective trivializations. Indeed after division by a sixth power of a coordinate, $F_C$ has order one along a general component of its zero divisor. The divisor consists of the lines obtained by independently choosing the two coordinate ratios on $C,C'$ with sixth power $-1$. They are reduced at their generic points by the two independent gradients. Distinct partitions share no line, since a different pairing would fix the relative scale of the two blocks. Thus at such a generic point adjoining the other roots is unramified and adjoining this root has ramification index six. The splitting field has an automorphism multiplying just this root by $\zeta$ and fixing the others, by the inertia action. Complementary choices within the pair of splits only insert constant factors in the root. This action multiplies the pulled class for either split in the pair by $\zeta^{r_I}$ and fixes all classes for other pairs, including the singleton ones.

For even first-layer inputs the holomorphic two-form norm is positive definite. Hence vanishing for the whole star forces vanishing for each pair separately when $r_I\ne0$. Orthogonality of distinct pairs holds also in the middle layer. Inside a pair one still has to compute the **relative phase**.

## 3. The two lines in a pair

If both splits are active write $i$ for the single slot of $I\cap K$ in the representatives chosen below and $t=c_i$. From $r_K=r_H=0$ we have $r_I=2t\bmod6$. In the nonzero case $t$ lies in $\{1,2,4,5\}$. We use residue representatives for the Fermat lines in cohomology. A transposition of coordinates takes the class to minus the class with those exponents exchanged, by the volume form. Scaling one slot multiplies the class by the corresponding power of the full character including the volume factor.

**Two slots in $I$.** Let $i'$ be the other slot, $r=a_i/a_{i'}$, and write $r^2=\zeta^b$ for odd $b$, including $b=3$. The automorphism $P$ interchanging $i,i'$ and then scaling slot $i$ by $r^2$ preserves the central line, commutes with its $I$ scalings, and exchanges the two crossing splits. Choose the initial $H$ line to be the image of the initial $K$ line. Simultaneous activity gives $c_i=c_{i'}$. Thus the $H$ cylinder equals $-\zeta^{bt}$ times the $K$ cylinder on this character.

**Three slots in $I$.** Use $K=\{i,j\}$ with $i\in I,\ j\in J$, and $H$ obtained from $I$ by interchanging $i,j$. Choose $\xi^2=\zeta$, so $\xi^6=-1$. Take the initial $K$ line through the point with $\lambda a_i=\xi b_j$. Take the $H$ line obtained by swapping $i,j$ on the central line, which meets it at $\lambda a_i=b_j$. The swap followed by multiplying coordinate $i$ by $\zeta$ fixes the $K$ line as a set, since its two-coordinate endpoint is $(\xi,1)$. Let $h'$ be $h$ with those slots swapped. Its $I$ frequency is $2t-t+c_j=0$ modulo six and its $K$ frequency is zero as well. With $L_L(h)$ denoting the cylinder on the specified initial line of split $L$,
$$
 L_K(h)=-\zeta^t L_K(h')=\zeta^t L_I(h'),\qquad
 L_H(h)=-L_I(h').
$$
The middle equality uses the two-ruling identity. Thus the initial $K$ cylinder equals $-\zeta^t$ times the initial $H$ cylinder.

**Real rows for the paired test.** Put $k=\min(r_I,6-r_I)\in\{1,2,3\}$. The two sums of multiplicity phases at $k$ give two complex variables. At $6-k$ the sums are conjugate because the multiplicities are real. For $k=1,3$ there is no simultaneous activity. For $k=2$ multiply the second variable by the fixed unit $-\zeta^b$ in size two or $-\zeta^{-1}$ in size three. Write the resulting variables as $U,V$. The contribution after the common normalization is the squared absolute value of the following row on $(U,V)$.

| Activity | Row |
|---|---|
| Neither | $(0,0)$ |
| $K$ only | $(1,0)$ |
| $H$ only | $(0,1)$ |
| Both with $t$ odd | $(1,1)$ |
| Both with $t$ even | $(1,-1)$ |

Indeed when $r_I=2$ the choices are $t=1,4$, whose phases have opposite signs since $b$ is odd. For $r_I=4$ conjugate the whole sum before taking its absolute value, so $t=5,2$ play the respective roles of $1,4$. In the three-slot case the initial ratio is inverted when factoring out the $K$ cylinder. This proves the row rule with one common change of variables for all inputs in the test.

## 4. Exact comparison

Take the coefficients $\ell_h$ of the left side of (1) minus the right. For each fixed center and for each of (3) and the separate pair and frequency tests, write $R_h$ for the real row computed above, putting zero for an inapplicable input. Let $N$ have columns forming a rational basis of the kernel of the stacked rows for all 67 even first-layer labels. A passing vector of multiplicities or phase sums belongs to the complex span of $N$ because those traces vanish. The [replay](cyclic_surface_stars.py) verifies
$$
                     \sum_h\ell_h (R_h N)^{\mathsf T}(R_h N)
                           \succeq 0 .
$$
This suffices separately on real and imaginary parts. The computation uses rational symmetric elimination. A nonzero positive diagonal entry gives a Schur complement, and a zero matrix terminates the test. No fitted weights or approximate eigenvalues are used.

There are 25 central matrices. Each size-two center has 14 crossing splits and each size-three center has 18. Pairing them and testing three frequencies gives 585 more matrices. Of the latter, 451 have zero-dimensional kernel of the even rows, 95 have kernel dimension one and 39 have dimension two. The replay also checks (1) on all 700 diagonal grid patterns passing the even vanishing tests. The sum of the seven signed coefficients is $-1$, which proves the obstruction.

Run the [two-ruling replay](cyclic-surface-crossings.md#replay) followed by

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_stars.py
~~~

The proof permits arbitrary choices of torus crossings along one central line. It does not address chains extending through new torus intersections on the neighboring lines, simultaneous endpoint attachments, or general sums of stars on a shared surface.
