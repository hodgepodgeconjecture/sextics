# Connected Fermat polygons pass the scalar test but cannot supply the degeneration

**Results for review.** Use the [arithmetic plane](cyclic-two-parameter-simplicity.md)
$F_0+sS+tB$ in record order $(u,v,T,x,y,w)$, with $F_0$ Fermat. The
[protected instance](../../data/cyclic-triple-residual/instance.rec) is
$(s,t)=(5/7,0)$ with $q=1$ and $A=u^3x^3$.

* At Fermat a collection of surface families of **connected nodal twelve-line curves** has zero cylinder on $W\oplus\bar W$ and a common strictly negative scalar adjoint product on $V\oplus\bar V$. The equality holds on all $41+119+26$ labels of $V$, including $A$ in the first layer. We give positive integer multiplicities. The cross terms between lines of the same polygon are essential.
* Over the plane, **no successful family can have only diagonal polygons in its Fermat limit** in the sense of Section 1. The proof allows arbitrary ramification of the base and unrestricted embedded deformations of the curves. A node calculation reduces all degrees to finite tests. The eight-line case uses two middle-layer labels and a last-layer label.

The construction realizes the required cohomological identities on a collection at one fiber. It does not construct a family over the plane or a certificate. The obstruction concerns a particular type of Hilbert limit. The arithmetic and geometric implications used below are written arguments, without Lean verification.

## 1. Scope and trace formula

Take a family as in the [surface specialization test](cyclic-surface-test.md#5-degenerating-the-surface) with a fixed Hilbert polynomial. Specialize along a general line through Fermat with velocity $G=S+\kappa B$, after the base changes and resolution there. On a central parameter component consider the **actual subscheme** parametrized at its general point. We test reduced polygons as defined below. The conclusion holds if each component has such a general subscheme or has zero contribution to the tested pairings. The latter includes components whose Hilbert map has image of dimension at most one, by factoring the cylinder through that image after resolution. The central parameter components may themselves have arbitrary positive multiplicities.

Split the six slots into $I,J$ of sizes $2+4$ or $3+3$ as in the [grid calculation](cyclic-surface-grids.md#1-curves-and-normalization). Put $E_K=(\sum_{i\in K} Z_i^6=0)$ in the coordinate space of the block $K$. A diagonal polygon has $m\ge2$ distinct points $a_i$ of $E_I$ and $m$ distinct points $b_i$ of $E_J$, subscripts cyclic modulo $m$. Its $2m$ lines join
$$
                  a_i\ \text{to}\ b_i,\qquad a_{i+1}\ \text{to}\ b_i .
$$
In each block the points are coordinatewise sixth-root translates of the first. Shifts are constant on an irreducible parameter component after ordering the points. The curves are connected of arithmetic genus one. Projection to the blocks shows that two lines with no common endpoint are disjoint. At each vertex the two directions are distinct, giving an ordinary node.

One may pass to a generically finite cover to label the lines. The incidence on the surface is the sum of the line incidences as cycles, since the family is flat with the specified general fiber. After resolution each ordered line is given by a map to $M=E_I\times E_J$ and the maps are related by shifts. For $2+4$ use the appropriate connected component of $M$. If the initial map is not dominant on that component, the cup products of pullbacks from $H^2(M)$ have integral zero. Otherwise the map multiplies all pairings by the same positive degree. The cover likewise multiplies all original pairings by its degree.

Use the notation $V,\bar V,W,\bar W$ of the [four sectors](cyclic-surface-test.md#1-the-four-large-sectors). A box label $h$ has full Fermat character $c=h+\mathbf 1$ modulo six. For a nonzero eigenvector $\omega_h$ write
$$
 d_h(L)=-\frac{\int L\omega_h\cup\overline{L\omega_h}}
                   {\int_{X_0}\omega_h\cup\overline{\omega_h}} .
$$
This convention applies to all three layers. On a single diagonal polygon the value is zero unless
$$
                          \sum_{j\in I}c_j=0\pmod6 .
$$
When active, let $e_i,f_i$ be the shifts of the two endpoint lists, using a primitive sixth root $\zeta$. On $M$ the value is
$$
              6\left|\sum_{i=0}^{m-1}
               \left(\zeta^{c_I\cdot e_i}+\zeta^{c_I\cdot e_{i+1}}\right)
                        \zeta^{c_J\cdot f_i}\right|^2 .                 \tag{1}
$$
On one connected component in size $2+4$ omit the factor six.

Indeed the block scalar acts trivially on the line parameters, proving inactivity. For an active character, the two blocks give nonzero Fermat eigenspaces in the middle degrees of their hypersurfaces, by the same box description in each block. For size two this is the corresponding nontrivial character function on six points. Their tensor lies in $H^2(M)$. Thus the [join self-intersection calculation](cyclic-surface-grids.md#1-curves-and-normalization) gives $L_{\rm line}^\dagger L_{\rm line}=-6$ on that character. This includes the middle layer. Translating the line multiplies its cylinder by the character of the translation, giving (1) by additivity before squaring. All six connected components contribute equally in size $2+4$ by transitivity. With all components included the adjoint product is diagonal on the full Fermat characters by equivariance. This argument for the sign of $d_h$ in the middle uses the join geometry.

If a generic protected trace is nonzero, the [scalar and specialization identities](cyclic-surface-test.md#4-why-one-correspondence-must-see-all-67-labels) imply that the sums of $d_h$ with the central multiplicities are **the same positive number for every $h$ in $V$**. Apply the specialization formula with $a_0=\omega_h$ and $b_0=\overline{\omega_h}$, including in type $(2,2)$. The sign of the scalar is fixed by the first layer. The 67 even first-layer traces must vanish individually on each central parameter component. We only require that componentwise vanishing in the first layer.

## 2. Positive integer solution of the Fermat equations

Each row in the [list of 110 patterns](cyclic-polygon-patterns.txt) gives $I,e_1,f_1,e_2,f_2$ in increasing block order. Start both lists at zero. Obtain the second three positions by applying the sign change of $x,y,w$ to the first three. The [replay](cyclic_surface_polygons.py) checks distinctness projectively on both sides for all 56 patterns of size $2+4$ and 54 of size $3+3$. Use every connected component of $M$. The unordered curve determines the endpoints up to finitely many choices, so these are genuine surface families. On a general line both independent parameter motions survive normal evaluation and every source monomial restricts nontrivially by the [join calculation](cyclic-surface-conics.md#3-lines-and-singular-conics).

The sign change pairs opposite edges. Its residue eigenvalue is $-1$ on the two $W$ sectors and $+1$ on the two $V$ sectors, since the volume form contributes an extra minus sign. This proves cancellation throughout $W\oplus\bar W$.

Include the image of each family under the exchange $x\leftrightarrow y$ with the same multiplicity. This exchange is used only at Fermat. For each pair of families compute a column of (1) divided by six and added over the exchange. All entries are integers since $|a+b\zeta|^2=a^2+ab+b^2$. There are 110 row orbits on $V$ under the exchange. The resulting square matrix on row representatives is nonsingular, and solving against the vector of ones gives strictly positive rational coefficients. The replay clears denominators, divides by the common gcd and checks all 186 rows again. It returns the multiplicities in file order and the common total before the factor six. A separate phase calculation expands both permutations on all 748 labels of the four sectors. It uses a primitive sixth root modulo 1009 for each individual squared multiplier, which is exact since that integer lies between zero and 144. The final weighted sums use integers of unrestricted size.

Thus the sum of the adjoint products is $-6D$ times the identity on the protected pair, for the positive integer $D$ printed by the replay. This resolves the scalar construction question for these connected cycles. It makes no assertion that these parameter surfaces fit into one degeneration.

## 3. Cutting at the four-coordinate endpoints

It suffices below to test $2+4$ polygons for particular label sets. Assume the map to $E_J$ is dominant, so the initial four-coordinate endpoint is general. At a general point of a central parameter component, take a transverse arc on the resolved total space. Work over a complete discrete valuation ring of residue characteristic zero with uniformizer $\pi$ and valuation $v(\pi)=1$. Up to a common nonzero coefficient absorbed in $G$, the equation is
$$
                           F_0+\pi^n G+O(\pi^{n+1}),\qquad n>0 .
$$
This step uses a general line of the plane. The order $n$ can be arbitrarily large.

Write the reduced two-coordinate points as $a_i=(r_i,1)$, $r_i^6=-1$. Use lifts of the reduced $b_i$ vectors with a common last coordinate one. Set
$$
        H=\min\bigl(\{n\}\cup\{v(q_i):0\le i<m\}\bigr)
$$
where $q_i$ is the node smoothing parameter at $b_i$, allowing $v(0)=\infty$. The parameters are chosen in local coordinates whose special tangent parameters are the coefficients of $(r_i,1)$ and $(r_{i+1},1)$ in the chart with $b_i$ coefficient one.

Modulo $\pi^H$ all the $b$ nodes persist. Separate their branches, obtaining one flat conic per $a_i$, with the two $b$ ends marked. Here are details on these operations and the order-$H$ comparison used below.

* The completed local equation of a deformation of an ordinary node is $\xi\eta=q_i$. This follows by lifting a local equation, translating the critical point and reducing the nondegenerate quadratic part by the formal Morse lemma. Modulo $\pi^H$ the branch separation just replaces pairs of functions with equal constant term by arbitrary pairs. Equivalently take the endomorphism algebra of the ideal of the marked nodes, which locally gives the product of the two branch rings. The two markings in this description are the relative singular sections. Each resulting component is a flat deformation of two meeting lines, embedded by its map to projective space. A proper map over an Artin local ring that is a closed immersion on the special fiber is a closed immersion here, by finiteness and Nakayama.
* Such a conic stays in a plane. On the special conic the restrictions of linear forms span the three sections of $\mathcal O(1)$ with $H^1=0$, and quadrics span the five sections of $\mathcal O(2)$ with $H^1=0$. Lift the plane and the single plane quadric by base change. With the two marked vectors as the $\mu,\nu$ axes and an apex vector as the $\lambda$ axis, the equation can be written $\mu\nu=\rho\lambda^2$. There are no pure $\mu^2,\nu^2$ terms and translating the apex by the two end vectors removes the cross terms with $\lambda$. The reduction of the apex is $(a_i,0)$ and $\rho$ reduces to zero.
* Lift these presentations arbitrarily one more order, keeping the same marked $b_i$ vector for both conics sharing it. Gluing along the lifted sections gives a flat comparison curve modulo $\pi^{H+1}$, embedded since its special fiber is embedded. Locally at the gluing the structure sheaf consists of pairs with matching value, hence is flat. The comparison agrees with the actual curve modulo $\pi^H$. It has smoothing parameter zero at the $b$ nodes.

The two lifts differ by an embedded first-order deformation of the special polygon multiplied by $\pi^H$. Indeed taking the difference on lifts of each local ideal generator gives a homomorphism from the special conormal sheaf to the structure sheaf. On a line with coordinates $(\lambda a_i,\mu b_j)$ the corresponding normal displacement has at most simple poles at its two ends. At a node with local model $\xi\eta=0$, a change $\xi\eta=\epsilon Q$ displaces the $\xi$ branch by $\epsilon Q/\xi$ in the other tangent direction, up to a regular displacement. The other local equations give only regular components. These descriptions determine the change in the restricted sextic because $F_0$ vanishes on the special curve.

In particular, at $b_i$ the pole on the $a_i$ line is
$Q_i\mu^2(a_{i+1},0)/\lambda$, where $Q_i$ is the order-$H$ coefficient of $q_i$. The same scalar occurs on the other line, interchanging the two $a$ vectors. A common choice of sign is understood for the comparison. At the $a$ end the pole has the opposite block type and is proportional to $\lambda^2/\mu$. After subtracting these homogeneous poles a regular normal displacement on a line comes from linear forms, as its ambient normal bundle is $\mathcal O(1)^4$. Thus at order $H$ the change in the $\lambda^4\mu^2$ coefficient from comparison to actual is exactly
$$
                 6Q_i(1-r_{i+1}/r_i)                                  \tag{2}
$$
on the first line, and the expression with the ratio inverted on the second. The other pole contributes only to $\lambda^2\mu^4$, and the regular terms only to bidegrees $(6,0),(5,1),(1,5),(0,6)$. This argument does not constrain the span or the nodes of the generic curve.

## 4. The conic calculation up to order $H$

In the comparison conic write the three vectors in block order as
$$
               (\alpha,W),\qquad (C,y),\qquad(C',z).
$$
Here $C,C'$ are shared with the adjoining conics at the respective markings. The vectors $W,C,C'$ reduce to zero. In a monomial containing both $\mu$ and $\nu$, substitute $\mu\nu=\rho\lambda^2$ until at most one remains. These normal monomials form a basis. For the row $\lambda^j\mu^{6-j}$ with $j<6$, the contribution from the second block is the coefficient of $t^j$ in
$$
                         \sum_\ell (y_\ell+tW_\ell+\rho t^2 z_\ell)^6 .
$$
Exchange $y,z$ for the other end.

Use the common scale
$$
        \delta=\min\{H/4,\ v(W),\ v(\rho)/2\}
$$
taking minima over all conics and coordinates. For fractional weights we may extend the valuation ring to read leading coefficients. The row $j=5$ shows that **every** first-block end correction has order at least $\min(5\delta,H)$. Indeed the second block contributes at order at least $5\delta$. In the first block the linear term is $6\sum\alpha_\ell^5 C_\ell$ and all other terms have at least three end corrections. At either shared end the two reduced rows are independent since $r_i^5\ne r_{i+1}^5$. Applying them at the smallest offending order proves the claim. For $j=1,2,3,4$ the first block contains at least $6-j$ end corrections, so contributes strictly above $j\delta$.

From now on use $y,z$ for the reduced endpoints, and $w,\rho_0$ for the coefficients at orders $\delta,2\delta$ of $W,\rho$. Write products under summation componentwise. The three rows of weights below $H$ require
$$
\begin{aligned}
 0 &= \sum y^5 w,\\
 0 &= 15\sum y^4 w^2+6\rho_0\sum y^5z,\\
 0 &= 20\sum y^3 w^3+30\rho_0\sum y^4 w z .
\end{aligned}                                                        \tag{3}
$$
Impose the exchanged rows as well. The coefficient of weight $4\delta$ is
$$
       K_y=15\sum y^2 w^4+60\rho_0\sum y^3 w^2z+15\rho_0^2\sum y^4 z^2 .  \tag{4}
$$

Call a junction at $a_i$ a **single flip** if its two $b$ neighbors differ projectively by changing just one coordinate sign. The following checks are for a general $y$ on the Fermat surface.

1. Unless the junction is a single flip, (3) forces $w=\rho_0=0$.
2. At a single flip, $K_y=K_z$. If $K_y=0$, (3) again forces $w=\rho_0=0$.

For the equality in 2, the two linear equations force $w$ to vanish in the flipped slot. Elsewhere $z=\pm y$ with a common sign, and the last sums in (4) agree as well. To verify all the rank assertions, write $z_\ell=d_\ell y_\ell$, $Y_\ell=y_\ell^6$, $T_\ell=w_\ell/y_\ell$. The $d_\ell$ are sixth roots with last entry one, not all one. Eliminate two of the $T$ by the two linear equations and $\rho_0$ by the first quadratic, whose coefficient is generically nonzero. The remaining quadratic and two cubics are homogeneous binary forms. The [node replay](cyclic_polygon_nodes.py) specializes
$$
                 Y=(1,2,4,-7),\qquad \zeta=375\pmod {1009}.
$$
All denominators used are units there. For 211 of 215 choices the multiples of the three forms span all six quintics. For the four single flips the first cubic and (4) generate all seven sextics in degree six. The ranks are computed by evaluation at the distinct points $(1,j)$ for $0\le j\le5$ or $6$. Each full-rank minor proves generic full rank in characteristic zero, since the $Y$ range over the sum-zero hyperplane and the sixth-root specialization respects the cyclotomic equation. This excludes projective roots over the algebraic closure.

If $4\delta<H$ both quartics must vanish everywhere, contradicting attainment of $\delta$ by a nonzero correction. Thus $\delta=H/4$. At this weight each $a_i$ has a **single** quartic value $K_i$ on its two lines, zero unless it is a single flip.

## 5. A constraint between successive junctions

Let $g(r,b)$ be the $(4,2)$ coefficient of $G$ on the line joining $(r,1)$ to $b$. At $b_i$ combine (2) and (4) on both incident lines. Multiplying the two equations by $r_i,r_{i+1}$ and adding cancels $Q_i$ and gives
$$
 r_i K_i+r_{i+1}K_{i+1}
     =-\mathbf 1_{H=n}\bigl(r_i g(r_i,b_i)+r_{i+1}g(r_{i+1},b_i)\bigr).   \tag{5}
$$
Suppose there is a junction other than a single flip. Then $H=n$. Indeed if $H<n$, one zero $K_i$ propagates around the polygon by (5), and the separate equations (2) force all $Q_i=0$, contradicting the definition of $H$.

For the splits needed below the $(4,2)$ terms, in full record order, are as follows. Coefficients are nonzero at general $\kappa$.

| $I$ | From $S$ | From $B$ |
|---|---|---|
| 01 | 310110 | 130101 |
| 04 | 310110, 110031 | |
| 14 | 110031 | |
| 15 | | 130101 |
| 24 | 103011, 013110 | |
| 45 | 110031 | |

Call the junctions other than single flips cuts for this enumeration. Take successive distinct cuts $a_0,a_k$, rotating subscripts as needed. Alternate (5) over $b_0,\ldots,b_{k-1}$. The inner $K_i$ cancel, and the end ones vanish. All these $b$ positions differ from $b_0$ by signs $\epsilon_j$. As $b_0$ is general and there is no quadratic relation on its Fermat surface, the distinct $J$ monomials in the table separate. Write $r_i=r_*\zeta^{p_i}$. For each listed term of exponent $h$, put $d=h_{\min I}+1$, either two or four. The result is
$$
     \sum_{j=0}^{k-1}(-1)^j\epsilon_j^{h_J}
                (\zeta^{d p_j}+\zeta^{d p_{j+1}})=0 .                  \tag{6}
$$
In $\mathbb Z[\zeta]/(2)=\mathbb F_4$ all inner terms cancel and the reduction of $\zeta$ has order three. Hence $p_0=p_k\bmod 3$. Distinct endpoints then give $r_k=-r_0$. There are at most two cuts, since each point has just one opposite. If there are two, neither intervening path can have length one, by (6) in characteristic zero. With at most one cut we need no equation (6), since the $b$ positions can already be listed as a path of single flips.

## 6. Exhausting lengths

For degrees six, ten and twelve use the original first-layer label $010140$. For degree eight use
$$
               P=223122,\qquad Q=203322,\qquad R=403344 .
$$
All are in $V$. In particular $P,Q$ lie in the middle layer. The [endpoint replay](cyclic_polygon_sieve.py) finds all active splits for these labels by summing character entries modulo six.

| Label | Active $I$ |
|---|---|
| 010140 | 04, 24, 45 |
| $P$ | 01, 04, 05, 14, 15, 23, 45 |
| $Q$ | 04, 05, 45 |
| $R$ | 01, 14, 15 |

On each component passing the even first-layer tests the conclusions are
$$
\begin{array}{ll}
 d_{010140}=0 & (2m=6,10,12),\\[2pt]
 d_P\ge d_Q+d_R & (2m=8).
\end{array}                                                          \tag{7}
$$
For the second line, split 23 contributes only to the left side. In split 05 every active even first-layer label, as well as $P,Q$, has first character entry three. The two lines at $b_i$ therefore have combined first factor $(-1)^{p_i}+(-1)^{p_{i+1}}$. Four distinct choices among the six exponents cannot all have the same parity. At most two such factors are nonzero. A single nonzero factor cannot kill the active even labels. For two factors divide by the first and test both relative signs against all 216 projective shifts of the second $b$. The replay checks (7) for these cases directly.

For the remaining splits the table in Section 5 applies. Here are the finite loops, with common translations on each block removed. The action on (1) by a common shift has unit absolute value.

* For at most one cut, set $p_0=0$ and take all ordered distinct remaining exponents. Start with zero $b$ shift, append any of the four single flips, and discard repeated positions. There is no test on the closing step. With $m=3,4,5,6$ the numbers of such $b$ lists are $12,36,72,144$.
* With two cuts, start at one and take the shorter interval first. Thus $2\le k\le\lfloor m/2\rfloor$, $p_0=0$, $p_k=3$. Order the other exponents without repetition from $1,2,4,5$. Form two single-flip paths of lengths $k,m-k$ counted in $b$ positions. Test (6) on each path, initially normalized to start at zero. A common shift on that path only scales each equation by a unit. Try all 216 relative shifts, discarding repeated positions and single flips at the two cuts.
* In both loops add the phases for the $2m$ edges in $\mathbb Z[\zeta]$. Require zero on all active even first-layer labels. Check (7) on the squared norms, including the zero value on inactive labels.

The counts below are before identifying any residual reorderings. In the middle column of counts a path pair includes the ordered $a$ exponents and has passed (6), with the relative shift still free.

| Degree | $I$ in order | One path passing vanishing | Path pairs before relative shifts | Two paths passing vanishing |
|---|---|---|---|---|
| 6 | 04, 24, 45 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 |
| 8 | 01, 04, 14, 15, 45 | 0, 16, 64, 16, 0 | 12, 12, 48, 48, 48 | 0, 0, 64, 0, 0 |
| 10 | 04, 24, 45 | 0, 0, 0 | 0, 0, 64 | 0, 0, 0 |
| 12 | 04, 24, 45 | 0, 0, 0 | 24, 0, 288 | 0, 0, 0 |

In particular in degree twelve **no** dominant polygon on a split active for $010140$ can both lift and kill the even labels. For every degree in (7), summing with the central multiplicities contradicts the common positive total from Section 1. For degree four use the [earlier grid inequality](cyclic-surface-grids.md#3-a-necessary-inequality-for-arbitrary-grids). Beyond degree twelve there are too few distinct $a$ points in size two, and size three is inactive for $010140$. This proves the claimed exclusion.

The result does not classify polygons with unrelated endpoint maps, other line graphs, nonreduced or embedded structures at the limit, or sums of polygons on a single parameter component. It does not exclude families confined to the protected member.

## Replay

From the repository root use Python with assertions enabled, NumPy, SymPy, PyYAML and a C++17 compiler for the preceding checks.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in two_parameter_simplicity surface_periods veronese surface_conics surface_grids \
         surface_polygons polygon_nodes polygon_sieve; do
    python3 "$d/cyclic_$t.py" || exit 1
done
~~~

The positive calculation is a check of the supplied columns. No numerical optimizer is required. The node ranks and endpoint comparisons check the finite parts of the proof.
