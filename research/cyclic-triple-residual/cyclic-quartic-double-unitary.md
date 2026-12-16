# All unitary orientations of the genus-two reduction

On the **fixed** sextic $F_*$ there is no characteristic-zero lift in the marked pair chart of any unitary change of the four weight-one rows of the [double-cover seed](cyclic-quartic-double.md). This allows ramification and deformations of the embedded genus-two curve in the chart, including its line bundle and map to the parameter line. The result is local at this orbit. It does not exclude other reductions or limits outside this chart.

| Test | Number remaining |
|---|---:|
| Unitary orientations satisfying the two marks on both sheets | 2,278,368 |
| Unmarked odd obstruction after division by five | 144 |
| Marked odd obstruction after division by five | 0 |

Over the prime field the first count is 864 and the second is already zero.

## Two deformation problems

Use the notation $(s,t),d,D,B,H,v,T,b,z,Z$ of the seed. Denote the actual four rows after orientation by $(v_*,T_*,x_*,y_*)$. Take
$$
 \ell_*=T_*^3+v_*x_*y_*,\quad R=stB,
$$
$$
 M_*=\sum_{i\in\{v_*,T_*,x_*,y_*\}}i^6
       +k\left(v_*T_*^3x_*y_*+R(v_*y_*^3+T_*^3 y_*)+R^2x_*y_*\right).
$$
The marked equations are
$$
 \ell_*-dH=0,\qquad M_*-DB^3+k^2(st)^2H^2=0. \tag{1}
$$
In characteristic zero these follow in the chart by the pair identity. In particular at the reduction the four points over $s^2=t^2$ must satisfy $\ell_*=0$. When reducing an actual integral family in this chart the first equation is already divided by $k$. For maps given initially on the open, one can also use the pole orders of the pair equation at the four special values. If the parameter stays unramified there, the poles force $R$ to vanish on the axes and $\ell_*$ at the two other marks. This gives the required divisions on the generic fiber. They extend across a smooth integral family with these étale marked divisors by flatness of the divisors over the DVR.

For the **unmarked** test forget $H$ and the first equation and use $M_*-DB^3=0$ only to precision $25$. This is necessary since $k^2=0$ at that precision. A unitary orientation is a matrix $g$ with $(g^{[5]})^t g=I$ acting on $(v,T,(b+z)/2,(b-z)/2)$. Necessarily $g^{[25]}=g$, and it preserves the Fermat polynomial in characteristic five. Thus modulo five the unmarked equation is always
$$
 v^6+T^6+3b^6+3Z^3-DB^3=0.
$$
Choose any unramified lift of the matrix. Changing the lift changes the first error by an image of the differential.

The section of the quotient by $z\mapsto-z$ has normal bundle $\mathcal N_0$ computed as before, this time omitting $H$ and $\ell_*-dH$. The maps on sections in twists $0,-1$ have sizes $19\times24,18\times19$ and both are onto. Hence $\deg\mathcal N_0=1$ and $H^1(\mathcal N_0(-1))=0$, so
$$
 \mathcal N_0=\mathcal O(1)\oplus\mathcal O^2.
$$
The inverse image curve is again transverse to the branch divisor with normal bundle $\pi^*\mathcal N_0$. It has just four motions since $H^0(\mathcal N_0(-3))=0$. All four integrate by the section equations. The complete local Hilbert germ in this special fiber is therefore smooth and exhausted by the symmetric curves. This is a statement about all infinitesimal orders since the smooth section family has the full tangent dimension and induces an isomorphism on tangent spaces.

## The divided obstruction, including ramification

Write the error in the unmarked equation multiplied by seven. Its odd part is divisible by five identically as a polynomial in the chart coordinates. Use the coefficient of $z$ after replacing $z^2$ by $Z$, divide by five and reduce. Call the resulting binary form of degree 15 $e$. The test is vanishing of its boundary in $H^1(\mathcal N_0(-3))$.

In detail, take a putative lift to a DVR of uniformizer $\varpi$ and let $5$ have valuation $m$. Work modulo $\varpi^{m+1}$. Modulo $\varpi^m$ the lift in the unmarked chart belongs to the smooth symmetric family just proved to exhaust the special fiber germ. Extend this symmetric curve one more step using the even part of the lifted equation. This is possible by the unit minor on sections, and it also works over an extension of the residue field. The given lift and the symmetric lift now agree modulo $\varpi^m$. Their difference in the smooth surrounding bundle is an ordinary first-order normal section at the residue curve. Its image must account for the odd error, which at this order is $e$ multiplied by a nonzero scalar after factoring out $z$. All changes of smaller positive order disappear from the error since it already contains five. This proves necessity for every ramification index.

Here are the precise linear systems. Write $\mathcal V_0$ for the sum of line bundles with degrees $(3,3,3,6,4)$ and $\mathcal W_0=\mathcal O(18)$. The Euler sequence for the surrounding bundle along the section has first two terms $\mathcal O\to\mathcal V_0$. After twisting by $-3$, taking sections of $\mathcal V_0(-3)$ gives nine columns in the 16 coordinates of $H^0(\mathcal W_0(-3))$. Two more columns come from $H^1(\mathcal O(-3))$, since $H^1(\mathcal V_0(-3))=0$. On $s=1$ multiply the weighted Euler vector by $t^{-1},t^{-2}$ and in each case retain the nonnegative part, then apply the untwisted differential. Indeed the negative part gives the opposite answer since the whole Euler vector is killed. The output is automatically of degree at most 15. These columns allow the line bundle to move. The resulting rank is 11 and the five-dimensional cokernel tests $e$. The overall unit seven on the differential is immaterial.

## Enumerating the marked orientations

Use $\lambda^2=3$ over $\mathbb F_5$, with $\lambda^5=-\lambda$. In the four Fermat coordinates the reference frame consists of
$$
 p=(2,3,4,4),\quad q=(1,3,0,0),\quad c=(0,0,3,2),\quad r=(1,3,3,3).
$$
The first two are isotropic with mutual pairing one, the last two have norm three, and the remaining pairings vanish. The four evaluations at $t=\pm1$, $s=1$, are $p\pm\lambda c,q\pm\lambda c$. The seed rows in this frame are
$$
 p(v+3T)+q(2v+3T+4b)+cz+r(2v+T+b).
$$
It therefore suffices to enumerate the images of the four frame vectors with this Gram matrix.

1. List the 3,150 norm-one vectors on $T_*^3+v_*x_*y_*=0$. A pair $(i,j)$ giving $p\pm\lambda c$ must have Hermitian product $-1$. Recover $p=(i+j)/2$ and $c=\lambda(i-j)$, and discard $p=0$. This gives 358,992 choices over 52,344 values of $c$.
2. Group by $c$ and take a second choice $q$ with $\langle p,q\rangle=1$. The 379,728 ordered triples have nondegenerate Gram matrix. Conjugated signed minors give a generator of their orthogonal line. There are six multiples of norm three for $r$.
3. For each resulting matrix the helper evaluates the odd error in $(\mathbb Z/25)[\lambda]/(\lambda^2-3)$, using the quadratic algebra with $z^2=Z$. Sixteen distinct values of $t$ suffice to recover degree 15. The Python replay inverts this evaluation matrix over $\mathbb F_{25}$ and checks the five dual rows against the coefficient matrix. Only 144 distinct matrices pass.

This exhausts the unitary group subject to the marks because the frame is a basis and the recovery from the ordered evaluations is unique. A cube root of unity multiplying $B$ introduces no additional case up to weighted scaling, since it can be absorbed by a scalar of sixth power one on the four rows.

## Restoring the marked equation

In all 144 remaining cases the actual rows are of the form
$$
 (v_*,T_*,x_*,y_*)=(V,P,X+cz,-X+cz),
$$
where $V,P,X$ are linear combinations of $v,T,b$ and $c$ now denotes a nonzero scalar. Lift preserving this shape. Then $\ell_*=P^3+V(c^2Z-X^2)$ is exactly even, as are the Fermat sum, the $R^2$ term and the term without $R$. Recompute $H=\ell_*/d$ in the reduction. The odd error for (1), after division by the nonzero scalar $c$ as well, is
$$
 \left(0,\ stB\left(P^3+V(3X^2+c^2Z)\right)\right).
$$

For **each** orientation the section differential of (1) has ranks 29 and 26 in twists $0,-1$. Thus the marked special fiber germ is exhausted by the smooth symmetric surface by the same normal bundle argument as for the original seed. Apply the DVR comparison to both marked equations. The two Euler columns now use $H$ with weight three in addition to the previous rows. The twist $-3$ calculation gives 16 columns in 23 coordinates, of rank 16. In every case adjoining the error raises the rank to 17. This excludes even an individual lift with this reduction.

## Replay

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_double.py"
python "$d/cyclic_quartic_double_unitary.py"
~~~

The [driver](cyclic_quartic_double_unitary.py) builds the [enumerator](cyclic_quartic_double_unitary.cpp) with a C++17 compiler in a temporary directory. It uses NumPy, SymPy and PyYAML. Run with assertions enabled. The scope is the displayed unitary orbit.
