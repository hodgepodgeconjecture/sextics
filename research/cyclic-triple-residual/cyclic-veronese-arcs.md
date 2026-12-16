# Local dimension and ramification for the Veronese curves

Use the [Fermat seed, weights and assignment convention](cyclic-veronese-jets.md) and the [two-parameter plane](cyclic-two-parameter-simplicity.md)
$$
 F=F_0+sS+tB .
$$
The [fixed sextic](../../data/cyclic-triple-residual/instance.rec) occurs at $(s,t)=(5/7,0)$. Work in characteristic zero, at general curve parameters $p,q$, with any choices of roots. The following statements concern embedded curves near the indicated Fermat curves.

1. For **all 720 assignments** the local dimension of the relative Hilbert scheme over this plane is **three in total**, including the base parameters. A component dominating the plane with two independent vertical curve motions would have dimension at least four.
2. For **all 720 assignments** there is no formal deformation along the line $F_0+sS$ with $s$ nonzero of any positive order.
3. For the original assignment `012345` there is no formal deformation along **any nonconstant arc in the plane**. The dimension upper bound also extends to most special seeds of this assignment, including a general point of $pq=1$, as specified below.

The dimension obstruction here is independent of the [second-order arithmetic obstruction](cyclic-veronese-jets.md). The three general-seed conclusions still hold on replacing the plane by a formal family with the same first derivatives and arbitrary higher terms, taking $t=0$ in the second conclusion. These are local results. Other curves or special limits on the fixed sextic might still supply a supported class.

## Why the incidence controls embedded deformations

The curve has genus ten and the hyperplane bundle $L$ has degree twelve. On the seed $h^0(L)=6$. In a family of nearby embedded curves the six ambient sections remain independent, and semicontinuity gives equality. Riemann–Roch gives $h^0(K_C-L)=3$. This residual series is the plane embedding on the seed, hence remains very ample on an open neighborhood. Choosing a basis gives a smooth plane sextic. By adjunction its canonical bundle is the restriction of cubics, so $L$ is the restriction of quadrics. These six quadrics extend uniquely from the plane curve. The degree-twelve restriction of the ambient equation is therefore a multiple $gh$ of the plane equation $g$.

These arguments work over a DVR by cohomology and base change and a choice of bases extending the special ones. They also give local choices over a reduced family near the point. Thus the incidence suffices for arcs and dimension, including embedded families originally given without a plane. We may remove linear changes of ternary variables and the reciprocal scaling of $g,h$. The scalar in the linear changes accounts for the common scale of the embedding. Equivalently the remaining presentation choices are a projective plane frame, a common scale of the six quadrics and a scale of $g$. They have dimension ten.

The weight-zero kernel of the incidence differential has dimension six. It consists of three diagonal changes of ternary variables, the factor scaling, and the two parameters $p,q$. To see independence, first keep $g$ fixed. This leaves only common diagonal scaling compensated by factor scaling, which changes the coefficient of $c^6$ in $h$ unless it is trivial. Then the two parameter variations are independent. Each of the six other kernel weights has dimension two. One direction comes from a nondiagonal change of ternary variables. It has nonzero $\delta h$. Use the complementary kernel vector with $\delta g$ the single monomial of that weight, coefficient one, and $\delta h=0$.

This gives local coordinates by the formal inverse function theorem. Use the exact seed varying with $p,q$, the six complementary kernel vectors, and pivot columns of the differential, then act by the ten presentation changes. Roots vary étale locally. After removing the changes, solve 74 pivot rows for the pivot variables. In a block with a cokernel leave its last row, as in the [replay of the differential](cyclic_veronese_jets.py). Denote the six free coordinates by

| Variable | $X$ | $Y$ | $U$ | $V$ | $Z$ | $W$ |
| --- | --- | --- | --- | --- | --- | --- |
| Weight | `015` | `051` | `105` | `501` | `150` | `510` |

We use $K$ for this six-tuple. A letter in a weight sum denotes its weight. The variables $p,q$ are free to change on an arc. All coefficients below are functions of them.

## The first nonzero equations

For an ambient velocity $D$ let $b_D$ be the projection of its restriction to the 17 remaining rows. In a row of weight $w$ this is the sum of its terms of weight $w$, each multiplied by $\lambda^m f_w(M^m)$. By [independence of the root monomials](cyclic-veronese-jets.md#weights-and-roots) its support for constant coefficients is exactly the occupied cokernel weights.

Give $K$ order one and $s,t$ order three. The residual equations start with

$$
 C(K)+s b_S+t b_B .
 \tag{1}
$$

There is no pure quadratic by the kernel weight rule. The terms of $C$ are as follows, using $a,b,c$ here for three scalar functions of the parameters.

| Row | Cubic | Row | Cubic |
| --- | --- | --- | --- |
| `033` | $aX^3+bY^3$ | `123` | $3aX^2U$ |
| `303` | $aU^3+cV^3$ | `213` | $3aXU^2$ |
| `330` | $bZ^3+cW^3$ | `132` | $3bY^2Z$ |
| `312` | $3cV^2W$ | `231` | $3bYZ^2$ |
| `321` | $3cVW^2$ | `345` | $\ast UZ^2$ |
| `354` | $\ast U^2Z$ | `435` | $\ast XW^2$ |
| `453` | $\ast YV^2$ | `534` | $\ast X^2W$ |
| `543` | $\ast Y^2V$ | `222`, `444` | zero |

Each star denotes a possibly different unit on the open set
$$
 \Delta=pq(p+1)(q+1)(p+q)(p-1)(q-1)(p-q)\ne0.
$$
On this open set $a,b,c$ are respectively the following three factors times units.

$$
\begin{aligned}
 A_1&=(pq-1)(11pq+7p+7q+11),\\
 A_2&=(p-q^2)(7pq+11p+11q^2+7q),\\
 A_3&=(p^2-q)(11p^2+7pq+7p+11q).
\end{aligned}
$$

The [arc replay](cyclic_veronese_arcs.py) enumerates the possible cubic weights and verifies the table by direct substitution of the six slots and both factors. For example to read $X^2U$ take only the two indicated kernel motions, cancel the quadratic coefficients by pivot columns and read the projected coefficient modulo $X^3,U^2$. The replay verifies the factors symbolically, including the denominators of the pivots. For later generic nonvanishing tests it uses rational evaluation at $(p,q)=(2,3)$ **after** separating the root characters. No vanishing is inferred from this evaluation.

## Dimension over the plane

First fix $p,q$ at their general values. We claim that (1) has only finitely many weighted projective solutions. For $s=t=0$ the nonzero possibilities are the opposite pairs $XY,UV,ZW$, meaning exactly those two coordinates are active. Each pair has a single ratio equation with three simple roots.

For a proposed nonzero right side of the cubic system, enumerate the 64 coordinate supports. A row with one active monomial has to be occupied. A row with none has to be zero. Two active terms may cancel. For each assignment read the supports of $b_S,b_B$. Both are nonempty. Two distinct common rows cannot cancel simultaneously for any ratio $s/t$. For each such pair the replay finds a product of terms of $S,B$ appearing just once modulo sixth powers in the two-by-two determinant. Its coefficient is nonzero, so the determinant is nonzero over the general root field.

The full union of the two row supports admits no cubic support for any assignment. This leaves the axes and at most one ratio per canceled common row. Across the 120 assignments modulo ternary permutations the support test leaves 9 possibilities for $S$, 20 for $B$ and 13 for a cancellation, counting supports separately. For each fixed nonzero right side, set inactive variables to zero. Repeatedly use a row having just one unknown active variable, appearing in a single monomial. Its coefficient is nonzero because other active variables in that monomial are nonzero. This fixes a power of the variable. The replay verifies that this determines all variables up to finite choices in every case. These counts are upper bounds on supports, not counts of lifts.

Choose a linear form in $K$ avoiding all those projective solutions, possible since none has $K=0$. After adjoining that form the weighted initial equations have only the origin as a common zero. The completed quotient has finite length, since its associated graded is a quotient of this finite-dimensional initial system. Thus cutting by the two parameter displacements and the linear form gives dimension zero. The local dimension before cutting is at most three.

Equality already holds in the Fermat fiber. For example allow only $X,Y$ and solve the pivot equations. The only remaining cokernel weight with first entry zero is `033`. Put $Y=Xr$, divide by $X^3$ and solve formally at any simple root of $a+br^3=0$. This gives one more dimension with $p,q$ free. The same construction works for the other opposite pairs. The formal slice removed all presentation motions, so these dimensions are dimensions of embedded curves.

## Formal arcs toward the fixed sextic

Write $d=\operatorname{ord}(s)>0$ with $t=0$ and let $r$ be the minimum order of the six free coordinates. We may extend the DVR. If $3r>d$, including $K=0$, the first term is $b_S$, impossible. The remaining two cases are treated below. The support tests and coefficient comparisons give this partition of the 120 assignments.

| First exclusion used | Assignments |
| --- | ---: |
| Neither leading-order case passes the support tests | 107 |
| Missing weight in a linear term | 6 |
| Incompatible orders in two rows | 1 |
| Incompatible fifth and sixth orders | 1 |
| Cubic coefficient relation | 1 |
| Fourth-order comparison | 4 |

The swap of $x,y$ is not used here since it changes $S$.

### Vertical motions of lower order, $3r<d$

The leading coordinates must be one of the opposite pairs. Take one active coordinate as $h_0$, put $K=h_0 k$, $s=h_0^3 e$ and divide the residual system by $h_0^3$. Now $e$ tends to zero and one coordinate of $k$ is one. At $h_0=e=0$ the five rows of the cubic differential on these normalized variables are

| Leading pair | Pivot rows |
| --- | --- |
| $XY$ | `033 123 132 534 543` |
| $UV$ | `213 303 312 354 453` |
| $ZW$ | `231 321 330 345 435` |

In each case the five-by-five differential is invertible by the cubic table. Solve these rows in $h_0,e$ with $p,q$ free. At $e=0$ the solution stays inside the pair by the Fermat construction above. All off-pivot errors are therefore divisible by $e$. The coefficients after division at $h_0=e=0$ are the off-pivot entries of $b_S$. This requires its entire support in the indicated five rows.

Eight assignments survive. In each there is a pivot row $i^2j$ with nonzero ambient projection, where $i$ belongs to the pair and $j$ is outside it. The normalized $j$ coordinate starts with a nonzero multiple of $e$ at $h_0=0$. The companion row $ij^2$ is off-pivot, has this unique cubic, and has nonzero $e^2$ coefficient there.

For six assignments one can choose this companion row with **no linear term in $e$ at any order in $h_0$**. In the coordinate of the ternary weight common to the pair as zero, no term of $S$ has the companion's entry. Indeed at $e=0$ the whole solution is fixed by scaling that ternary coordinate by a sixth root, with the slot scalings removed. Linearization at it preserves that entry. Equivalently, in a first derivative all additional weights come from the pair, even after implicit elimination. The remaining error is $e^2$ times a unit. In the original assignment the pivot is `123` and the companion is `213`. This is why allowing arbitrarily slow vertical motion still fails.

For the two exceptions the coefficient of $h_0 e$ in an off-pivot row can be computed directly from a velocity term and a kernel vector by the mixed second derivative in the [jet calculation](cyclic-veronese-jets.md#polarized-equations). Here the relevant ambient monomials have surjective blocks. There is no indirect contribution from changing the normalized solution. The off-pivot differential of the cubic vanishes on the pair, and a pure quartic with three weights from the pair and one arbitrary kernel weight cannot reach these particular rows. Their entry in the common zero position is two or four.

* For `042351` the leading pair is $UV$. Both `123` and `321` have nonzero $e^2$ coefficients. Only `123` has a term $h_0e$, from the transported term `110013` times $U$, with nonzero coefficient. Dividing that equation by $e$ forces $\operatorname{ord}(e)=\operatorname{ord}(h_0)$. The other row now has a unique least term.
* For `145032` the pair is $ZW$. The forcing row is `345`. The `354` equation has both terms, with $h_0 e$ from the transported term `122100` times $Z$. Thus in units of $\operatorname{ord}(h_0)$, $s$ has order four, $U$ order two, and the remaining inactive coordinates order at least three. The last bound follows because their normalized derivatives in $e$ at the origin vanish and they vanish identically at $e=0$. Through order six, the least terms in `354` and `303` are respectively

$$
 C_{UUZ} U^2 Z+s\lambda^m L_Z Z,\qquad
 C_{UUU} U^3+s\lambda^m L_U U .
$$

Write $m$ for the transported term `122100`. Here $C_{ijk}$ is a cubic coefficient and $L_i$ the stripped mixed coefficient for $m$ and $i$. The replay enumerates all possible weights through six and verifies $C_{UUU}L_Z\ne C_{UUZ}L_U$. Dividing by the leading $Z,U$ gives incompatible equations. Higher ambient corrections start at order eight.

### Equal orders, $3r=d$

Take $h_0^3=s$ and again put $K=h_0 k$. The leading system is $C(k)+b_S=0$. Only five assignments pass the support test.

For `125340` the only candidate uses $X,Y,W$. The three rows `435 330 534` have active monomials $XW^2,W^3,X^2W$. Thus the square of the first ambient entry must be proportional over $\mathbb C(p,q)$ to the product of the other two. Each entry is a single term. The two root exponents differ modulo six, excluding the equality.

For `025134 025314 125043 125403` the candidate supports are the two triples $XZV$ and $YUW$. In each triple three pure cubes fix the leading values up to roots. Every inactive variable enters two further rows of the cubic differential, with no overlap between the three pairs of rows. In particular the normalized inactive variables are $O(h_0)$. This also follows by solving one row per inactive variable with the active coordinates held free.

Here is the fourth-order comparison used for both triples. Use lower-case $i,j,k'$ for the three variable names in a comparison, with $k'$ inactive.

| Support | $i,j,k'$ | Rows $i^2 k',j^2 k'$ |
| --- | --- | --- |
| $XZV$ | $X,V,W$ | `534 312` |
| $YUW$ | $Y,W,V$ | `543 321` |

Write $I,J$ for the two nonzero normalized leading values, $H$ for the leading coefficient of the normalized inactive coordinate divided by $h_0$. In the first row the only possible pure quartic on the triple is $i^3j$, and the only mixed terms are $j$ times ambient terms $m$ in the row of $i^3$. The replay verifies both assertions, also with $B$ below. Denote the stripped restriction coefficients there by $f_m$ and the actual signed root scales by $d_m$. With $C_i=C_{iii}$, the two successive equations read

$$
 C_i I^3+\sum_m d_m f_m=0,\qquad
 C_{iik'} I^2 H+J\left(D_i I^3+\sum_m d_m L_m\right)=0 .
$$

The second equation is the coefficient one order above the normalized cubic. $D_i$ is the pure quartic coefficient and $L_m$ the mixed one. Substitution gives

$$
 \frac{-H}{IJ}=
 \frac{\sum_m d_m f_m R_i(m)}{\sum_m d_m f_m},
 \qquad
 R_i(m)=\frac{D_i-C_i L_m/f_m}{C_{iik'}} .
$$

The second row requires the same value with $i,j$ exchanged. To reproduce $R_i(m)$ directly, turn on only the two kernel variables and add the stripped ambient term $-(C_i/f_m)i^3 M^m$ in the varying slots. Cancel the lower coefficients by pivot columns, extract $i^3j$ and divide by $C_{iik'}$. After cross multiplication the replay finds a pair $m,n$ with unique residue $m+n$ modulo six and $R_i(m)\ne R_j(n)$ at $(2,3)$. Thus the two equations are incompatible generically, independently of the leading cube root choices.

## Every direction of the plane at the original assignment

The supports of $b_S,b_B$ are respectively `123` and `033 303 330`. When $s,t$ have the same positive order their union fits neither a pivot set of a leading pair nor any possible equal-order cubic image. A higher vertical order is already excluded by the nonzero ambient projection.

If $s$ has smaller order, only the lower-order $XY$ case remains. Set $e=s/h_0^3$ and $f=t/h_0^3=o(e)$. After solving the five rows as above, the residual `303` entry has a unit coefficient of $f$. It has no pure term linear in $e$ at any order in $h_0$ since no term of $S$ has first entry three. Thus $f=O(e^2)$. In `213` the coefficient of $f$ vanishes at the origin, and no pure linear $e$ term occurs. The nonzero $e^2$ term still gives a contradiction.

If $t$ has smaller order, only the equal-order triples remain. Use $h_0^3=t$. The additional term $(s/t)b_S$ affects only `123`. For each inactive variable choose a differential row other than `123`, so the inactive coordinates are still $O(h_0)$. Neither comparison row in the table is `123`, and mixed contributions from $S$ have an extra factor $s/t$. Each side now has a single term. At $(2,3)$ the two pairs of required ratios are

$$
 \left(-\frac{425}{54},\frac{1588}{1197}\right),\qquad
 \left(-\frac1{10},\frac{26659}{15960}\right).
$$

Both disagree. This proves the assertion for nonconstant arcs, including either axis by allowing the other parameter to be zero.

## Special parameters of the original assignment

Here is a further **dimension upper bound**, without a claim about all arcs. On $\Delta\ne0$ the three entries of $b_B$ stay nonzero since each has just one term. The only possible entry of $b_S$ is in `123`. Up to a unit it is
$$
 \lambda_u^3-\frac{p-1}{q-1}\lambda_T^3 .
$$
Multiplying by the other sign and clearing the denominator gives $(p-q)(1-pq)$. Thus a zero on this open set is simple, on $pq=1$, with the appropriate sign of the roots. Whenever all three cubic factors are nonzero, the original assignment's dimension proof works unchanged, since it only needs those supports and nonzero coefficients.

Suppose exactly one factor vanishes, simply. Use the vanishing cubic coefficient $R$ as one local coordinate and fix the other coordinate, leaving a transverse slice. Give $R$ and the six kernel variables order one and $s,t$ order three. It suffices to bound the resulting weighted initial system by dimension two. We include the degree-four initial rows where degree three vanishes. All coefficient functions in the argument are taken at the point unless their variation is explicitly kept. In the table, $XW=YV=UZ=0$ follows from the six unit rows.

* If $R=b$, rows `033 330` and $XW=0$ force $t=X=W=0$. Then `123` gives $s=0$, and $aU^3+cV^3=0$. If $U,V$ are nonzero then $Y=Z=0$, leaving at most two dimensions with $R$. Otherwise only $R,Y,Z$ remain. Row `132` gives $3RY^2Z=0$ at order four. A pure quartic in $Y,Z$ has second entry two instead of three.
* If $R=c$, use `303 330` and $UZ=0$ to obtain $t=U=Z=0$. Again $s=0$. Either $aX^3+bY^3=0$ with both nonzero, forcing $V=W=0$, or only $R,V,W$ remain. Row `312` gives $3RV^2W=0$ by the same weight check in the first entry.
* If $R=a$, rows `033 303` and $YV=0$ force $t=Y=V=0$. Now $bZ^3+cW^3=0$. If the `123` projection of $S$ is nonzero then $s=0$. Either $Z,W$ are nonzero and $X=U=0$, or $Z=W=0$ and `213` gives $3RXU^2=0$. A pure quartic in $X,U$ has third entry two.

It remains to check $R=a$ with the canceling root sign on $pq=1$. Write the first term of the `123` projection as $dR$ with $d\ne0$. If $Z,W$ are nonzero and $X=U=0$, row `123` gives $dRs=0$ in degree four. Indeed a pure quartic in $Z,W$ has third entry zero, and the only mixed term in that row comes from `200112` with $X$. Otherwise $Z=W=0$, and the fourth-order equations in `123 213` are
$$
 dRs+X(3RXU+Ls)=0,\qquad U(3RXU+Ls)=0,
 \qquad
 L=\lambda^{(2,0,0,1,1,2)}
 \frac{2pq+p+q+2}{3(p+1)(q-1)}.
$$
The mixed coefficient is verified in the replay. For $L\ne0$ these cut the four variables to dimension at most two. On $U=0$ the first equation is nonzero as a polynomial. On $U\ne0$ one has $Rs=0$ and $3RXU+Ls=0$.

Thus the total dimension is at most three on $\Delta\ne0$ for the original assignment except possibly at the singular points of $A_1A_2A_3=0$ and the additional canceling-sign points $pq=1,\ p+q=-4$. This exceptional set inside the open chart is finite since the product is square-free. Points with $\Delta=0$ require a different analysis. On the diagonal $p=q$ with $p$ general, the original two trace factors are nonzero. The differential drops to rank 71, losing one rank in each of `024 114 204`. In `114` the cokernel row in the replay is $(0,-1,1)$. The term `200112` has nonzero projection and forces the two plane velocity coefficients to agree. In `033` only the $B$ term `033000` contributes and it forces the second coefficient to vanish. Thus the first-order image on the plane is zero. Ramification at these seeds still needs analysis.

## Replay

From the repository root, with the same dependencies as the [jet replay](cyclic-veronese-jets.md), run

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_veronese_arcs.py
~~~

The two replays use the existing coefficient matrix and the velocity definitions checked against the protected record. The calculation and exposition were developed with OpenAI Codex assistance. They do not produce a certificate or a Lean proof.
