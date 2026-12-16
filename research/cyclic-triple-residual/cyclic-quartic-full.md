# Full rank without the exchange assumption

**Theorem.** Use the [marked pair chart](cyclic-quartic-double-unitary.md#two-deformation-problems) on the fixed sextic. In the initial characteristic-five fiber suppose

* $z^2=Z$ is a smooth double cover of the parameter line, $K$ is the pullback of $\mathcal O(1)$ and the weight-one line bundle is $3K$.
* $Z$ and the nonzero binary quartic $B$ have coefficients in $\mathbb F_5$.
* The four sections $X=(v,T,x,y)^t=P+c z$ have rank four, with $c\ne0$ and coefficients in $\mathbb F_{25}$.

There is no characteristic-zero lift of **even one** such marked map through this chart. Arbitrary ramification and changes of the cover, sections and line bundle are allowed. The reflection can move the marking cubic $T^3+vxy$. This removes the last hypothesis of the [exchange test](cyclic-quartic-exchanges.md).

The new candidates are genuine finite-precision phenomena. Among 60 normalized cancellations of the first odd obstruction, 20 solve the full equations modulo 25. Every one requires line-bundle motion. A second odd obstruction rules them all out modulo 125. The same conclusion holds over ramified extensions by the injectivity argument in Section 4.

## 1. Reduction to a finite list of frames

Put $R=stB$, $d=s^2-t^2$, $D=(st)^2(s^2+t^2)$ and $\ell=T^3+vxy$. We use
$$
 dH=\ell,\qquad
 E=7\left(\sum X_i^6-DB^3\right)
   +5\left(vT^3xy+R(vy^3+T^3y)+R^2xy\right)
   +\frac{25}{7}(st)^2H^2=0.                                      \tag{1}
$$
The odd part of the second equation modulo five gives orthogonality of the span of the coefficient vectors of $P$ to $c$ in both orders for $\langle a,b\rangle=a^{[5]t}b$, by the [independence of the two cross blocks](cyclic-quartic-odd.md#two-coefficient-filters). Since $c\ne0$ and the total rank is four, that span is three-dimensional and $c$ is nonisotropic.

Scale $B$ to have first nonzero coefficient one, using a square root in the quadratic field on $X$. Rescale the odd generator so $\langle c,c\rangle=3$. This preserves the field condition on $Z$ since cubing permutes $\mathbb F_5^\times$ and each element of this group is a square in $\mathbb F_{25}$. For example to divide $c$ by $u$ choose $u^2$ in the prime field with $(u^2)^3=\langle c,c\rangle/3$.

The coefficients of $DB^3-3Z^3$ at indices $5i+j$ form a symmetric rank-three matrix $G$, and the other three coefficients vanish. Here $0\le i,j\le3$ and indices mean $t$-degrees on $s=1$. The [earlier enumeration](cyclic-quartic-exchanges.md#2-enumeration-of-the-reduced-presentations) gives exactly 30 possibilities. Choose three cubics $K_1,K_2,K_3$ with coefficient matrix $K_0$ such that $K_0^{[5]t}K_0=G$. For the rest of this note $K_i$ are sections, distinct from the line bundle $K$ above. Every solution is
$$
 X=M(K_1,K_2,K_3)^t+c z,\qquad
 [M,c]^{[5]t}[M,c]=\operatorname{diag}(1,1,1,3).
$$
Indeed the coefficient matrix of $P$ has the same kernel as $G$ and the same Gram matrix as $K_0$. This gives the isometry $M$ uniquely.

Interchanging $s,t$ and negating $t$ reduce the 30 data to 12. On interchange take $H\mapsto-H$ in addition to substitution. On negating $t$ also negate $x,y$ to compensate for the sign of $R$. These preserve (1). Renormalize $B$ after substitution by a constant scale with square $u$ and replace the odd generator by the same scale times itself. On the two binary forms this multiplies both by $u$, leaving the norm of $c$ unchanged.

### Enumeration at the marks

Use the even vectors $K_\pm=(K_i(1,\pm1))_i$ to start a basis of the even three-space. They are nonzero and independent except at one representative, where $K_+=K_-$ and $Z(1,1)=Z(1,-1)$. Complete the basis and retain its Gram matrix. For each $c$ of norm three enumerate each required marked vector $a=M K_\pm$ in $c^\perp$ of the prescribed norm. Require
$$
  \ell(a+c z)=0\qquad\text{in }\mathbb F_{25}[z]/(z^2-Z(1,\pm1)).
$$
This enforces both coefficients even at a branch point. Enforce the mutual pairing, independence and the remaining Gram data. Each new vector is found by elementary linear equations for its pairings with the preceding vectors and a final norm test. This also handles an independent pair with singular Gram matrix. At coincident vectors enumerate the next vector freely subject to the Gram conditions.

For efficiency quotient by the 216 diagonal phases $(\rho_v,\rho_T,\rho_x,\rho_y)$ with $\rho_i^6=1$ and $\rho_v\rho_x\rho_y=\rho_T^3$. The action is free on the frame. Take the least $c$ in each orbit, then the least remaining columns under its stabilizer. There are 406 choices of $c$ after this step. The phases preserve the marks. At higher precision, lift them to sixth roots of unity, so the effect on the middle term in (1) is exactly
$$
 vT^3xy+R(\alpha vy^3+\beta T^3y)+(\beta^3/\alpha) R^2xy,\qquad
 \alpha=\rho_v\rho_y^3,\quad\beta=\rho_T^3\rho_y .                 \tag{2}
$$
The square of $H$ is unchanged. Every pair $\alpha,\beta\in\mu_6$ occurs. Thus we test all 36 possibilities, absorbing the sign in the first equation into $H$.

## 2. Coordinates allowing the bundle to move

We work locally after fixing the two presentation scales. The 23 even coordinates are the coefficients of the three cubics, the sextic $Z$ and the quartic $B$ with its normalization. The eleven odd coordinates consist of three constants added times $z$ to the three cubics, a binary cubic added to the difference row $z$, a binary linear form times $z$ added to $B$, and two Picard coordinates. The coefficient of $z$ in the difference row stays one. Lift $[M,c]$ as a constant invertible matrix, with no requirement that its lift be unitary. Even and odd here refer to the deck involution combined with reflection of the difference row, for the unmarked reduced equation only.

The section bundles have vanishing $H^1$, and the double-cover and Picard coordinates give a smooth ambient presentation as in the [moving-divisor computation](cyclic-quartic-radical.md#all-the-unmarked-motions-in-the-symmetric-case). The two Picard directions are represented by $z/t,z/t^2$ on $s=1$. The first row of (1) merely requires the four coefficients at the marks to vanish, after which $H$ is determined by division. Locally on the finite chart $H$ is a polynomial in $t,z$ modulo $z^2-Z$. In computations off the marking locus one can use the quotient in ordinary division by $d$, ignoring the remainder. This gives a regular extension of the needed coefficients order by order. Only the initial $H$ occurs in the second obstruction.

For explicit gluing let $\theta=z(p_1/t+p_2/t^2)$ with $p_i$ the Picard parameters, and let $[\,]_+$ take nonnegative powers of $t$ in both coefficients after reducing $z^2$. For any of the free sections $Y$ of weight $w=1,2$ put
$$
 C=[w\theta Y]_+,\qquad
 Y_{\rm fin}=Y+C+[w\theta C-(w\theta)^2 Y/2]_+.                 \tag{3}
$$
Through quadratic order in $p_1,p_2$, multiplying $Y_{\rm fin}$ by $1-w\theta+(w\theta)^2/2$ gives $Y$ plus negative powers. These extend on the infinity chart with the required twists. This constructs the lifts for a gluing unit with the prescribed linear and quadratic terms. One can use $1+\theta+\theta^2/2$ itself near the origin as a formal unit. Higher corrections are obtained in the same way by removing the nonnegative part of each new error. The two independent first-order classes supply coordinates on the smooth Picard germ. This uses only division by two in (3).

Write $J$ for the even derivative before the scale row, and $O$ for the odd derivative, including the factor seven. Apart from this unit the untwisted row is
$$
 (K_1^5,K_2^5,K_3^5,4Z^2,2DB^2).
$$
For $O$ twist it by $-3$ and add the two Euler columns from (3) as in the [odd differential](cyclic-quartic-exchanges.md#3-why-the-first-divided-condition-holds-at-singular-points). The four twisted $Z$ coefficients equal twice the change of the difference row. For all 30 pairs $J$ has rank 19, still surjective upon fixing the scale, and $O$ has rank 11 in 16 rows. In particular the unmarked even space has four motions. For reporting, the enumerator computes the rank $r$ of the four marking conditions on those motions. No rank is discarded.

## 3. The first divided test

For a lift to a DVR let $e$ be the valuation of five. The odd coordinates are zero modulo five, including all orders strictly below $e$. Otherwise the first nonzero odd displacement would be in the kernel of $O$, since at zero odd coordinates the odd part of $E$ vanishes identically modulo five for arbitrary even coordinates.

Replace the eleven odd coordinates by $5u$ and divide the odd part of $E$ by five. This is an integral operation on the local equations. At the given residue point the divided equation is
$$
 O u + E_{\rm odd}(0)/5=0\pmod5 .                              \tag{4}
$$
The argument zero here refers to the odd coordinates. Thus $u$ modulo the uniformizer is unique if it exists. The polynomial in $t$ for the constant error has degree at most 15, so the [enumerator](cyclic_quartic_full.cpp) evaluates at 16 distinct elements of $\mathbb F_{25}$ lifted to $(\mathbb Z/25)[\lambda]/(\lambda^2-3)$. In each row with even part $a$ and odd coefficient $b$ the odd coefficient of its sixth power is $ab(6a^4+20a^2b^2 Z+6 b^4 Z^2)$. Form the sum before dividing. Different constant lifts of the frame or of the cubics change this error only by an image of $O$, by the original differential. The five tests are the dual rows for $O$ composed with inverse evaluation.

| Mark rank $r$ | Frames up to phases | Phase choices passing (4) | Full tests passing modulo 25 without ramification |
|---|---:|---:|---:|
| 0 | 12 | 0 | 0 |
| 1 | 4,812 | 8 | 0 |
| 2 | 97,800 | 32 | 0 |
| 3 | 88,848 | 0 | 0 |
| 4 | 1,155,228 | 20 | 20 |
| Total | 1,346,700 | 60 | 20 |

These are counts over the 12 representatives, with 48,481,200 tests of (2). The only pairs contributing to (4) are $(1020203,10102)$ with 28 hits, $(3030304,10001)$ with 24 and $(3131212,10004)$ with eight. Strings denote coefficients of $Z,B$ in ascending $t$-degree. The last column uses the four mark rows on the affine space of first even corrections. It is **not** used to discard ramified lifts.

## 4. The second divided test and ramification

At each of the 60 hits, work with the 19 even coefficients of $E$ and the 16 odd coefficients of $E/5$ in the rescaled coordinates. These functions are necessary on the marking locus. They have 34 variables after both scale choices. The differential of the even block is $J$ and zero on $u$. The divided odd block has derivative $O$ on $u$. Consequently the full differential is injective exactly when the remaining matrix from $\ker J$ after scaling to $\operatorname{coker}O$ has rank four.

The [driver](cyclic_quartic_full.py) calculates both this matrix and the inhomogeneous column as follows.

1. Solve (4) by coefficient arithmetic. In all 60 solutions the two Picard coordinates are not both zero. Pick an even correction $v_0$ solving the even equation modulo 25, and a basis $v_1,\ldots,v_4$ of the even kernel after scaling.
2. Evaluate (1) using the lifted even coordinates plus $5v$, the odd coordinates $5u$, and (3). Lift the two phases by raising any representatives to the 25th power modulo 125. The last coefficient $25/7$ can be taken as $75$. Check the even and odd equations modulo 25, and project the odd coefficients divided by 25 onto the five dual rows for $O$. Call this answer $b(v)$. It suffices to use any representatives for $u$ as a change by five affects only the image of $O$.
3. Put $b_0=b(v_0)$ and use the columns $b(v_0+v_i)-b_0$ for a matrix $L$. This is first-order Taylor expansion of the **rescaled** equations. The even increment in the divided odd block is linear at this order. As an additional check the replay tests the sum of all four increments.

For every hit the two ranks over $\mathbb F_{25}$ are
$$
 \operatorname{rank}L=4,\qquad \operatorname{rank}[L\mid b_0]=5.
$$
In the rescaled system the first equality gives injectivity of the full differential. Any departure from a fixed unramified representative of the residue values of the even coordinates and $u$ at order strictly below $e$ would be in its kernel, since the representative already solves the rescaled system modulo five. Therefore the departure is divisible by five, even over a ramified base. At order $e$ the even rows force the change divided by five to lie in $v_0+\langle v_1,\ldots,v_4\rangle$. The divided odd rows require $b_0$ to lie in the column space of $L$, contrary to the second equality. Extending the residue field preserves both ranks. Only precision through order $2e$ of the original equations was used.

## Replay and scope

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_full.py"
~~~

Use the Python dependencies from the preceding checks and a C++17 compiler. The replay uses the unchanged instance record. The argument is mathematical, with finite checks and no Lean formalization. It leaves open lower rank, other fields of definition, other initial bundles, singular reductions and more general ways of finding a supported relation.
