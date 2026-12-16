# Split three-spaces, a double point and six determinants

Use $(u,v,T,x,y,w)$ and the order-six grading $(2,0,0,3,3,1)$ of the [Pfaffian test](cyclic-pfaffian-dominance.md). Write the [arithmetic plane](cyclic-two-parameter-simplicity.md) as $F=F_0+kS+bB$, so the [protected member](../../data/cyclic-triple-residual/instance.rec) has $(k,b)=(5/7,0)$. In this note a split means a sum of two products of cubics, one pair of grade zero and one of grade three. The three-spaces are projective.

**Results.** For $pd\ne0$ the three-spaces
$$
                       v=pT,\qquad y=dx
$$
with a split restriction of $F$ number **57 on the protected member** and **66 on the geometric generic member of the plane**. Each is isolated even under unrestricted changes of the three-space and of the four cubics, modulo changes of basis preserving their quadratic pairing. Each has one first-order motion and local length two in the rank-four symmetric presentation scheme. These statements do not include coordinate directions.

Six determinant families below dominate the full 92-coefficient family. Their usual minor cycles have zero trace at general presentations. The same vanishing holds on the protected member and on the generic arithmetic plane, even for special presentations giving proper cycles there. A product of two fixed linear forms occurs as a minor, with both hyperplane sections smooth. The determinant argument allows coordinate directions.

## 1. Solving for the split restrictions

Put
$$
 U=u^3,\quad E=uxw,\quad Z=T^3,\quad K=Tx^2,\qquad
 W=w^3,\quad N=uTw,\quad V=T^2x,\quad Y=x^3.
$$
These are the bases for the two grades. Normalize the factors using the unit coefficients of $U^2,W^2$. The terms linear in $U$ and $W$ multiplying the other basis monomials in their grade are unambiguous, so the restriction must be
$$
 (U+k(Z+pdK)/2)^2-(rE+jZ+iK)^2
 +(W-bY/2)^2-(sN+\ell V+tY)^2 .
 \tag{1}
$$
The [replay](cyclic_split_restrictions.py) checks the following equations directly from the pinned polynomial and the second velocity. Put $c=k-b$ and $z=p^3$. First
$$
 s^2=0,\quad r^2=-cd,\quad -2rj-2s\ell=kd+bz,\quad -2ri-2st=kpd^3.
$$
For geometric points set $s=0$. Define
$$
\begin{aligned}
 L&=c(k^2d-2kd-2b)+kd^2(kd+bz),\\
 M&=c(k^2d^2+4b)+k^2d^5,\qquad H=b^2/4-1-d^6,\\
 A&=4cd(z^2+bz+1-k^2/4)-(kd+bz)^2,\\
 D&=32cLH-z M^2 .
\end{aligned}
$$
The remaining equations are
$$
           A=0,\quad \ell^2=pL/(2c),\quad
           2\ell t=p^2 M/(4c),\quad t^2=H .
$$
The last three imply $D=0$, and conversely $D=0$ suffices for them when $H\ne0$. Write $A=a_2 z^2+a_1z+a_0$ and $D=b_1z+b_0$. Take
$$
                 R(d)=a_2b_0^2-a_1b_0 b_1+a_0 b_1^2.
$$
Its degree is 22. At $b=0$ it becomes $4d^3k^7 R_0(d)$ with
$$
 R_0=1024(k-2+d^2)^2(1+d^6)^2
             - k^2d^6(k+d^3)^4((k^2+kd)/4-1).
$$

At $(3,1)$ for $R$, and at $(5/7,0)$ for $R_0$, the degrees are 22 and 19, the polynomials are squarefree, and each is coprime to $d,b_0,b_1,H$. The degree-22 checks persist generically. Consequently all the relevant roots give a unique nonzero $z=-b_0/b_1$, with three different $p$ each. The sign choices for $r,t$ just exchange factors. This proves the counts in both directions.

## 2. The first-order motion is obstructed without imposing symmetry

Use the incidence of three-spaces and rank-at-most-four symmetric tensors on their space of cubics, mapping under multiplication to the restriction of the given $F$. This records (1) without the choice of a frame. At the points in question the four cubics are independent and give rank four. Denote their span by $J$ and the whole space of cubics in the four variables by $V_3$. The tangent along the symmetric tensors is $J\cdot V_3$ in $\operatorname{Sym}^2 V_3$, of dimension $4\cdot20-6=74$. This follows by writing a symmetric matrix with a nonsingular four-by-four block and eliminating the complementary block by the rank condition.

For the derivative after multiplication, take all degree-six polynomial multiples of the four generators. The three-space adds the eight columns
$$
         F_v\,m,\quad F_y\,m,\qquad m=u,T,x,w
$$
restricted to the three-space. The replay uses the generators given by the two centers in (1) and the two subtracted linear combinations divided by $r$ and $t$ respectively. These are defined without square roots. The degree-nine multiples have full rank 220. In degree six the ranks of the generators alone and with the eight columns are at least 74 and 81 respectively. Thus the tangent has dimension at most one, and any nonzero tangent moves the three-space.

Here are details transferring the ranks. The two univariate polynomials above, cleared and made primitive, are irreducible by same-degree reductions modulo 223 and 137 respectively. Irreducibility at $(3,1)$ also proves irreducibility over $\mathbb Q(k,b)$ by the preserved degree and Gauss's lemma. Work modulo 53 at $(p,d)=(26,36)$ and $(8,40)$ respectively. Each is a simple lifted root in $d$, with $b_1,H,c,d,p$ units, and the cube-root equation is separable. Unit minors persist by lifting, also when varying $(k,b)$ near $(3,1)$. Irreducibility in $d$ and the deck transformation on $T$ carry the lower bounds to every root and every choice of $p$. This uses no upper bound inferred from a modular rank.

In the order-six invariant incidence, (1) gives local coordinates after choosing signs. Indeed the two character blocks each have rank two, so no other blocks can be nonzero near the given point. In each block the entries in the row corresponding to the unit square determine the center. The remaining rank-one symmetric tensor is determined by a vector up to sign, locally resolved by the nonzero $r$ or $t$. With $s=0$, one can eliminate $r,j,i,t,\ell$ using unit derivatives. The two residual equations are $A=D=0$ up to units and have invertible derivative in $p,d$ by $b_1\ne0$, simplicity of $R$ and $p\ne0$. Keeping $s$ and solving all equations except $s^2=0$ therefore leaves precisely the local ring $\mathbb C[s]/(s^2)$ over complex points, or the analogous ring over the geometric generic field. In particular the one tangent exists and is invariant.

Finally the action of a finite group in characteristic zero on a complete local ring is trivial if it is trivial on the cotangent space and fixes the coefficient field. Average lifts of generators of the cotangent space to get invariant topological generators. Thus the whole completed incidence at this point is fixed, and the invariant local calculation proves the unrestricted one. In particular this tangent cannot be used as a genuine curve motion. This is a local conclusion in the specified incidence.

## 3. Smoothness of a fixed divisor

For every root of $R_0$ at $k=5/7$, the hyperplane $y=dx$ cuts the protected hypersurface smoothly. Extend the five-adic valuation to the roots, normalized by $\nu(5)=1$. If $\nu(d)<0$, use $x=y/d$, with smooth Fermat reduction. For integral $d$ the only bad reduction could have $1+d^6$ nonunit. In that case $d$ is a unit and $d^2-2$ is also a unit since $d^2=2$ would give $d^6=3$ in characteristic five. The equation $R_0=0$ forces $\nu(1+d^6)=1$.

A singular point would reduce to the $x$-axis. Normalize $x=1$. Each of the other four coordinates has valuation at least $1/5$ by its partial derivative, since every mixed coefficient is divisible by five. Their sixth powers and every mixed term have valuation strictly above one. The equation cannot cancel $1+d^6$.

The same smoothness conclusion holds at every root of $R$ over the generic plane. Homogenize $R$ to degree 22 in the ratio $d$. The incidence of a root and a singular point of the corresponding hyperplane section is closed and projects properly to the coefficient plane. At the protected point the only extra roots are at $d=0$, also smooth. The four coordinate choices of $[v:T]$ or $[x:y]$ always give smooth hyperplane sections on the two members under consideration by Fermat reduction and openness.

## 4. A minor and the trace

For a $3\times3$ homogeneous row-and-column graded matrix $M$ consider $F=\det M+Q_1S_1+Q_2S_2$. On $X$ cut by one factor from each product to obtain a surface $Y$. Use the curve cycle obtained by imposing all maximal minors of the two rows or two columns left after a deletion. Assume the surface and the curve cuts have expected dimensions and use the entire cycle. Work over a family fixing $X$, shrinking the parameter open as needed.

Suppose a two-by-two minor is the product, up to a nonzero moving scalar, of two **fixed** linear forms with smooth hyperplane sections on $X$. Repetition is allowed. The curve has zero two-form trace for every $(3,1)$ input. Indeed, remove the two fixed sections. On the remaining part of $Y$ the matrix has rank two and the specified two-by-two block is invertible. The left and right kernel lines each have a nowhere-zero distinguished coordinate up to homogeneous twist. The maximal minors after any deletion therefore cut the zero of a single kernel coordinate, a section of a hyperplane power. Equivalently, on this open all minors in the deletion are multiples of one of them, since the cofactor matrix has rank one with a unit entry. The chosen homogeneous cofactor cuts the same divisor there, or the deletion locus is empty.

In a family the resulting cycle on the open is rationally equivalent to the corresponding hyperplane multiple of the surface, by the divisor of the ratio of sections. The surface is an ambient complete intersection on $X$. This multiple has zero trace by the projection formula. Differences supported in the fixed hyperplane sections also have zero trace by the [fixed-factor argument](cyclic-pfaffian-dominance.md#consequences-for-curve-families). One can use the identity over the parameter function field and spread it after shrinking. Cycles over the omitted parameter locus do not contribute to a holomorphic two-form on the open. This argument concerns the cycle of the deletion, with multiplicities.

## 5. Six dominant examples

A row of this table specifies row degrees, column degrees, three row labels followed by three column labels, and the two degree/grade pairs. Add degrees and labels for the matrix entries. Nonpositive degrees give zeros. Complete each product to degree six and grade zero. Use $C=((3,0),(3,3))$.

| Rows | Columns | Labels | Products |
|---|---|---|---|
| $(0,2,2)$ | $(-1,1,2)$ | 014520 or 025410 | $C$ |
| $(0,3,3)$ | $(-2,1,1)$ | 045201 | $C$ or $((2,0),(3,0))$ |
| $(0,3,3)$ | $(-2,1,1)$ | 045423 | $C$ or $((2,0),(3,3))$ |

The [replay](cyclic_split_restrictions.py) computes a rank-92 differential for each, proving dominance. In the first row the matrix has shape
$$
          \begin{pmatrix}0&e&H_2\\ a&C_3&G_4\\ b'&D_3&J_4\end{pmatrix},
$$
where $e$ is a multiple of $u$ or $w$ respectively, and $a,b'$ are linear in $v,T$ and in $x,y$ respectively. On $a=b'=0$ one has a split restriction.

**General presentations.** For general $F$ in the full family, only finitely many pairs of these projective linear forms give split restrictions. Indeed at fixed ratios there are 16 restricted coefficients and each of the two cubic systems has dimension four. The two products give at most 14 parameters after their independent scalings. Restriction is surjective by taking linear coordinates in each pair. Over the two ratios the incidence closure is irreducible of dimension at most $92-16+14+2=92$ by the product parametrization and the linear kernel of restriction. Dominance forces equality and generic finiteness. Smoothness of both hyperplane sections holds on a nonempty open of this incidence, as witnessed by Fermat on $v=x=0$ using the products $u^6+T^6$ and $y^6+w^6$. Thus the two ratios are fixed along an irreducible fiber component and both sections are smooth. Either $ea$ or $eb'$ gives the required minor.

**Protected and generic arithmetic members.** For non-coordinate ratios, Section 1 fixes the pair on each irreducible family and Section 3 supplies the smooth section $b'=0$. If one ratio is coordinate, use that fixed smooth hyperplane instead. Neither $a$ nor $b'$ can be identically zero in a presentation. Otherwise a single linear section would have a split by the two products. A coordinate section is smooth and cannot be a sum of two products in $\mathbb P^4$. A non-coordinate section would give splits for every value of the other ratio, contradicting Section 1.

Also $e$ cannot vanish identically. Otherwise the determinant is $H_2(aD_3-b'C_3)$, in the third power of $(v,T,x,y)$ since $H_2$ is a grade-zero quadric. In the two products compare the terms of degrees zero, one and two in these four variables. The coefficients of $u^6,w^6$ are one and there are no $u^4w$ or $uw^4$ times linear forms. The coefficient of $u^2w^2$ must thus be a negative square of a linear form in $x,y$ plus a negative square of one in $v,T$ by the same completion as in (1). It cannot equal $(k-b)xy$.

**Last two rows.** Both the first row and first column, apart from the initial zero, have a multiple of the same coordinate $e=w$ or $e=u$ respectively, and a linear form in $v,T$ or $x,y$ respectively. The two multiples of $e$ give the minor $e^2$ up to scalar. They are nonzero at general presentations. On the protected and generic arithmetic members, losing one makes the determinant divisible by the other linear form in its row or column. For products $C$ this would give the impossible single-section split just discussed. For the other products it would lose the pure sixth power of $e$, which neither product can supply.

All these vanishings follow from Section 4. The hypotheses allow a singular determinantal surface when the indicated cuts are proper. They do not cover individual chosen components of the deletion cycle with no suitable cycle identity.

## Verification

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_split_restrictions.py
~~~

The two split counts, prime reductions, four ranks for each motion calculation and all six dominance witnesses are exact finite checks. The conclusions using them are mathematical arguments awaiting review. The calculation gives no Lean certificate.
