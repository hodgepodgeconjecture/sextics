# The invariant octic shear plane at five

Let $F$ be the pinned sextic, $A=X_0^3Y_0^3$, and $H=\bar F=\sum Z_i^6$ in the variable order $(X_0,X_1,X_2,Y_0,Y_1,Y_2)$. Consider the projective four-plane of residue denominators
$$
 \bar D=X_1^5(p_0X_2^3+p_1X_0Y_0Y_2+p_2X_0^3)
       +Y_1^5(p_3Y_2^3+p_4Y_0^3).
$$
Every point admits an [ordinary numerator modulo five](octic-fermat-shears.md). **No characteristic-zero invariant octic certificate over any finite unramified extension of $\mathbb Q_5$ has its projectively normalized denominator in this plane upon reduction.** All higher-order corrections may leave the plane. This includes the previously constructed coprime pair.

## The full denominator equations

Use the 36 homogeneous coordinates $q$ consisting of the scalar of $D_*$ and the 35 invariant cubic field coefficients modulo Euler multiples. The 62 necessary ordinary quadrics in these coordinates are obtained over the rationals by eliminating products with numerator syzygies. Thus they hold even when a numerator has poles after the denominator is normalized. To compute an integral row basis at five, pivot on units and divide the entire unpivoted block by five whenever all entries are multiples of five. Begin with 140 digits, track the precision at every division, and retain three final digits. The resulting rows have rank 62 modulo five. Every row to this precision represents an integral 5-adic linear combination in the rational 5-adic row space.

The map from $D_*$ and the 39 cubic fields before Euler reduction to polynomial denominators has rank 40 modulo five. Indeed $D_*$ contributes a nonzero multiple of $X_0^4Y_2^4$, and each cubic times a gradient gives a distinct monomial divisible by a fifth power. This unit minor permits integral recovery of the projectively normalized parameters. The Euler gauge removes four multiples of $F$ by subtracting the corresponding cubic field components. Six is a unit at five. The five displayed shear fields already satisfy this gauge. In the replay's zero-based order their coordinates are $6,12,13,26,30$.

Restricting the integral quadrics **after saturation in the full space** gives precisely the span of
$$
 p_0p_1,\quad (p_0+3p_1)p_2,\quad p_0p_3,\quad p_1p_4,\quad
 p_2p_3,\quad p_2p_4,\quad p_3p_4
$$
modulo five. Their geometric zero set consists of the $p_0,p_4$ line, the $p_1,p_3$ line, and the $p_2$ coordinate point. This restriction holds for every ramification index.

Write the 62-vector of integral quadrics as $Q$, with derivative $J$. At a point $p$ of either line choose arbitrary unramified integral lifts of its two coordinates. An unramified lift through 25 requires $Q(p)/5+J(p)z=0$ in the residue field. The restricted coefficients are divisible by five before evaluating $p$. Project out the columns of both endpoint derivatives so that the test allows every $z$ and every residue field extension. On the $p_0,p_4$ line the projected defects span $p_0p_4,p_4^2$. On the $p_1,p_3$ line they span all three binary quadrics. At the isolated point the defect is outside the image of its derivative. Only $p_0$ remains.

Normalize $q_6=1$ there and write $q=e_6+5(v+Ks)+25z$. In the other 35 coordinates $J$ has rank 16, $v$ is a particular first-digit correction, and $K$ has 19 kernel columns. Modulo 125, divide by 25 and project off the image of $J$ again. The new equations are the projection of
$$
 \frac{Q(e_6)+5Jv}{25}+\frac{JK}{5}s+Q(v+Ks).
$$
Here the last quadratic is evaluated in directions with coordinate 6 equal to zero. Homogenize with $h$ and eliminate all quadratic monomials in $s$ alone. The resulting three-dimensional row space contains $h^2$, contradicting $h=1$ over every residue field extension. This finishes the unramified exclusion.

## The two ordinary identities at finite precision

A separate calculation uses the actual ordinary identities modulo 25. Such truncated solutions need only satisfy the equations at the specified precision. On the chart $p_0=1$, write $(b,c,d,e)=(p_1,p_2,p_3,p_4)$. With arbitrary integral numerator and invariant denominator corrections, every lift requires
$$
 b=d=e=0,\qquad c(c^2-3)=0.
$$
Consequently the pure $p_0$ point is the only candidate on this chart over $\mathbb F_5$. Over its algebraic closure there are two further candidates for the truncated identities. The full characteristic-zero denominator model above gives the stronger obstruction for characteristic-zero lifts.

For the calculation use $G=7F$, $V$ the indicated cubic field, $D=V(G)$ and $N=AV$. This scales the denominator by a unit. Put $B_D(N)=D\operatorname{div}N-N(D)$. A residue numerator can differ from $N$ by any Koszul syzygy $Kk$ on the gradient of $G$, since the fifth powers form a regular sequence. Let $M$ have columns $B_D(K_j)$ followed by the admissible multiples of $G$. Absorb the quotient coefficients into a vector $w$ with $\bar M\bar w=0$. Projection to the source weight covers every numerator for an invariant denominator. For a correction $(\delta,n)$ of the denominator and numerator, the first identity in the residue field is $n(G)=A\delta$.

For each coefficient functional $f$ in the replay, $fM$ is coefficientwise divisible by five, and $f(B_D(n)+B_\delta(N))=0$ modulo five for every basis correction. The possible terms from $w$ in the divided second identity are $(fM/5)\bar w$ and the rows $fB_\delta(K)$ applied to its syzygy coefficients. For each listed multiplier $m$, multiplying these rows by $m$ puts them in the polynomial row module of $\bar M$. The replay verifies membership using multiples of degree at most one. It follows that $m f(B_D(N)/5)=0$ is necessary, including at zeros of $m$.

The first two coefficient functionals give $b=0$ and $4d=0$. A third gives $e(3+2c^2)=0$. At $c=1,-1$ with $b=d=0$, two specialized witnesses give the nonzero constants 4 and 1, respectively. With $e=0$ a final witness gives $c(3+4c^2)=0$. All computations are polynomial identities over the field of five elements.

For the explicit residue pair with $p_0=p_4=1$ and numerator $AV$, a direct ordinary-equation test also excludes a lift modulo $\pi^3$ over every extension of absolute ramification index two. The linearized equations admit 102 tangent directions, whose denominator projections span 15 dimensions. Include the 403-dimensional image of the linearized second equation and every quadratic product between these tangent directions. Their combined span has rank 597. Adjoining the residual $-B_D(N)/5$ raises the rank to 598. Multiplying the residual by the nonzero residue of $5/\pi^2$ preserves this obstruction. Integral representatives of tangent coefficients may be taken in the unramified subring, so errors divisible by five in the first digit contribute only at order $\pi^3$.

## Exactly two geometric residue points at ramification index two

In the **full denominator model**, precisely the $p_0$ and $p_2$ coordinate points of the plane admit jets through $\pi^3$ over the algebraic residue field at absolute ramification index two. In particular the coprime denominator $p_0=p_4=1$ is excluded at this precision independently of its numerator. A jet here means a solution to the 62 necessary denominator equations to the stated precision.

Indeed, let $p$ be an integral lift of a residue point in one of the two lines or at the isolated point. Write $q=p+\pi z+\pi^2 w$. After rescaling $z,w$ over the algebraic residue field to absorb the unit $5/\pi^2$, the two conditions are
$$
 J(p)z=0,\qquad J(p)w+Q(z)+Q(p)/5=0.
$$
The line coefficients and residue variables can first be lifted in the maximal unramified subring. An error divisible by five in the coefficient of $\pi$ disappears modulo $\pi^3$. On the chart $p_0=1,\ p_4=u$, eliminate $w_j$ and the products $z_jz_k$ using the second equation and all coordinate multiples of the first. Constant row combinations give the ideal $(u)$ in the remaining parameter. The chart $p_1=1,\ p_3=u$ gives the unit ideal. At the $p_4$ coordinate point projection off the derivative and tangent products gives a nonzero constant. At the $p_3$ coordinate point, substitute the tangent kernel, project off the derivative, and compute the affine Gröbner basis. It is $[1]$.

The two surviving jets are explicit. Write $e_j$ for the standard vectors of the 36 denominator parameters. In each row the replay checks $q=e_a+\sqrt{5v}\,z+5w$ in all 62 quadrics. Here $\sqrt{5v}$ is a uniformizer in a ramified quadratic extension.

| $a$ | $v$ | $z$ | $w$ |
| --- | ---: | --- | --- |
| 6 | 1 | $e_2$ | $2e_{11}+2e_{13}$ |
| 13 | 2 | $2e_5+2e_{10}+e_{17}+e_{24}+e_{31}$ | $4e_6$ |

Neither specified first digit admits an integral ordinary numerator even modulo $\pi^2$. For the fixed denominator use the exact first-equation lift $AV$ and add all compatible syzygies. The gradient modulo $\pi$ is a unit multiple of the regular sequence of fifth powers, so the same columns span the first-equation corrections at this precision. If $M_0,M_1$ denote the constant and linear terms of the second-equation matrix and $K_0$ spans $\ker M_0$, the divided residual must belong to the column span of $[M_0,M_1K_0]$ in the residue field. In each case adjoining it increases rank. The [joint lifting calculation](octic-shared-shear-lifts.md) excludes every first digit at both points for integral numerators at index two and gives a valuation bound at higher indices. Numerators with poles in this normalization remain open at index two.

## Replay

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_five_adic_model.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_denominator_lifts.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_ramified_shear_plane.py
```
