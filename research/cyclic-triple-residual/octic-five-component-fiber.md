# Finite projections for the five-component denominator equations

On proper support `12345`, every certificate has $q_1=0$, $t=q_0\ne0$ and $q_3\ne0$. Use the 64 integral homogeneous quadrics from the [scalar-one graph](octic-five-component-zero-scalar.md). The following are necessary conditions over any characteristic-zero field. They apply to every candidate on this support.

## Three monic equations

Order the 35 coordinate labels as $0,2,3,\ldots,35$. The [replay](octic_five_component_fiber.py) specifies an integral matrix $H$ with 18 columns. Write
$$
 q=Hx+(t,0^{18},y_0,\ldots,y_{15})^T.
$$
The first row of $H$ vanishes and the next 18 rows are a permutation matrix. In particular $q_3=x_{17}$. With $t=1$, fix $y_0,\ldots,y_{13}$. Successively $y_{14},y_{15},q_3$ must satisfy monic equations of degrees **641, 260, 126**. Their coefficients are polynomials in the preceding base coordinates. The determinants below specify these equations exactly, including where the original numerator matrix changes rank.

1. In the 18 hidden variables, order columns by the 1,140 cubics, 64 pivot quadratics, and a list $B$ of the other 107 quadratics, 18 linear terms and 1. Select 1,140 independent rows from the 1,152 products $x_i Q_j$ and append the 64 original quadratic rows. Write the selected matrix as $[C\ D]$ at this column split. The cubic and quadratic diagonal blocks of $C$ depend only on $H$ and are invertible modulo 101. The lower left block is zero. Thus $\det C$ is a nonzero rational constant. The matrix $P=[-C^{-1}D;I]$ reduces each column monomial to a linear combination of $B$ modulo the equations. Reducing cubics and then their multiples shows that $B$ spans every specialized quotient, of length at most 126.
2. Let $U_i$ consist of the rows of $P$ indexed by $x_i b$, in order $b\in B$. At every solution the nonzero evaluation vector $v=(b(x))_{b\in B}$ satisfies $U_i v=x_i v$. Thus $\det(sI-U_{17})$ gives the monic equation for $q_3$. Reduce the 12 remaining cubic rows by $P$ to form $W$. Stack $W$ and all $WU_i$ to form $E$ of size $228\times126$. Its kernel contains $v$. The first 12 rows have weight three and the remainder weight four. The coefficient at column $b$ is homogeneous of degree equal to the row weight minus $\deg b$ in $(t,y)$. A selected maximal minor of $E$ has degree 260 and is nonzero at $t=0,y=e_{15}$ modulo 101. Its pure $y_{15}^{260}$ coefficient is therefore a nonzero constant.
3. Put $z=y_{15}$. Stack $z^j E_i$ for every row and shift of total weight at most six, expanding on the columns $z^j b$ of weight at most six. All solutions give a nonzero kernel vector since the constant column evaluates to one. At $t=0,y_{14}=1,y_0=\cdots=y_{13}=0$, interpolation at five values of $z$ gives the exact specialized entries modulo 1009 since their degrees are at most four. The initial constant pivots are invertible at this prime too. The lifted matrix has rank 650 in size $696\times650$. The selected maximal minor has degree 641 by row weights minus column weights, so its pure $y_{14}^{641}$ coefficient is nonzero. Dividing each selected minor by its constant leading coefficient gives the two monic base equations.

## A projection to nine projective parameters

The optional replay checks two rational projective linear spaces in $\mathbb P^{34}$ containing the $t$ and $q_3$ coordinate axes. It restricts all 64 quadrics and computes these graded quotient dimensions at 101.

| Dimension of linear space | Quotient dimensions starting in degree zero |
| --- | --- |
| 22 | 1, 23, 212, 828, 0 |
| 24 | 1, 25, 261, 1325, 1691, 0 |

The terminal zero lifts to characteristic zero by full rank, so both spaces are disjoint from the complex projective locus of the quadrics. Project from the larger space to $\mathbb P^9$ using the ten linear forms cutting out that space. On each coordinate chart of $\mathbb P^9$, normalize one contrast to one. Every fiber has length at most **3,303**. Indeed its highest-degree equations in the 25 remaining affine variables are the quadrics restricted to the center. Their graded quotient has dimension at most the sum of the second row, which also bounds the filtered fiber quotient. Normalize any recovered denominator by $t$ before applying the scalar-one equations.

## Replay and next test

Generate the two input files as in the [handoff](HANDOFF.md). From the repository root run

~~~sh
d=research/cyclic-triple-residual
OPENBLAS_NUM_THREADS=1 python "$d/octic_five_component_fiber.py" five-component-affine.json five-component-additional.json --output five-component-elimination.json --slices
~~~

The export records the coordinate change, monomial lists and selected rows for all three determinants. The finite projection includes extraneous denominators. The decisive test is to impose all 1,234 ordinary rows with the same numerator, scalar one, and $q_3\ne0$. A reconstructed candidate still needs the original identities and admissibility.
