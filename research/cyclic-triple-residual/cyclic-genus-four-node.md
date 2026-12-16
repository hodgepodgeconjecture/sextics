# Nonzero protected pairing at an ordinary crossing on the six-term line

Write $F(s)=F_-+sE$ as in the [six-term line calculation](cyclic-complete-smoothing.md), where $E=uT^3yw$ and all five other mixed coefficients equal $5/7$. Set $A=u^3x^3$, and use $\gamma$ with exponents $(1,0,0,0,0,-1)$ modulo three. The [binary pairing test](cyclic-character-indices.md#computing-all-three-tests-with-binary-forms) leads to the following example.

**Result.** There is an algebraic $s_0$ and a smooth degree-twelve genus-four curve $C\subset V(F(s_0))$ with two independent tangent directions of actual curve branches pairing nontrivially against $A$. At a place over five,
$$
 7s_0\equiv 20\pmod {25},\qquad 7(5/7)=5 .
$$
Thus $s_0\ne0,5/7$. The full completed local Hilbert ring at $C$ over $\mathbb C$ is
$$
 \mathbb C[[p,q,r]]/(pq,r^2).
$$
The two directions come from different branches of a one-dimensional reduced germ. This distinction matters for support. The alternating trace on the tangent space can be nonzero while the two-form pulls back to zero on each smooth branch. There is no two-parameter family through this curve on that fiber.

## A critical point in binary forms

Over $\mathbb P^1_{a,b}$ take $z^3=D$, with $z$ of degree two. Use the map
$$
 [z^2U:V:P:X_1:Y:zL]
$$
with $U$ constant, $L$ quadratic and $V,P,X_1,Y$ quartics. Write $c=7s$ and let $G$ be the 25 coefficients of $7F(s)$ after substitution and reduction of $z^3$. Let $J$ denote the $25\times31$ differential with respect to the seven forms at fixed $c$, in the order $V,P,X_1,Y,L,U,D$.

Here is the residue point for the [replay](cyclic_genus_four_node.py) modulo five. Coefficients increase in $b$-degree.

| Form | Coefficients |
|---|---|
| $V$ | $(2,0,0,1,2)$ |
| $P$ | $(3,0,0,1,3)$ |
| $X_1$ | $(1,2,2,0,4)$ |
| $Y$ | $(1,3,2,0,4)$ |
| $L$ | $(1,0,3)$ |
| $U$ | $(1)$ |
| $D$ | $(0,1,0,0,0,1,0)$ |

One way to find the point is to use the Frobenius identity at five. For a quartic $B$ with coefficient row $b$, the coefficient of $b_{\rm var}^{5i+j}$ after dehomogenizing $B^6$ in the second variable is $b_i b_j$. Reshape the 25 coefficients of $-D^4U^6-D^2L^6$ into a five-by-five matrix this way. Look for a symmetric matrix factored as the Gram matrix of four rows. The replay needs only the displayed witness.

At this reduction $G=0$ for $c=0$, $\operatorname{rank}J=24$, and the twisted matrix has rank 22 on 24 columns. The unique left kernel vector with first coordinate one evaluates to two on $A$ and four on $E$ modulo five. The source has good reduction because $D=a^5b+ab^5$ has simple roots. The map at five fails immersion where $D$ and $L$ vanish together. All computations at five are in the parameter chart. We prove embedding on the lift before applying the geometric test.

### The square system

Fix $U=1$ and coefficients $0,1,5,6$ of $D$ at their displayed values. These are local frame choices. The two scalings of the section list and of $z$, together with projective line changes, account for five parameters. Equivalently use $\mathrm{GL}_2$ on $a,b$ and the common section scale. At five the four variations of $D$ from the linear changes are independent in $a^6,a^5b,ab^5,b^6$ by its two derivatives. The remaining scalar changes $U$. These choices stay transverse on the lift.

Use the first 24 rows and first 24 columns of the sliced $25\times26$ matrix as pivots. The replay checks that the determinant is a unit. After elimination, let $H$ be the last row in the remaining two columns. Solve
$$
 G=0,\qquad H=0
$$
in the 26 slice coordinates and $c$. The two entries of $H$ are the derivatives of the last residual coefficient after solving the first 24 equations with $c$ fixed. The Hessian of that coefficient in the two free coordinates is $\operatorname{diag}(3,4)$ modulo five. The derivative in $c$ is a unit since the $E$ column raises rank. The full 27-row differential has rank 27. For the rational functions in this system the replay obtains the exact derivative modulo five by changing a coordinate by five, taking the difference modulo 25 and dividing by five. All denominators are units.

The critical system lifts uniquely at the given residue point by Hensel's lemma. Its solution is algebraic by the nonsingular square differential. The first correction gives $c=20\bmod25$. The ambient hypersurface is smooth by Fermat reduction.

### Embedding and trace

The four quartics give a projection of the rational normal quartic in $\mathbb P^4$ from a point $h=(h_0,\ldots,h_4)$. The matrix $(h_{i+j})_{0\le i,j\le2}$ has rank three at five, hence also on lifting. Points on a secant have rank at most two by the two rank-one evaluation vectors, and this persists on tangent lines by closure. Thus the quartics embed the base. Away from $D=0$, $z^2$ separates the sheets. At the lift, in the variable $b/a$, the remainder of $D$ modulo $L$ is the constant 20 modulo 25. All roots of $L$ are integral since its leading coefficient is a unit. At each of them $D$ has valuation exactly one, so $zL$ detects the tangent at every branch point. This proves embedding. Riemann–Hurwitz gives genus four, and the map has degree twelve.

In characteristic zero the rank of $J$ is exactly 24 by the critical equations and transversality of the slice. The twisted rank is at least 22 by the minor at five and at most 22 by the two sections of the twisted frame bundle in the [binary test](cyclic-character-indices.md#computing-all-three-tests-with-binary-forms). The $A$ column raises the ordinary rank to 25. Thus the invariant normal bundle on the quotient splits as $(0,0,-2)$ and its two sections have nonzero alternating trace on $A$. The Hessian remains nondegenerate. The formal Morse lemma gives an ordinary node $pq=0$ for the sliced incidence at fixed $c$. Its two branch tangents are independent, so their pairing is nonzero.

## Checking the entire Hilbert germ

Use the [canonical chart including the Picard variables](cyclic-genus-four.md#a-chart-covering-all-embedded-deformations). The canonical coordinates are now $a^2,b^2,m=ab,z$ with weights $(0,0,0,2)$ modulo three. The canonical equations are the conic relation $m^2=a^2 b^2$ and the cubic $z^3=D$ written with $m$-exponent below two. Invariant deformations of the conic are removed by linear changes of its three coordinates, since the conic is smooth. The invariant cubic then has exactly the binary sextic parameters above. There are no invariant Picard variables. The invariant sections are precisely the indicated binary slots, and the remaining frame choices give the five directions removed above. Thus the sliced binary incidence describes the entire $\gamma$-fixed Hilbert germ.

For completeness, here are all three linear blocks with shifts expressed for $\gamma$ (not for its inverse).

| Shift | Rows | Columns | Frame and scalar | Rank at five | Rank on the lift |
|---|---:|---:|---:|---:|---:|
| 0 | 25 | 36 | 10 | 24 | 24 |
| 1 | 21 | 19 | 3 | 16 | 16 |
| 2 | 23 | 27 | 3 | 20 | 23 |

The shift-one upper bound is attained at five. For shift two let $M$ be the matrix modulo 25, and $P,Q$ row bases of the left and right kernels modulo five. The replay computes $\operatorname{rank}((PMQ^\top)/5\bmod5)=3$. Indeed after removing twenty unit pivots this computes the residual block divided by five up to invertible basis changes. The matrix therefore attains full row rank in characteristic zero. Moreover the vectors in the right kernel annihilated by this divided block are exactly the reductions of the characteristic-zero integral kernel, since the divided block has full row rank. Removing the three variations of the conic leaves one such tangent. Its Picard coordinate is nonzero.

To check its square, use a representative with fixed conic and $z^3=D+\epsilon h$. Let $R_i$ take the order-$i$ coefficient of reduction in these equations. The replay expands powers of $D+\epsilon h$ and reduces again when $h$ produces another power of $z^3$. With Picard parameter $\rho$ and original section $f$, split the first overlap $R_0(\rho f)$ and add the global first correction as in the canonical chart. Writing the result as $\psi_a,\psi_b$, the second overlap is
$$
 R_1(\rho f)+R_0(\rho\psi_a+\rho^2 f/2).
$$
Write its split as $\eta_a,\eta_b$. The Hessian of the ambient Fermat equation at five is zero. On each chart the second error is
$$
 R_2(7F(\phi))+R_1\Big(2\sum_i\phi_i^5\psi_i\Big)
               +R_0\Big(2\sum_i\phi_i^5\eta_i\Big).
$$
Both charts give the same column, raising shift-one rank from 16 to 17. This persists on the lift since the shift-one rank stays 16.

After equivariant elimination there are two shift-zero variables and one variable $r$ of shift two. Every residual shift-one equation is divisible by $r^2$, and one has a unit coefficient there. The remaining invariant equation reduces modulo $r^2$ to its restriction at $r=0$, the ordinary node above. This proves the claimed completed ring. In particular even motions breaking the order-three symmetry do not give a surface through this point.

Run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_genus_four_node.py
~~~
