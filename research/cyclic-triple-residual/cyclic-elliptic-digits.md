# Varying all integral corrections at the two marked points

**Result.** Both points in [the branch calculation](cyclic-elliptic-branch.md#3-one-further-digit-and-a-dimension-check) admit coefficient solutions through $5^7$ for the fixed sextic. **Neither admits one through $5^8=390625$ with the divided coordinates fixed only modulo 5.** All the later digits are free in this test. The result holds over any extension of valuation rings, where congruence modulo 5 means valuation at least one for the difference, with $v(5)=1$.

This includes arbitrary unramified coefficient lifts with those reductions, even after residue extension. It leaves open changes of positive valuation below one in the initial divided coordinates. A separate [dimension argument](cyclic-elliptic-compatibility.md) handles ramification for the question of two motions.

## 1. Eliminate the unit pivots

Use the six rows $u,q,v,A,B,C$ of the [divided equation](cyclic-elliptic-drop.md#1-the-rank-three-equation), each in the basis of the branch calculation. Append the four coefficients of $H$ in ascending order. Write $w_0$ for the representatives in $\{0,1,2,3,4\}$ of these forty entries at the given point. Keep entries $29,37,38,39$ fixed at these representatives, starting the count at zero.

This removes the common scale and three presentation choices. Indeed infinitesimal affine changes of $x$ and a rescaling of $Y$ act on $(h_1,h_2,h_3)$ with determinant a unit times $h_3(3h_1h_3-h_2^2)$, nonzero at both points. These choices lift by the implicit function theorem. If the resulting marked bundle changes, translation of the elliptic curve identifies the two degree-six bundles by division by six in the formal group, with the identity as initial translation. All section rows undergo the same basis change, congruent to the identity modulo 5. This also holds for the divided rows by linearity. Entry 29 is the last coefficient of $B$ and is a unit, so scale fixes it. These normalizations preserve the precision of the equations.

Multiply $\Phi=7F_*/5$ by $r^6$ as before and reduce modulo $Y^2-H$. Write $E$ for the resulting 54 coefficients. The simple square roots at the three marked finite points vary integrally. The formulas therefore have integral power series at $w_0$, including the division by five by the exact identity for $\Phi$.

Reduce the $54\times40$ derivative modulo five. Row reduction gives a matrix $I$ of 30 pivot functionals, padded by zeros on nonpivot indices, and a matrix $J$ of 24 remaining functionals. Lift the entries of these matrices to integers between 0 and 4. For the six free entries use $w_j=(w_0)_j+5z_k$ in this order.

| $m$ | Indices in $w$ |
|---|---|
| 2 | $22,23,26,27,28,36$ |
| 3 | $22,25,26,27,28,36$ |

The system $IE=0$ uniquely determines the 30 pivot entries near the point. Its integral implicit solution before scaling the free increments follows by first lifting at zero increments and then using the unit minor. We need $R(z)=JE(w(z))=0\bmod 5^7$. Even for a solution only modulo $5^7$ of the divided system, the pivot coordinates must agree with the implicit solution to that precision.

## 2. A polynomial test over every residue extension

The coefficient of $z^\nu$ in $R$ is divisible by $5^{|\nu|}$. It suffices to recover degrees at most six. The [replay](cyclic_elliptic_digits.py) evaluates the implicit solution at the 924 integer tuples $\nu\ge0$ with $|\nu|\le6$, using precision $5^8$ for $R$. It takes successive forward differences, divides by $\prod \nu_i!$ and converts the falling factorials to ordinary powers. The factorials cost at most one digit. Terms of degree seven and higher do not contaminate this interpolation modulo $5^7$, since conversion of monomials to falling factorials has integer coefficients in every degree. Thus this is a coefficient computation, valid even over rings where five is a power of the uniformizer.

All coefficients through this precision are divisible by $5^4$. The quotient $P=R/5^4$ modulo 125 has degree at most four. We need $P(z)=0\bmod125$. Use descending degree unit pivots on its coefficient rows. Retain the pivot rows and divide the remaining rows by five after checking coefficientwise divisibility. Decrease the common precision by one digit and repeat. This only takes necessary consequences of the equations.

At the last level, take a Gröbner basis over $\mathbb F_5$. In both cases it gives $z_i=L_i(s,t)$ modulo 5 for $0\le i<4$, with $s=z_4,t=z_5$.

| $m$ | Ranks in order | $(L_0,L_1,L_2,L_3)$ |
|---|---|---|
| 2 | $3,9,14$ | $(s-1,-s+2t-2,-s+2t+1,-2s-2t+2)$ |
| 3 | $3,9,13$ | $(-s-1,-s+t,-2s+2t+1,-2)$ |

The linear equations are in the ideal itself, so this works also over the possibly nonreduced ring of integers modulo 5. Substitute $z_i=L_i+5y_i$ in the original $P$. The new coefficients are all divisible by five. Divide, then run the same row procedure modulo 25. At both points the ranks are $3,9$ and the last Gröbner basis is **$[1]$**. This rules out every allowed choice of digits.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_digits.py
~~~

This uses only the reductions of the two frames as input. It recomputes the pivot corrections in the original fixed polynomial and also checks the recovered polynomial at two off-grid tuples per point.
