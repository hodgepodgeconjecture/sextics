# A smooth curve with the sixth coefficient nonzero

Keep $A=u^3x^3$, $E=uT^3yw$, $\kappa=5/7$ and the notation of the [four-product construction](cyclic-complete-intersection.md). Write
$$
 S_5=u^3vxy+u^3T^3+u^2xyw^2+uvy^3w+vT^3xy,\qquad
 F(t,s)=F_{\rm diag}+tS_5+sE .
$$
The fixed target is $(t,s)=(\kappa,\kappa)$.

**Result.** There is an algebraic number $s$ with $v_{17}(s)=1/3$ for a chosen place over 17 such that the smooth sextic $F(\kappa,s)$ contains a smooth genus-73 complete intersection of the previous type, invariant under $\gamma,\tau$. This holds with **all five other coefficients exactly $5/7$**. The value of $s$ differs from $\kappa$. At this lifted curve the entire normal pairing vanishes, so the result supplies no certificate on the six-term line. A related germ with $t$ moving explains how to go from a nonzero pairing at $s=0$ to an actual curve at $s\ne0$.

## Equations after separating the three weights

The [previous seed](cyclic-complete-intersection.md#restoring-the-missing-term) failed in order two. For a different seed, take eight-tuples $B,V,W$ with weight shifts $000,020,010$ respectively. Use
$$
 \widetilde B=B+sV+s^2W,\qquad r=s^3.
$$
Here $r$ is a scalar parameter. With $\Phi$ the sum of four products and $L_B$ its differential, impose
$$
\begin{aligned}
 \Phi(B)+rL_V(W)&=F_{\rm diag}+t S_5,\\
 L_B(V)+r\Phi(W)&=E,\\
 L_B(W)+\Phi(V)&=0 .
\end{aligned}
\tag{1}
$$
These are 38, 27 and 27 coefficient equations. They are exact polynomial equations, since they collect the three $\delta$ weights and divide the last two equations by $s,s^2$. Any solution gives $\Phi(\widetilde B)=F(t,s)$. At $r=0$ they retain both compatibility conditions.

Use the [replay](cyclic_complete_smoothing.py) modulo 17 at $t=\kappa$, $r=0$. In the binary notation of the previous note the new seed has
$$
 Q=(10,2,10),\quad \ell=(2,5),\quad
 P_0=(0,7,7,0),\quad P_1=(14,1,4,6),\quad
 \lambda=2,\quad c=6 .
$$
The replay gives all factors and solves the last two equations linearly in succession. The center curve is smooth, $g_2,g_3$ cover it, and its invariant differential is surjective with a nonzero trace on $A$.

For smoothness of the ambient reduction write $7F(\kappa,0)=7T^6+bT^3+c_0$. A singular point with $T=0$ gives a common zero of the five partials of $c_0$. For $T\ne0$ substitute $14T^3=-b$ into the remaining partials, giving the gradient of $28c_0-b^2$ up to a unit. The other five coordinates cannot all vanish. For each of these two five-variable polynomials, the degree-21 Jacobian multiples span both blocks $000,001$, of sizes 720 and 730. These contain the pure 21st powers of all five variables, excluding any projective common zero.

## Two lifts of the same modular point

The differential of (1) in the 108 coefficients of $B,V,W$ at $r=0$ is
$$
 J=\begin{pmatrix}
 L_B&0&0\\
 L_V&L_B&0\\
 L_W&L_V&L_B
 \end{pmatrix},
$$
where each entry is restricted to its indicated block. It has rank 91. Adjoining **either** the $t$ column or the $r$ column gives rank 92.

* Fix $r=0$ and include $t$ among the unknowns. Fix the free coefficients at integral lifts of their residues. A unit minor gives a characteristic-zero lift and an algebraic germ of solutions over varying $r$. The smoothness and nonzero trace minors persist at its center $t=t_0$, $s=0$, as does the surjectivity giving actual motions there. The triple cover $s^3=r$ gives genuine solutions with $s\ne0$.
* Fix $t=\kappa$ instead and include $r$ among the unknowns. To see that the solution leaves $s=0$, evaluate the errors of (1) at integral representatives modulo $17^2$, using $7^{-1}$ modulo $17^2$. Divide by 17 and solve the linear correction equation with the negative of that column. The final coordinate of the correction is 14 modulo 17. It is independent of free-variable choices because the $r$ column is independent of the image of $J$.

For the second lift, Hensel's lemma gives $r\equiv 14\cdot17\bmod17^2$. With rational free coordinates and an invertible maximal minor the lifted point of the square system is isolated over characteristic zero, hence algebraic over $\mathbb Q$. Choosing any cube root gives $v_{17}(s)=1/3$ with $v_{17}(17)=1$. The resulting tuple reduces to $B$ after adjoining $s$. The smoothness and covering tests therefore persist. This also distinguishes the two centers, since the same correction shows that keeping both $r=0$ and $t=\kappa$ fails already modulo $17^2$ at this residue point.

## Why the trace disappears

For any tuple $B'$ representing a smooth curve of this type let $K(B')$ be the space of degree-compatible Koszul directions from the [previous proof](cyclic-complete-intersection.md#restoring-the-missing-term). The normal pairing on curve motions factors through
$$
 \ker L_{B'} / K(B').
$$
Indeed the ideal lifting argument there represents every embedded first-order motion by a kernel vector. Modulo the four curve equations, the $f$-part of a Koszul direction is a skew matrix times $g$. Modulo $g_2,g_3$ its first two entries are a multiple of $(g_1,-g_0)$. The determinant with a second motion $v$ then vanishes modulo $(f,g_2,g_3)$ by $\sum g_i v_{f_i}=0$ on the curve. This kills the trace numerator for every input.

At the reduction the replay computes the quotient dimensions by all 18 weight shifts and combines them into the six $(\gamma,\tau)$ shifts. They are three for $(0,0)$, one for $(2,0)$ and zero for all other shifts. The three invariant blocks have differential ranks $38,25,25$ on $52,28,28$ columns. These are upper bounds on lifting since both differential rank and Koszul rank have lower bounds from the reduction.

For the invariant block, the three dimensions also disappear at the second lift. With $s\ne0$ fixed, the differential in $B,V,W$ of (1) is equivalent to the ordinary invariant differential of $\Phi$ at $\widetilde B$ by invertible row and column scalings. It has rank at least 91 by the unit minor at the reduction. There are at least 17 independent invariant Koszul directions, from the three central blocks with ranks $11,3,3$. This exhausts all 108 columns. The full quotient thus has dimension at most one. Every alternating pairing on it is zero.

For searches specializing to this reduction, the ranks also give a useful early test. With the other blocks bounded as here, a trace on the invariant residue of $A$ requires two invariant directions modulo Koszul. The possible remaining $(2,0)$ direction has no opposite partner. Thus the invariant differential at a nonzero $s$ would need rank at most 89. An invertible 91-row minor in the divided equations already rules that out at this seed. This test is conditional on the stated ranks, not an exclusion of other complete intersections.

Run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_complete_smoothing.py
~~~

## A seven-prime search for other centers

The [square census](cyclic_square_census.py) tests the same binary chart at $t=5/7$, $r=0$. Use nonzero $Q,\ell$, $\lambda\ne0,\pm1$ and nonzero discriminant square $H^2=(P_0+P_1)^2-4P_0P_1$. Count one of $\lambda,\lambda^{-1}$ and one of $H,-H$. These choices just exchange the slots within the third or fourth product, preserving the coefficient equations, lifting tests and ranks. Counts refer to normalized data, without smoothness filtering. Omit $Q\in\langle v^2\rangle,\ell\in\langle v\rangle$ from the lifting test. In that case the discriminant is deck-fixed, so its square root is too, and the deck transformation preserves the curve.

| Prime | Square data | Tested | First lift | Both lifts |
|---:|---:|---:|---:|---:|
| 11 | 239 | 211 | 1 | 0 |
| 13 | 645 | 645 | 0 | 0 |
| 17 | 1128 | 1023 | 10 | 1 |
| 19 | 1404 | 1332 | 21 | 0 |
| 23 | 2968 | 2747 | 5 | 0 |
| 29 | 6412 | 6412 | 10 | 0 |
| 31 | 7092 | 7092 | 12 | 0 |
| Total | 19888 | 19462 | 59 | 1 |

For each $\ell,\lambda$ the program intersects bit sets of quadrics whose discriminant takes square values at each point of the projective line over the prime field. Every genuine square survives. It extracts the root starting at the lowest nonzero coefficient and then checks the full polynomial square identity. It also verifies the reconstructed four products against the record before testing lifts.

For all first lifts the $020$ and $010$ blocks have rank 25 and three independent Koszul directions each, exhausting the 28 columns. Any other first lift differs by a Koszul direction. Its entries are in the ideal of the eight central forms, so the change in $\Phi(V)$ belongs to the degree-six part of that ideal in weight $010$, precisely the image of the second matrix. Thus testing one first lift suffices. The only double lift is the rank-91 center above, up to exchanging the two even cubics. There is no candidate for the rank-89 test in this sample. This does not exclude other charts, other residue fields or other reductions.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_square_census.py
~~~
