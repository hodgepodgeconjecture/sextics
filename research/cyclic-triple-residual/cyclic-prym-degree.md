# A degree bound whose failure would give the protected relation

**Criterion for review over $\mathbb C$ at the fixed member.** Let $f,g:Y\to X$ be morphisms from a smooth projective fourfold to the [protected sextic](../../data/cyclic-triple-residual/instance.rec). Write $d_f,d_g$ for their degrees, using zero for nondominant maps. On the protected sign of
$$
             \gamma_0=[T(2T^3+L)vx]_X
$$
in the [frame calculation](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic), $g_* f^*$ acts by an Eisenstein integer $c$ computable by intersections on $X\times X$.

* If $|c|^2>d_f d_g$, there is a protected certificate.
* There is also an **equivalent test using equality**. A certificate exists if and only if there are two dominant maps as above with
  $$
       d_f=d_g=c,\qquad f^*\gamma_0\ne g^*\gamma_0
                          \quad\text{in }H^4(Y,\mathbb C).             \tag{1}
  $$
  It suffices to use the two projections of an integral fourfold in $X\times X$, resolved.
* In the absence of a certificate, a relation among marked intersections of a moving rational curve with $X$ implies constraints on **degrees alone**. Three marked orbits give a triangle test and a divisibility test.

The idea is to use the Hodge–Riemann argument for the [positivity of the diagonal](https://arxiv.org/abs/1707.08659), Theorem 3.5, on a middle class which would have to stay primitive on every cover in the absence of support. The relation with rational curves uses the intersection construction of [K-correspondences](https://arxiv.org/abs/math/0212110), Section 2 and Lemma 1 there. Here the character and the absence-of-support hypothesis are essential. We give a worked example below and a [replay](cyclic_prym_contacts.py). No violation of the bound or pair satisfying (1) is known here. Prepared with OpenAI Codex assistance.

## The matrix for several maps

Write $\tau$ for rotation of $T$ by $\omega$ of order three, and $K$ for the order-six subgroup of weights $(2,0,0,3,3,1)$ in record order. The pullback eigenvalue of $\tau$ on $\gamma_0$ is $\omega^2$, so the pushforward eigenvalue is $\omega$. We use the [protected pair](cyclic-prym-fixed.md) $V$ and its decomposition by these eigenvalues.

For a finite list $f_i:Y\to X$ let $Z_{ij}=(f_i,f_j)_*[Y]$, and define $c_{ij}$ to be the scalar of $(f_j)_* f_i^*$ on the sign of $\gamma_0$. To see that this is well defined, every rational algebraic degree-zero correspondence on $X$ preserves $V$. Indeed a nonzero projection from $V$ to a different rational diagonal sector would have to be injective by the [global group calculation](cyclic-prym-global.md). Its two signs are absolutely irreducible and inequivalent after any finite extension, and the rational map has conjugate signs. Equivalently use [simplicity for constructed kernels](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member). But all other sectors have $(3,1)$ dimension less than 67 except the sector $O$ of [the single-support proof](cyclic-prym-single.md#removing-the-other-characters). The image in $O$ has neither extreme Hodge type. The slope argument there applies to its span under the diagonal group and Galois conjugacy, forcing $(3,1)$ dimension strictly less than 67. These arguments work after spreading to a number field as in the fixed-member proof. The [centralizer](cyclic-prym-centralizer.md) therefore gives an action in $\mathbb Q(\omega)$ on $V$. The correspondence here is integral and preserves the intersection with the integral lattice modulo torsion, so $c_{ij}\in\mathbb Z[\omega]$.

For an intersection calculation let
$$
   S_l=\sum_{k\in K}\deg\big(\Delta_X\cdot(1,k\tau^l)_* Z_{ij}\big),
                   \qquad 0\le l\le 2 .
$$
Then
$$
          c_{ij}=\frac{S_0-S_1+(S_2-S_1)\omega}{3348}.               \tag{2}
$$
This follows by the [trace calculation for integer correspondences](cyclic-prym-intersections.md#why-these-three-numbers-suffice). The only part depending on $l$ in the diagonal trace is $6\cdot186\operatorname{Tr}_{\mathbb Q(\omega)/\mathbb Q}(\omega^l c_{ij})$. Use the compact intersection product, including excess contributions.

Here is the positivity assertion. The matrix $C=(c_{ij})$ is Hermitian with diagonal $d_i=\deg f_i$ by
$$
       c_{ij}=\frac{\int_Y f_i^*\gamma_0\smile\overline{f_j^*\gamma_0}}
                        {\int_X\gamma_0\smile\overline{\gamma_0}} .
                                                                         \tag{3}
$$
The denominator is strictly negative by primitivity and Hodge–Riemann. Suppose that the protected certificate does **not** exist. Then every $f_i^*\gamma_0$ is primitive for any ample polarization of $Y$. Indeed if its restriction to a smooth very ample section is nonzero, the composition of that section with $f_i$ gives the certificate by the [single-support theorem](cyclic-prym-single.md) and duality. Gysin back from the section therefore gives zero, the desired primitivity. This argument also gives zero pullback for nondominant $f_i$, by resolving the image and taking a common resolution. For image of dimension at most two this follows by type.

Now Hodge–Riemann on $Y$ makes $C$ positive semidefinite. More strongly, for arbitrary complex numbers $z_i$,
$$
                 \sum_{ij} z_i\overline{z_j} c_{ij}=0
           \quad\Longrightarrow\quad \sum_i z_i f_i^*\gamma_0=0 .     \tag{4}
$$
This proves the strict test and the sufficiency of (1). The same reasoning works component by component for disjoint unions. For the strict test one may start on $X\times X$ with any effective four-cycle. Take the disjoint union of resolutions of its components with repetitions. Thus, for example, any violation can be checked by intersection numbers on a flat specialization with the graph classes extended, even if its components change. This last statement concerns (2) and the degrees, not the equality of pullbacks in (4).

## Why equality gives an equivalent test

Suppose a certificate exists. Use [the wedge criterion](cyclic-prym-wedge.md) and the [frame construction](cyclic-prym-frame-product.md). On the frame threefold $B$ there is a holomorphic three-form $\Omega$, and on the fixed elliptic curve $E$ a nonzero holomorphic one-form $\eta$. The compact pullback of $\gamma_0$ by evaluation $B\times E\dashrightarrow X$ is
$$
                         b\,\Omega\smile\bar\eta,\qquad b\ne0 .
$$
On a resolution this is the actual pullback from the product, including over the degenerate weighted lines, by [the exceptional-divisor check](cyclic-prym-frame-mark.md#exceptional-divisors). Necessity in the [elliptic pole criterion](cyclic-prym-elliptic-poles.md#necessity-from-compact-support) gives a smooth projective threefold $D$ with morphisms $r:D\to B$ dominant generically finite and $e:D\to E$ such that
$$
                      r^*\Omega\smile e^*\bar\eta\ne0
                                             \quad\text{in }H^4(D).
$$
In fact a two-form paired with the conjugate class has nonzero integral. One may use a single component of $D$.

Use $D\times E$ with coordinate $t$ on the second factor, and evaluate at $(r,t)$ and $(r,t+e)$ using the elliptic group law. Resolve both maps to the compact frame graph on the same smooth $Y$. They have the same degree, since translation by $e$ is an automorphism over $D$. Their pullbacks of $\gamma_0$ differ up to sign by the pullback of $b\,r^*\Omega\smile e^*\bar\eta$, nonzero also on the resolution. Its pairing with the conjugate of the first pullback is zero by dimension on $D$. This proves $c=d_f$ by (3).

Finally pass to a resolution of the image of $(f,g)$. After another common resolution the map to that model is generically finite. The degrees and $c$ are divided by the same positive degree and the difference still must be nonzero. This proves (1). For a constant translation the two pullbacks are equal. Numerical equality alone is common.

## A test on moving points

Let a rational curve in projective five-space be given by a morphism from the projective line over the function field of a smooth projective fourfold $Y$. Assume it is not contained in $X$ and mark its entire inverse image of $X$, extending the field and resolving as needed. Group the points over a common field as diagonal translates of $f_1,\ldots,f_r$ with multiplicities. One may also allow terms mapping into a proper subset of $X$. For each $i$ let $a_i$ be the sum of the multiplicities in its group weighted by the respective **pullback** characters on $\gamma_0$. If there is no protected certificate, then
$$
                         \sum_i a_i f_i^*\gamma_0=0.                  \tag{5}
$$

Indeed over a dense open in $Y$ the sum of the graphs with multiplicities is the restriction to $X$ of the incidence with the projective line family in $\mathbb P^5$. Its action on $\gamma_0$ is zero since Gysin to $\mathbb P^5$ kills the primitive class. Indeed restrict the incidence cycle along the inclusion in the target factor and use the projection formula for this inclusion. The restricted cycle on the open is exactly the weighted sum by proper intersection or by pulling back the Cartier divisor to the parametrizing lines. Thus the left side is zero on that open, using also the previous observation on nondominant maps. The remaining compact class is a sum of Gysin images from resolutions of boundary divisors by the [weight argument](cyclic-prym-fixed.md#a-kernel-defined-over-the-rationals). Its pairing with each conjugate pullback vanishes by restriction to those resolutions and the absence of a certificate. Apply (4). In particular (5) needs no assertion about how the curve extends at the boundary.

For $r=3$ let $l_i=|a_i|\sqrt{d_i}$. These must be side lengths of a possibly degenerate triangle. This follows from (3)–(5), or directly by the triangle inequality on the primitive space. In addition for distinct $i,j,k$,
$$
          l_k^2-l_i^2-l_j^2=2\operatorname{Re}
                                      (a_i\bar a_j c_{ij}) .          \tag{6}
$$
In particular if the $a_i$ are nonzero ordinary integers then $a_i a_j$ must divide the left side. Use degrees on the same covering family for the integral assertion. For the triangle inequality a common factor in the degrees can be dropped. One application is to seek curves with a whole $K$ orbit concentrated at a high contact and only a few residual orbits. It would suffice to have one length **larger** than the sum of all others.

## A worked example with a moving conic

Here is an exact check of the terms in (6), and a geometric reason to change the family. Write the coordinates of $X$ as $(A,B)=(u,v,T\,;\,x,y,w)$, with parity negating $B$. Consider parity-invariant conics
$$
                   (A_0+A_1 t^2,\ tB)
$$
for independent three-vectors $A_0,A_1$ and $B\ne0$. Keep $0,\infty$ ordered and divide out by parameter scalings and the common projective scale. Take the three labeled pairs of points where this meets $X$, of contact orders $m,n,l$ summing to six. Keep the open with distinct nonzero finite squares of the marks. In each pair choose one sign, giving three maps to $X$. Take the four-dimensional components dominating $X$ by at least one map, using disjoint resolutions of their closures. The degrees on this family divided by four are
$$
\begin{array}{c|rrr|rrr}
 \text{orders}& d_1/4&d_2/4&d_3/4&
                  m^2d_1/4&n^2d_2/4&l^2d_3/4\\\hline
 4,1,1 &12&336&336&192&336&336\\
 3,2,1 &36&96&420&324&384&420 .
\end{array}                                                          \tag{7}
$$
Here the actual coefficients in (5) are $2m,2n,2l$. Both rows give strict triangles and pass the divisibility checks.

### Enumerating the contact conditions

Specify the first marked point $(A,B)$, using $x=1$ on the chart. Normalize its parameter to 1. With $s=t^2$ the conic is now $(A+(s-1)q,tB)$. Let $\delta$ be the second marked square minus one. Put $C=\delta q$ and form the polynomial
$$
    F(A+h C,\sqrt{1+h\delta}\,B)=\sum_{i=1}^6 F_i(C,\delta)h^i .
$$
The $F_i$ are homogeneous of degrees $i$ in four direction variables. The second mark is at $h=1$. We need
$$
 F_i=0\quad (1\le i<m),\qquad
       \sum_{i=m}^{6-j}\binom{6-i}{j}F_i=0\quad(0\le j<n).           \tag{8}
$$
The latter equations are derivatives in the second homogeneous coordinate of the binary sextic evaluated at $(1,1)$, divided by the factorials. For $l=1$ these are the four equations. In $h^m(h-1)^n(A' h+B')$ the last coefficients are $A'=F_6,\ B'=(-1)^n F_m$.

For the remaining calculation $(m,n,l)=(1,3,2)$ write the last factor as $A'h^2+B'h+C'$. Here $A'=F_6,\ B'=-3F_1-F_2,\ C'=-F_1$, and the fourth equation $B'^2-4A'C'=0$ can be written
$$
                         F_2^2-6F_1 F_2-15F_1^2-4F_1F_3=0 .          \tag{9}
$$
Indeed $A'=-6F_1-3F_2-F_3$ after (8). In either case exclude zeros of $A',B',l A'+B',l A'-\delta B',1+\delta,\delta$ and require $C$ independent of $A$. Thus the last mark $-B'/(l A')$ is distinct, finite and valid. Every solution gives four choices of signs for the other two marked points. We use the **parametrized data modulo scalings only**, retaining the order of the fixed points $0,\infty$ throughout. Normalizing a marked parameter to 1 and the common projective scale by $x=1$ recovers precisely the above chart. Renormalizing at a different mark preserves the convention. There is no further division by an involution.

### Lengths and verification

For $l=1$ the product of the four degrees in (8) is $(m-1)!\,6!/(6-n)!$. The local length at the origin is 24. The equations can be row reduced in increasing $F_i$ to have leading forms at the origin $F_1,F_2,F_3,F_4$. The relevant binomial matrix is evaluation of polynomials of successive degrees at distinct integers. The replay checks regularity of these four homogeneous forms. For $l=2$ the product of the degrees including (9) is $6\cdot5\cdot4\cdot4=480$. At the origin use instead the highest three coefficients of the sextic to write $B'=F_5+3F_6,\ C'=F_4+3F_5+6F_6$. The discriminant then has initial form $F_5^2-4F_4F_6$. Together with $F_1,F_2,F_3$ it is regular by the replay. The local length is $1\cdot2\cdot3\cdot10=60$. The product rule for local length follows because the associated graded quotient is cut out by the regular initial forms. Indeed in a sum of multiples of the equations any cancellation in lowest order is a Koszul syzygy of those forms. Subtract the corresponding syzygy of the equations to raise this order, repeating until the initial form of the sum is reached. The usual complete intersection Hilbert series then gives the length.

At $(u,v,T,x,y,w)=(5,6,46,1,2,3)$ modulo $1009$ the replay verifies the lengths, absence of points at infinity in the four direction variables, and simplicity and all open conditions on the residual points. More explicitly it checks that the leading homogeneous equations span the whole ring in a sufficiently high degree. It constructs a univariate polynomial in $\delta$ for the nonzero directions, squarefree of the residual degree. It substitutes the recovered coordinates and checks the equations, the Jacobian determinant and all nonvanishings in this univariate algebra. Thus the residual count is attained at a smooth point of the base in good characteristic. The regularity and nonzero minors persist in characteristic zero, and each simple solution lifts étale locally. Bézout together with the origin lengths leaves no other solutions over the general point. This gives (7) by choosing the first marked point in turn.

There is a reason the triangle test cannot work with this particular conic construction. The direction $[B]$ stays fixed. For general $B$ the surface in $\mathbb P^3$ cut out by $F(A,tB)$ is smooth, as is seen already at five for $x^6+y^6+w^6\ne0$. It has a parity-invariant holomorphic two-form, for instance the residue with quadratic numerator $t u$. Work on the surface of parameters over this fixed direction. The same intersection argument as for (5), now in $\mathbb P^3$, gives the relation on this two-form. Restriction to the generic point is injective on holomorphic two-forms. Their usual positive Hermitian product gives the triangle unconditionally, with the same degrees by taking the general fiber. Thus a better construction should move the direction as well or break the source of this additional positivity.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_contacts.py
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The argument for general correspondences is separate from the contact calculation.
