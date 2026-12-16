# The first modulo-four layer and the protected numerator at 4902984

Consider the ordinary degree-nine construction on all three denominator hyperplanes. Let \(B\) be the completed local ring at physical mask 4902984 of the integral model with 28 quadrics, ten divided cubics and 237 divided quartics, and put \(C=B/2B\). Then
\[
  488\leq \dim_{\mathbb F_2}(2B/4B)\leq 22784 .
\]
The proposed rank-seven test therefore leaves this factor open. The two original identities with the same numerator impose a further obstruction. At absolute ramification indices eight through twelve, the third coefficient in physical coordinate 1 must vanish off a single parameter value. At that exceptional value the third coefficients in coordinates 1 and 4 must have zero product. These conditions allow numerator poles of arbitrary order. These tests give necessary conditions. Existence of a characteristic-zero denominator or a supported target class remains open. [Earlier local-factor results](nonic-local-factors.md)

## The finite bounds

Fix the first unit physical coordinate to one and translate by the binary residue point. Write \(T=B/4B\) and let \(I\) be the ideal of the 24 displacements. The quotient by all displacements has length one. Thus \(2\in I\), and \(I\) is the maximal ideal of \(T\). For \(Q_d=T/I^{d+1}\) the calculation gives the following additive invariants.

| Displacement order \(d\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dimension of \(Q_d/2Q_d\) | 1 | 11 | 59 | 210 | 566 | 1237 | 2277 | 3624 |
| Dimension of \(2Q_d\) | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 8 |

Multiplication by two gives a surjection \(2T\to2Q_7\). This settles the rank-seven test at order seven. The recurrence presents \(Q_d\) on the constant and all products \(x_i e\) for additive generators \(e\) of \(Q_{d-1}\). Impose each previous additive relation multiplied by each \(x_i\), the commutations \(x_i(x_j e)=x_j(x_i e)\) for generators of \(Q_{d-2}\), and all original equations evaluated to order \(d\). This presents the truncated commutative polynomial quotient by induction. Indeed every nonconstant monomial has a first variable and every change of that variable is a commutation. Multiples of the defining equations by positive-degree monomials are inherited from the preceding order. Echelon reduction over the integers modulo four separates pivots with a unit coefficient from pivots divisible by two. As controls, the replay obtains doubled dimensions eight, one and zero for \(x^8=2\) alone, with \(x^9=0\) added, and with \(x^8=0\) added, respectively. [Truncated presentation](nonic_mod_four_border.py)

Extending the calculation to order 18 gives the following dimensions. The last column gives 488 independent doubled classes in a quotient of the full ring.

| \(d\) | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(\dim Q_d/2Q_d\) | 5113 | 6567 | 7882 | 9040 | 10072 | 11023 | 11934 | 12832 | 13727 | 14615 | 15479 |
| \(\dim 2Q_d\) | 30 | 71 | 123 | 178 | 243 | 325 | 405 | 454 | 470 | 474 | 488 |

The deeper run uses ten free coordinates. A unit Jacobian minor expresses the other 14 as series in those ten. A constant shift by two in the dependent coordinates makes their selected pivot equations have zero constant modulo four. The residual equations at zero still generate the ideal of two. Thus the free displacement ideal is the maximal ideal in this presentation as well. At each order, represent quotient generators by free monomials. The product of a dependent variable with a nonconstant basis monomial is obtained by commuting it past the first free variable and using the previous multiplication table. The 14 products with the unit are determined by the selected equations using the invertible minor modulo four. Then impose every residual equation. This gives the same quotients as the ambient recurrence. The reference implementation uses Python integers for its bit planes. The order-18 calculation used compiled bit operations for the same row and table operations. Full stabilization has not been reached. [Reduced-coordinate recurrence](nonic_mod_four_reduced.py)

For the upper bound, eliminate mixed quadratic terms in the original binary quadrics. The result contains nine independent squares of linear forms. Choose five roots \(\ell_i\) whose linear parts are independent on the Jacobian kernel. The lengths of the special quotient \(C/(\ell_1,\ldots,\ell_5)\) through orders 20, 21 and 22 are 711, 712 and 712. Equality of consecutive **total lengths** gives stabilization by Nakayama. Each \(\ell_i^2=0\) in \(C\), and multiplication by \(\ell_i\) maps its quotient onto its ideal, so restoring each root can at most double the length. Multiplication by two maps \(C\) onto \(2T\). This proves the bound \(32\cdot712\). An additional consequence is that each displacement satisfies \(x_i^{44}=0\) in \(C\). Its 22nd power belongs to the ideal of the five roots, every element of which squares to zero in characteristic two. In \(T\) one consequently has \(x_i^{88}=0\).

## Using the same numerator in both identities

The coefficient reconstruction starts from the protected \(A=X_0^3Y_0^3\). Impose the three hyperplanes and the previously proved \(u_{28}=0\) on the affine chart \(v_0\ne0\). Exact rational row reduction yields three further homogeneous linear relations on the numerator coordinates. Eliminate their pivots and keep the other 227 numerator coordinates at their original scales on this chart. After the physical denominator coordinate change, the system has the form
\[
 L(z)u+q(z)=0
\]
with \(L\) linear and \(q\) quadratic in the 25 physical coordinates. Both coefficient identities use this single vector \(u\).

Integral row operations and coefficientwise exact divisions produce 1829 necessary rows. All 227 nuisance columns are retained. Applying the same primitive-row procedure to the transposed nuisance columns enlarges their integral lattice and leaves the source column fixed. For this reason a bounded solution in the original free coordinates gives a bounded solution in the enlarged coordinates. Over the fraction field the column span is unchanged. The reconstruction begins with 32 coefficient bits and tracks the loss from every division. At least four bits remain after row reduction and three after the column operation. Only the reductions modulo two enter the ranks below. Rows that exhaust their precision impose no condition in this test. [Source matrix and rank checks](nonic_shared_numerator.py)

Normalize \(v(2)=1\) and let \(t\) be a physical displacement of least valuation \(r\). Write \(p\) for the binary center and \(d_0,d_1\) for the established binary basis of first directions. Put \(K=\ker L(p)\), and take \(U\) with rows spanning the left nullspace of \(L(p)\), with these matrices reduced modulo two. The nullity is 18. The concatenation of \(UL(d_i)K\) for both directions has rank 14. Appending \(Uq(p)\) gives rank 15. If \(tu\) were integral, multiply the original equation by \(t\), apply a binary lift of \(U\), divide by \(t\) and reduce. Since \(r<1/6\), the even coefficients from the constant matrix disappear. The residue of \(tu\) belongs to \(K\), forcing \(Uq(p)\) into the computed span. Thus some original free numerator coordinate has valuation strictly less than \(-r\).

For absolute ramification index \(8\le e\le12\), the previous local test forces \(t=z_0\) to be a uniformizer and \(d=d_0+d_1\). The unit anchor is \(z_3=1\). Write \(z=p+td+t^2h+t^3k+\cdots\) with coefficients in the residue field, using unramified representatives. Through the tested orders these coefficients obey characteristic-two arithmetic since \(2\) is divisible by \(t^8\). The centered denominator equations give \(h=h_0+a h_1+b h_2\), for arbitrary residue coefficients subject to any further, as yet unused equations.

| Vector | Physical indices with coefficient one, starting at zero |
| --- | --- |
| \(d\) | 0, 6, 7, 17, 19, 20, 22 |
| \(h_0\) | 4, 12, 14 |
| \(h_1\) | 6, 12, 19, 20 |
| \(h_2\) | 4, 14, 17, 22 |

Specifically, in the centered chart \(w=2/t^6\), the tangent and square equations leave five leading coordinates. The cubic \(t(s_2+s_3)^2\), together with leading values one for \(t/t\) and zero for \(w/t\), gives the displayed affine plane. Define \(K_1\) to span the vectors in \(K\) for which \(UL(d)K_1=0\) and solve \(L(p)X=L(d)K_1\). There are eight surviving columns. Let \(U_2\) annihilate both \(L(p)\) and \(L(d)K\). If \(t^2u\) were integral, the first three coefficient equations would put \(U_2q(p)\) in the image of
\[
 U_2\big(L(h)K_1+L(d)X\big).
\]
The span of its constant and both parameter matrices has rank six. Adjoining the source vector gives rank seven. This excludes every numerator with pole order at most two, for every residue-field value of \(a,b\). If the numerator is first given over an extension of the denominator field, the bounded linear-solvability statements descend by Smith normal form over its valuation ring.

## A third-coefficient condition for every value of the second coefficients

At indices eight through twelve, every common numerator satisfies the following conditions. Here \(k_i\) denotes the coefficient of \(t^3\) in physical coordinate \(z_i\). The coefficients may be in any residue field.

| Second denominator coefficient | Necessary condition on the third coefficient |
| --- | --- |
| \(b\ne1\), any \(a\) | \(k_1=0\) |
| \(b=1\), any \(a\) | \(k_1 k_4=0\) |

Use the augmented matrix \(A(t)=[L(z)\mid q(z)]\) with 228 columns. Full column rank over the fraction field excludes a common numerator of any pole order. At each step, split off a unit minor over the valuation ring and divide the residual Schur complement by \(t\). If \(A_0\) has independent columns \(P\), rows \(R\), and kernel and left-kernel bases \(K,U\), the complement can be represented by
\[
 U\big(A(t)K-A(t)_{:,P}\,(A(t)_{R,P})^{-1}(A(t)K)_R\big).
\]
All the changes on the remaining rows and columns are units. This formula follows by eliminating the pivot-row entries from \(A(t)K\). In the first three coefficients subtraction agrees with addition. The replay expands the inverse order by order and carries every coefficient of \(1,a,b,a^2,ab,b^2\) and of the 23 free third digits separately. It performs row reduction on the coefficient vectors before assigning any residue values.

The successive constant blocks remove 210 and ten columns. On the eight remaining columns the order-two block is \((1+b)G\) for a fixed rank-six matrix \(G\). For \(b\ne1\) its kernel and left kernel are constant. Projecting the order-three coefficient to them gives the following two independent polynomial rows, after constant row operations:
\[
 \begin{pmatrix} k_1&0\\ k_2&k_1\end{pmatrix}.
\]
They are the rows of the full residual coefficient matrix up to row equivalence. The determinant is \(k_1^2\).

At \(b=1\) the order-two block vanishes and all eight columns reach order three. Constant row operations give 15 polynomial rows. Eight of them form a triangular minor after a column permutation, with successive diagonal entries \(k_4,k_4,k_4,k_4,k_4,k_4,k_1,k_1\). Its determinant is \(k_1^2 k_4^6\). The replay also checks that one entire column vanishes when \(k_1=0\) and another when \(k_4=0\). These are exactly the loci where this coefficient matrix loses full column rank. The rank on a surviving locus depends on higher coefficients. None of the exclusions assert the existence of a denominator with the specified digits.

## Two surviving third coefficients at order five

For two explicit points of the ordinary locus, write \(z=p+td+t^2h+t^3k+t^4\ell+t^5m+\cdots\). In both cases the third coefficient satisfies \(k_1=0\), \(k_2=1\); after the order-three test only one column remains.

| \((a,b)\) | Physical indices with \(k_i=1\), all others zero | Further necessary condition |
| --- | --- | --- |
| \((0,0)\) | 2, 8, 9, 16 | \(\ell_1=0\) |
| \((1,0)\) | 2, 4, 8, 9, 14, 16 | \(\ell_1=0\) |

At order four the residual column vanishes identically in all fourth digits. At order five its entries are polynomials of degree at most two in the 23 fourth digits and linear in the 23 fifth digits. The replay expands the same Schur complements and reduces all these coefficients. Every fifth-digit coefficient vanishes. The polynomial row space is one-dimensional, generated by \(\ell_1^2\). A nonzero fourth digit in physical coordinate 1 therefore gives full augmented rank regardless of all subsequent choices. This conditional calculation does not prove that either specified third coefficient lifts to an actual denominator.

## Where the affine chart first becomes visible

In the physical change of coordinates the original scale \(v_0\) is a nonzero rational constant times \(S=z_0-z_7\). At indices eight through twelve, every denominator at 4902984 satisfies \(S\in t^5\mathcal O\). This is uniform in both second coefficients and follows from the denominator equations alone. It applies independently of the numerator pole conditions.

The expansions at the center and in first and second degree already agree in coordinates 0 and 7. To check the next two digits, use the first centered chart \(z=p+td+ty\), and write its equations through degree three as \(Jx+H(x)+C_3(x)\). The fixed first digit \(s\) of \((t,w,y)\) is affine in \(a,b\). The exact dyadic constant is invisible at these orders since \(e\ge8\). A constant row vector \(u\) satisfies \(uJ=e_{y_7}^{T}\). The polynomial \(uH(s)\) vanishes identically, so the physical third digit of coordinate 7 is zero. For the fourth digit the replay solves
\[
 \lambda(s)J=u B_H(s,\cdot)
\]
with \(\lambda(s)\) linear in \((1,a,b)\). It checks coefficientwise that \(\lambda(s)H(s)+uC_3(s)=0\). These equalities eliminate the unknown intermediate digit and show that the physical fourth digit of coordinate 7 also vanishes. Since \(z_0=t\) exactly, this gives the asserted divisibility. Positive valuation of \(S\) leaves open the essential condition \(S\ne0\).

This identifies a global test specific to the target chart. Test whether multiplication by \(S\) is nilpotent on \(B[1/2]\). If it is, every geometric point of this factor has \(v_0=0\), closing the factor for the protected source even if its projective denominator algebra has positive rank. Equivalently, one can test whether its localization at \(S\) is zero.

The first two global homogeneous identities already fail. In degrees two and three, adjoin the coefficient row of \(S^d\) to all monomial multiples of the 28 quadrics of degree \(d\). The augmented ranks modulo 101 are 29 and 701, respectively, equal to the total numbers of rows. The same full row ranks hold over the rationals. Thus neither \(S^2\) nor \(S^3\) belongs to the original homogeneous quadratic ideal. A relation after localization at this factor, or in higher degree, remains possible.

## Replay

Run from the repository root. The default checks the decisive lower bound of eight, the finite upper bound and all the numerator tests from the original polynomial. Use the second command for the substantially more expensive order-18 lower bound.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_mod_four.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_mod_four.py --test layer --depth 18
~~~

The subsequent [global affine-scale test](nonic-affine-nilpotence.md) proves that \(S\) is a unit of \(B[1/2]\). Any characteristic-zero lift has even ramification index and \(1<v_2(S)<3/2\) with \(v_2(2)=1\). In the range \(8\le e\le12\), the denominator equations force \(k_1=k_2=0\), excluding both explicit third coefficients with \(k_2=1\) studied above. Whether the factor at 4902984 has any characteristic-zero denominator remains open. The other factor at 573520 also remains open.
