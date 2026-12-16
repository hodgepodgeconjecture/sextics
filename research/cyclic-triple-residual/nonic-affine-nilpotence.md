# The global affine-scale test at 4902984

The affine scale \(S=z_0-z_7\) is a **unit** of \(B[1/2]\), where \(B\) is the [finite completed local denominator algebra](nonic-mod-four-target.md) of the three-hyperplane ordinary nonic construction at the binary point \(p=4902984\). Thus every characteristic-zero denominator on this factor is already on the required affine chart. Nilpotence of \(S\) is equivalent to \(B[1/2]=0\). Existence of such a denominator and solvability of the protected numerator equations both remain open.

Every characteristic-zero lift has even absolute ramification index and
\[
  1<v_2(S)<\tfrac32,\qquad v_2(2)=1.
\]
In the previously analyzed range \(8\le e\le12\), the only remaining indices are 8, 10 and 12. The denominator equations also exclude both explicit third coefficients considered in the earlier numerator test.

## A direct proof that the scale is a unit

Set \(z_0=z_7\) in the 28 homogeneous quadrics over the integers. In 24 variables their 672 coordinate multiples have binary rank 655. Form coefficientwise even sums and divide by two. Of the 17 added independent cubics, the fourth and fifth have value one modulo two at \(p\). Let \(H\) be either polynomial, lifted to the ambient ring. On the hyperplane it belongs to the rational ideal of the restricted quadrics. Consequently \(H\in (I,S)\) over \(\mathbb Q_2\), where \(I\) is the ambient ideal of denominator quadrics. On the chart \(z_3=1\), \(H\) is integral with unit residue in \(B\). Modulo \(I\), this expresses a unit as a multiple of \(S\) after inverting two.

## An integral equation for the scale

Work in the projective chart with unit anchor \(z_3=1\). In each homogeneous degree \(d=2,3,4\), form the integer coefficient vectors of all degree-\(d\) monomial multiples of the quadrics. Row operations and division of coefficientwise even relations by two give integral equations defining the same generic locus. These are exactly the divided equations of the finite model in these degrees. Use their independent binary pivots to reduce the coefficient vector of \(S^d\) one binary digit at a time.

| \(d\) | Number of full coefficient bits that cancel | Residue of the divided remainder at \(p\) |
| ---: | ---: | ---: |
| 2 | 1 | 0 |
| 3 | 2 | 0 |
| 4 | 4 | 0 |

For example, in degree four the subtraction of integral relations leaves a polynomial all of whose coefficients are divisible by 16. After division by 16 it evaluates to zero modulo two at \(p\). The calculation tracks five bits after the divisions that produced the relations. This determines both claims about the exact integral remainder \(R\). Consequently \(S^4=16R\) on the model, and \(R\) is in the maximal ideal at this point. For any lift, \((S/2)^4=R\) gives \(v_2(S)>1\). Adjoining \(u=S/2\) inside the generic algebra is an integral extension on this chart since \(u\) satisfies a monic equation. Its forced residue is zero. This proves that the coordinate substitution \(z_0=z_7+2u\) retains every lift above \(p\).

## Identities on the rescaled chart

Substitute \(z_0=z_7+2u\), retaining variables 1 through 24. Denote the primitive integral basis of the rescaled quadrics by \(q_0,\ldots,q_{27}\) in replay order. Let \(V=z_6+z_{12}\). The following two polynomials have even integer coefficients:
\[
\begin{aligned}
 2J &= z_8^2-q_0-q_5,\\
 2G &= u z_8 V
       -z_8(q_0+q_1+q_2+q_3+q_5+q_6+q_7+q_8+q_{25})
       -(z_{11}+z_{17})(q_0+q_5).
\end{aligned}
\]
After the indicated division, \(J(p)=G(p)=1\bmod 2\), with \(u(p)=0\). These are coefficientwise identities in ordinary integer polynomials. In the finite integral extension obtained by adjoining \(u\) to the image of \(B\) in \(B[1/2]\), every maximal ideal lies above the binary center, and \(u^4=R\) forces the residue of \(u\) to vanish. Hence \(J,G\) are units there. The rescaled quadrics vanish in the generic algebra, giving
\[
 z_8^2=2J,\qquad u z_8 V=2G .
\]
This supplies a second proof that \(S=2u\) is a generic unit.

On every lift, \(v_2(z_8)=1/2\) forces even absolute ramification index. Since \(z_6,z_{12}\) both reduce to one, \(V\) reduces to zero. Taking valuations in the product gives \(v_2(u)+v_2(V)=1/2\). Both summands are positive, and \(v_2(S)=3/2-v_2(V)\). A third checked cubic gives \(u z_8 z_{23}=2H\) with \(H(p)=0\bmod 2\). Dividing by the preceding unit identity gives \(z_{23}/V=H/G\), hence \(v_2(z_{23})>v_2(V)\), allowing \(z_{23}=0\).

Two further cubic identities control the second power of \(V\). Put \(W=z_6+z_7+z_{12}+z_{13}\). The replay checks \(u^2 W=2D\) and \(u^2 z_{23}=2E\), with \(D(p)=1\) and \(E(p)=0\) modulo two. Squaring the product identity gives \(u^2V^2=2G^2/J\). Therefore \(W/V^2=DJ/G^2\) has residue one and \(z_{23}/V^2=EJ/G^2\) has residue zero. In particular,
\[
 v_2(W)=2v_2(V),\qquad v_2(z_{23})>2v_2(V).
\]

For \(8\le e\le12\) the established first direction with uniformizer \(t=z_0\) has coefficient one in coordinate 6 and zero in coordinate 12. Their constant sum is 2, so \(v_2(V)=1/e\). The following orders are necessary.

| Absolute ramification index \(e\) | \(\operatorname{ord}_t(z_8)\) | \(\operatorname{ord}_t(u)\) | \(\operatorname{ord}_t(S)\) |
| ---: | ---: | ---: | ---: |
| 8 | 4 | 3 | 11 |
| 10 | 5 | 4 | 14 |
| 12 | 6 | 5 | 17 |

Additional quadratic identities \(z_i^2=2J_i\) have \(J_i(p)=1\) for \(i=1,8,11\), and \(J_i(p)=0\) for \(i=2,9,10,16\). Hence the first group has valuation \(1/2\), and the second has valuation strictly greater than \(1/2\), allowing zero. In this ramification range both \(k_1\) and \(k_2\), the third physical digits, must vanish. This excludes both previously tested jets with \(k_2=1\). It sets the earlier two-by-two order-three numerator matrix to zero throughout \(b\ne1\); deciding whether a common numerator exists requires further information.

## Exact test for a homogeneous multiplier

The following table gives the characteristic-zero ranks of the spaces \(I_d\) in the ambient polynomial ring and of their images after imposing \(S=0\). The restriction uses the integer substitution \(z_0=z_7\) before computing divided relations.

| Physical variables | Degree 2 | Degree 3 | Degree 4 | Degree 5 |
| --- | ---: | ---: | ---: | ---: |
| 25 | 28 | 700 | 8722 | 72450 |
| 24 on the hyperplane | 28 | 672 | 8022 | 63728 |

In degrees two and three the upper bounds come from counting rows. In degree four the 378 pairwise Koszul relations are independent because the quadrics are independent. In degree five their multiples by the coordinate variables are independent because there is no linear syzygy among the quadrics, as proved in degree three. Thus with \(n\) variables the degree-five upper bound is \(28\binom{n+2}{3}-378n\).

For the matching lower bound in degree five, first reduce the multiples of the integral quadrics and of their divided cubics and quartics modulo two. This gives ranks 72446 and 63721. Four further coefficientwise divisions in the ambient ring and seven on the hyperplane raise these ranks to the upper bounds. Each [packed witness](nonic-affine-quintic-witnesses.npz) selects a sum of integer rows. The replay checks that every coefficient of the sum is even, divides by two and verifies independence. It also verifies that all four new ambient equations vanish modulo two at \(p\). Within a fixed generator degree the order is lexicographic on the multiplying monomial, followed by the existing generator order. The witness bits are packed least-significant bit first.

Let \(A=\mathbb Q_2[z]/I\). In degrees one through five the table gives
\[
 \dim (A/SA)_d=\dim A_d-\dim A_{d-1}.
\]
The cokernel of multiplication by \(S:A_{d-1}\to A_d\) is \((A/SA)_d\), so multiplication is injective in each of these degrees. If \(HS^a\in I\) with total degree at most five, successive injectivity implies \(H\in I\). Its degree is at most four. In those degrees the integral divided rows have a unit minor of the full rational rank, so they span the entire integral lattice in \(I_{\deg H}\) over \(\mathbb Z_2\). Every such row vanishes modulo two at \(p\), and therefore \(H(p)\) cannot be a unit. This argument applies even to multipliers with 2-adic coefficients.

## Replay

From the repository root, the first command checks the two unit proofs and the valuation identities. The second also checks the auxiliary ranks.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_affine_nilpotence.py --units-only
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_affine_nilpotence.py
~~~

The script reconstructs the physical quadrics from the protected polynomial. The rank calculation streams degree-five rows and retains binary pivots in memory.

The subsequent [first-order calculation](nonic-first-order-parity.md) excludes the three indices in the table and the next even index, 14.
