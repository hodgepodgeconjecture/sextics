# A finite denominator test for the three-factor case

In the ordinary degree-nine base family, impose all three denominator hyperplanes of the [eight-case calculation](nonic-eight-strata.md). The 28 necessary denominator quadrics have **finitely many projective complex solutions, possibly none** in this case. The previous upper bound on their dimension was six. Every potential solution for the protected source \(A=X_0^3Y_0^3\) must specialize at 2 to one of five explicit geometric points in the integral coordinates below. Finiteness concerns denominators. It gives no existence or uniqueness statement for a numerator.

## An exact condition on the common numerator

Use the 259-coordinate first-equation chart and its original numerator numbering. The three-hyperplane substitution leaves 25 denominator coordinates and 231 numerator coordinates. On the affine target chart the original denominator scale \(v_0\) is nonzero. Suppose the numerator coordinate \(u_{28}\) is nonzero. Four of the 1837 remaining coefficient equations are products of this coordinate with linear denominator forms. Imposing those forms leaves 21 denominator coordinates. Two further product equations leave 19. The next product forces the original \(v_0=0\), a contradiction. Thus every common numerator on this chart satisfies \(u_{28}=0\). These steps start from both ordinary identities on a single numerator with the specified source.

## Finiteness over the complex numbers

Form the integer coefficient matrix of the 25 actual denominator polynomials after imposing the hyperplanes. Subtract pivot rows and halve coefficientwise even rows until the reductions are independent over the binary field. The replay tracks an invertible rational matrix \(T\) with \(T D=2^h D'\). Changing projective coordinates by its transpose preserves the rational generic fiber. Transform the 28 rational denominator consequences into these coordinates and take primitive integer combinations. In the special fiber at 2, equations which are squares of linear forms cut the ambient vector space to 12 coordinates, with nine residual quadrics.

In degrees three and four, multiply each quadratic by all monomials of complementary degree. Any relation modulo two among the resulting rows is an integral combination with every coefficient even. Dividing by two gives another necessary integral equation for the same rational generic fiber. Repeating gives the following independent binary rows. Three bits of precision suffice for the two divisions. After restriction to the 12 coordinates, the cubic and quartic ranks are 114 and 742.

| Degree | Initial rows | Rank modulo 2 | Rank after one division round | Rank after two |
| --- | ---: | ---: | ---: | ---: |
| 3 | 700 | 690 | 698 | 700 |
| 4 | 9100 | 8485 | 8659 | 8722 |

Five verified identities of the form \(LM=0\) split the quadratic support into six leaves over the algebraic closure of the binary field. At each leaf a homogeneous binary hyperplane misses the simultaneous zero set of the necessary equations. The table records the rank of their monomial multiples on that hyperplane. Each rank is the full number of monomials of that degree. Thus the restrictions cannot vanish simultaneously at a projective point, over any field extension. A positive-dimensional projective component would meet every hyperplane.

| Leaf | Vector coordinates | Hyperplane coefficient bitmask | Degree | Full rank |
| --- | ---: | ---: | ---: | ---: |
| 0 | 9 | 278 | 7 | 3432 |
| 1 | 7 | 45 | 6 | 462 |
| 2 | 10 | 440 | 7 | 6435 |
| 3 | 7 | 38 | 5 | 252 |
| 4 | 6 | 27 | 6 | 210 |
| 5 | 6 | 25 | 5 | 126 |

The original integral quadrics and the divided homogeneous equations define a projective model over the integers localized at 2. Its generic fiber is the rational quadratic locus, since every added equation is a rational combination of polynomial multiples of those quadrics. Its geometric special fiber is finite. Proper upper semicontinuity of fiber dimension gives the same upper bound after extending the generic fiber to the complex numbers. [Stacks Project, Lemma 37.30.5](https://stacks.math.columbia.edu/tag/0D4I)

## The five specialization points

On each leaf normalize its disjoint hyperplane form to one. The finite-degree row reductions express multiplication by each affine coordinate as a binary matrix on a spanning set of monomials. Truncation can make the matrices fail to commute. The commutators and all their multiples evaluate to zero at every actual point, so the replay quotients by their span closed under coordinate multiplication. It then verifies for each affine coordinate that \(x^{4\cdot 2^e}=x^{2^e}\) for some \(e\). Over a field this implies \(x^4=x\). All geometric points are therefore defined over \(\mathbb F_4\). Direct enumeration and normalization in the original 25 physical-basis coordinates gives the following complete list, with duplicates between leaves removed.

Here \(\omega^2+\omega+1=0\). The pair of bitmasks \((a,b)\) represents the vector with coordinate \(a_i+\omega b_i\) at position \(i\), with the least significant bit at position zero. The first nonzero coordinate is one.

| Constant bitmask | Coefficient of ω | Residue field |
| ---: | ---: | --- |
| 1081344 | 0 | binary |
| 573520 | 0 | binary |
| 4902984 | 0 | binary |
| 1724488 | 1724496 | four-element field \(\mathbb F_4\) |
| 24 | 1724496 | four-element field \(\mathbb F_4\) |

The last two rows are conjugate. Different characteristic-zero points may specialize to the same row, and a row may have no characteristic-zero lift. The next existence test is to isolate or rule out a lift above each orbit, enforce \(v_0\ne 0\), and solve the original two identities for a common numerator. The other seven denominator cases retain their previous bounds.

## Replay

From the repository root, run the following command. It reconstructs the inputs from the protected polynomial.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_three_factor_finite.py
~~~

[Main verification](nonic_three_factor_finite.py) · [Integer divisions and binary polynomial arithmetic](nonic_binary_macaulay.py) · [Geometric residue fields](nonic_three_factor_residues.py)
