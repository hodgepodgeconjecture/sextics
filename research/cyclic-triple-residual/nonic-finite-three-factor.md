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

## A direct search for a complex lift

The union of the nonzero physical coordinates across all five points is
\(W=\{3,4,6,12,14,15,17,19,20,22\}\). Allow arbitrary complex coefficients on those ten axes and on any one additional axis. For each of the 15 choices, the 28 restricted quadrics times the 11 coordinate variables span **all 286 cubics** modulo 101. A full-rank integral minor gives the same rank over the rationals. Since the span contains each coordinate cube, none of these spaces contains a complex projective denominator. Any actual lift must acquire at least two nonzero physical coordinates outside \(W\), both invisible in its residue.

## An obstruction with arbitrary residue degree

Every algebraic denominator in this case requires **absolute ramification index at least four at every place above 2** in its projective field of definition. The earlier obstruction excluded all unramified completions and all quadratic completions. The new calculation excludes indices two and three with arbitrary residue degree. It excludes projective denominators defined over any cubic number field, even if the numerator has coefficients in a larger field.

Normalize the valuation by \(v(2)=1\). Normalize a putative denominator vector by the first coordinate that is nonzero at its residue point. Let \(p\) denote the coordinatewise lift of that residue with entries \(a+b\omega\), where \(a,b\in\{0,1\}\) and \(\omega^2+\omega+1=0\). We can adjoin the unramified quadratic field for this comparison. Suppose every coordinate of the difference has valuation at least one half. In an extension containing \(t=\sqrt 2\), write the normalized denominator as \(p+t y\) with integral \(y\). Its anchor coordinate has \(y_i=0\).

Use each integral quadratic and 700 integral cubic consequences with independent binary reductions. Write \(J\) for their Jacobian at \(p\) modulo two, \(H(y)\) for the quadratic terms of their Taylor expansions, and \(b=F(p)/2\bmod 2\) for their constant terms after division. Reducing the equations divided by \(t\) first gives \(J\bar y=0\). For any row combination \(\lambda J=0\) over \(\mathbb F_4\), lift its coefficients to the unramified ring. The combined integral linear coefficient is divisible by two. Divide that combined equation by \(t^2=2\) and reduce. The surviving equation is \(\lambda(H(\bar y)+b)=0\). All cubic and higher Taylor terms vanish in this reduction.

Parametrize the tangent kernel with the anchor fixed, introduce a homogenizing variable \(h\), and impose \(\lambda(H(\bar y)+b h^2)=0\). On each of the five systems, repeated extraction of squares of linear forms forces \(h=0\) over the entire algebraic closure. The proposed lift requires \(h=1\). Consequently some normalized coordinate differs from its lift by valuation strictly between zero and one half. An extension with value group \(\tfrac1e\mathbb Z\) and \(e\leq2\) has no such valuation. [Exact lifting test](nonic_three_factor_lifts.py)

### The third-order test

For a putative point over a finite extension with absolute ramification index three, choose a uniformizer \(\pi\). Expand its normalized coordinates as \(p+\pi s+\pi^2 t+\pi^3 h\) modulo \(\pi^4\), choosing digit representatives from its maximal unramified subfield. That subfield has the same residue field. Consequently any cancellation of digit coefficients modulo the residue field introduces a factor of 2, of valuation three in uniformizer units. In the following equations, letters denote the reduced digits, \(C\) is the homogeneous cubic Taylor term, and \(B_H\) is the polar form of \(H\). [Local-field background](https://www.lmfdb.org/knowledge/show/lf.unramified_degree)

\[
Js=0,\qquad Jt+H(s)=0,\qquad
Jh+B_H(s,t)+C(s)+u b=0,\qquad
u=\overline{2/\pi^3}\ne0.
\]

Impose the first two equations and the fixed projective anchor. After extracting squares, the first digit belongs to a linear space of dimension \(k\) as shown below. On independent rows and columns of \(J\), solve the second equation for a particular quadratic expression \(t_0(s)\). For every genuine solution the full second digit belongs to \(t_0(s)+T\), where \(T\) is the tangent kernel with the anchor fixed.

Take the span of the columns of \(J\), the coefficients of \(B_H(s,T)\), and all coefficients of \(C(s)+B_H(s,t_0(s))\). Every term on the left of the third equation except \(u b\) lies in that span. At each of the five points adjoining \(b\) increases the rank by one over \(\mathbb F_4\). These ranks persist over the algebraic closure, so no nonzero value of \(u\) is possible.

| Constant bitmask | Coefficient of ω | First-digit space dimension | Span rank | Rank with b |
| ---: | ---: | ---: | ---: | ---: |
| 1081344 | 0 | 2 | 10 | 11 |
| 573520 | 0 | 4 | 20 | 21 |
| 4902984 | 0 | 5 | 13 | 14 |
| 1724488 | 1724496 | 3 | 13 | 14 |
| 24 | 1724496 | 3 | 13 | 14 |

The replay also checks the Taylor calculation on systems admitting the explicit lifts \(y=\sqrt{2}\) and \(y=\sqrt[3]{2}\). Existence of a lift with higher ramification remains open.

## Four local calculations that decide denominator existence

Write \(z_i\) for the physical homogeneous coordinates. The table of five points gives \(L=z_3+z_{15}+z_{22}=1\) at every listed representative. Intersecting the projective model with \(L=0\) gives a proper closed subscheme with empty special fiber. Its image in the local base is closed, hence empty. Thus the single affine chart \(L=1\) contains the entire model. Both fibers are finite, so the proper quasi-finite model is finite over \(\mathbb Z_{(2)}\). [Stacks Project, Lemma 37.44.1](https://stacks.math.columbia.edu/tag/02LS)

On this chart the values of \((z_3,z_4)\) in table order are \((0,0),(0,1),(1,0),(1,\omega),(1,\omega^2)\). In particular \((z_3,z_4^3)\) labels the four closed residue points by the four different binary pairs. Over \(\mathbb Z_2\) the finite coordinate algebra splits into four local factors, one for each pair. The reduced-special-fiber indicators are the four products obtained by choosing either \(z_3\) or \(1-z_3\), and either \(z_4^3\) or \(1-z_4^3\). [Stacks Project, Lemma 10.153.4](https://stacks.math.columbia.edu/tag/04GH)

For each factor, determine whether its coordinate algebra becomes zero after inverting 2. If all four vanish, the three-hyperplane denominator route is closed over the complex numbers. For a surviving factor, recover its generic points, impose the original affine condition \(v_0\ne0\), and solve the two protected identities for the same numerator. The [local-factor calculation](nonic-local-factors.md) subsequently proved rank zero for the conjugate factor and one binary factor. The two remaining binary factors each require absolute ramification index at least eight at every specialization to that factor. This rules out projective denominators over number fields of degree at most seven throughout the three-hyperplane case.

## Replay

From the repository root, run the following command. It reconstructs the inputs from the protected polynomial.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_three_factor_finite.py
~~~

[Main verification](nonic_three_factor_finite.py) · [Integer divisions and binary polynomial arithmetic](nonic_binary_macaulay.py) · [Geometric residue fields](nonic_three_factor_residues.py)
