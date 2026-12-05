# Two local factors of the three-hyperplane denominator model have zero generic rank

The [finite model](nonic-finite-three-factor.md) for the ordinary degree-nine construction has four closed points above 2. The local factor at the conjugate pair and the factor at the binary point with mask 1081344 both vanish after inverting 2. Every characteristic-zero denominator on these three hyperplanes must specialize to one of the two remaining binary points and have absolute ramification index at least eight at every place above 2. In particular its projective field of definition has degree at least eight over the rationals. All statements concern the 28 necessary denominator quadrics. A surviving denominator still has to satisfy the original affine condition and admit a common numerator for the protected source.

| Residue point in the physical coordinates | Characteristic-zero result |
| --- | --- |
| Binary mask 1081344 | Rank zero |
| Binary mask 573520 | Rank open. Two possible projective first directions, both requiring absolute ramification index at least eight |
| Binary mask 4902984 | Rank open. Absolute ramification index at least eight for any lift. Indices eight through twelve require a single first direction |
| Conjugate masks (1724488, 1724496) and (24, 1724496) | Rank zero |

## The local test

Work in a finite extension of the 2-adic field and normalize the valuation by \(v(2)=1\). Fix the first unit projective coordinate to one. Lift the residue point to \(p\) using the unramified coefficients \(0,1,\omega,1+\omega\) with \(\omega^2+\omega+1=0\). All remaining displacements from \(p\) have positive valuation. Both algebraic conjugates are addressed by checking either representative over the unramified quadratic field.

Take integral polynomial equations \(F\) and retain both their translated reductions \(F(p+x)\bmod 2\) and the constants \(F(p)/2\bmod 2\). Select a unit Jacobian minor, with columns indexed by the dependent coordinates. The selected equations express those coordinates as convergent formal series in the free coordinates near the point. One can construct the series one degree at a time in the maximal ideal by solving the same invertible linear system for each correction. Modulo two their constant term vanishes. The constant term of each dependent coordinate divided by two is obtained by solving the minor against the selected constants. Substituting it into the remaining equations corrects their divided constants. Every true lift is on this formal graph.

For degree \(d\), the calculation retains **all** coefficients below degree \(d\) in the free coordinates. Only the degree-\(d\) coefficients are restricted to an already necessary space of first directions. Row elimination and multiplication by free-coordinate monomials give combinations for which every lower coefficient vanishes modulo two. A row of the resulting matrix is a pair \((H,b)\) consisting of a degree-\(d\) form on the possible directions and the corrected constant divided by two. All field row operations can be lifted to integral ones. Positive-degree multipliers give zero divided constant. Coefficients above the truncation cannot affect any retained column.

Let \(r\) be the least valuation of the free displacements and normalize their leading vector by dividing by a coordinate of valuation \(r\). When the tangent equations have been imposed and \(r<1/2\), the ambient leading vector is the image in the Jacobian kernel. The comparison used in the tests is the following.

- A row \((0,1)\) forces \(r<1/d\). For \(r>1/d\) its constant has strictly smallest valuation. At equality its top form vanishes on the direction and its constant still cannot cancel.
- Once \(r<1/d\), every retained degree-\(d\) form vanishes on that leading vector. Terms with even coefficients and positive degree have valuation greater than one; terms of higher degree have valuation greater than \(dr\).
- The same comparison in degree two first excludes \(r\geq 1/2\). Normalize by \(\sqrt 2\) in an extension and impose the resulting affine quadrics on the tangent coordinates. Extracting squares forces their homogenizing variable to vanish, although a lift requires it to be one. A lift with every free displacement zero is excluded by the same constant test.

The equations are the original quadrics and integral cubic and quartic consequences obtained by coefficientwise division of even relations. The [series calculation](nonic_local_series.py) substitutes pivot equations recursively. Equal-degree replacements eliminate a dependent linear variable; nonlinear replacements raise the degree. The [main replay](nonic_local_factors.py) checks the input from the protected polynomial.

## The conjugate pair

The quadratic conditions leave two first-direction coordinates \(s_0,s_1\). In degree four row reduction gives \((s_1^4,0)\) and \((0,1)\). Hence \(r<1/4\) and \(s_1=0\). In degree six, restricted to this line, the two independent rows are \((s_0^6,0)\) and \((0,1)\). They would require \(r<1/6\) and \(s_0=0\), in contradiction with a nonzero leading vector. No finite extension, regardless of ramification, gives a point above this orbit.

## Binary point 1081344

The first direction has ones exactly at physical indices 3 and 4. Take \(t=z_4\), fix the anchor, and impose successively
\[
z=p+c_1t+\cdots+c_kt^k+t^k y,\qquad v(y_i)>0 .
\]
The parameter and anchor have no free \(y\) coordinate. Use \(w=2/t^E\), which has positive valuation in the indicated chart.

For each original polynomial the computation substitutes this expression, uses \(2=t^Ew\), and retains a bounded number of powers of \(t\). At each order it eliminates the leading polynomial coefficients in \((w,y)\), aligning earlier pivots by powers of \(t\). Binary addition is performed with carries: coincident terms add to the corresponding term times \(t^Ew\). A row divisible by \(t^h\) gives a necessary equation after division, since \(t\) is nonzero. With cutoff \(N\) the divided row is known through order \(N-h\). The replay checks this bound before using any jet. Six coefficient bits suffice because \(N<6E\). The exact equation \(t^Ew=2\) is included throughout. [Curve calculation](nonic_local_curve.py)

| Known curve degree \(k\) | \(E\) | Result on the next leading vector |
| ---: | ---: | --- |
| 1 | 2 | Its \(t\)-coordinate is nonzero. A pure divided constant in degree five forces \(v(t)<1/5\). The nonzero entries of \(c_2\) are 3, 14, 19. |
| 2 | 4 | The nonzero entries of \(c_3\) are 3, 14, 19. |
| 3 | 4 | The nonzero entries of \(c_4\) are 0, 1, 3, 7, 13, 21. |
| 4 | 4 | The only allowed leading vector is zero. |

Each displayed coefficient has value one at the listed indices. In the last three charts, \(v(w)=1-4v(t)>v(t)\), so \(w\) has zero leading coordinate. When the remaining direction is a line with nonzero \(t\)-coordinate, all ratios \(y_i/t\) are integral and their residues are the entries of the next coefficient. This justifies passing to the next chart even for arbitrarily ramified lifts. The last chart contradicts the existence of a leading vector.

## Binary point 573520

The quadratic conditions give a two-dimensional space of possible first directions. Take the unique row-reduced binary basis \(d_0,d_1\) and use the displacement in the first pivot coordinate as \(t\). The displacement in the other pivot coordinate is exactly \(tu\). On this chart write the remaining displacements as \(t(d_0+u d_1+Z)\), with every normal coordinate of \(Z\) of positive valuation. Since \(v(t)<1/2\), the auxiliary coordinate \(w=2/t^2\) also has positive valuation. The variables of positive valuation are therefore \(t,w,Z\). The parameter \(u\) is integral and its residue may belong to any finite extension.

Use the divided equations from the curve calculation and translate the normal coordinates along this whole line. Their constant terms vanish as polynomials in \(u\) modulo two. Any even coefficient in the translated polynomial contributes a factor \(t^2w\), which has normal degree three. Through normal degree two the Jacobian and the quadrics can therefore be calculated over \(\mathbb F_2[u]\). The smallest valuation of the normal variables is at most \(v(t)<1/2\), so their nonzero leading vector satisfies the linear equations. An identity cancelling the polynomial linear terms gives a necessary quadratic equation on that vector. This cancellation takes account of possible higher digits of the ratio \(u\).

Over \(\mathbb F_2(u)\) the Jacobian kernel has dimension ten. Restrict to this kernel and eliminate the linear parts. In the resulting quadrics, combinations consisting only of squares first cut the dimension to one and then to zero. Before extracting square roots of coefficients, substitute \(u=v^2\). Over the geometric residue field this covers every parameter value. The replay records every polynomial inverted during the reductions. Their only possible irreducible factors are \(u\), \(u+1\), and \(u^2+u+1\). Thus only their roots and the missing point of the projective chart require separate tests.

At \(u^2+u+1=0\), first eliminate the linear terms over the localization of \(\mathbb F_2[u]\) at this prime, dividing only by units. Then evaluate the resulting quadratic identities at the quadratic residue and restrict them to the full specialized Jacobian kernel. Successive square equations leave zero tangent directions. The reciprocal parameter chart gives the same contradiction at infinity. Thus only the two binary ratios \(u=0,1\) remain. [Parameter calculation](nonic_local_pencil.py) · [Polynomial row operations](nonic_binary_polynomial_rows.py)

At each of these ratios \(c\), use the chart with fixed first coefficient \(d_0+c d_1\). This keeps the displacement of the ratio as a variable. Eight coefficient bits and a cutoff of 15 powers of \(t\) suffice after the divisions. The quadratic tests leave respectively one and two independent leading coordinates. In both cases the degree-six space contains the row \((0,1)\). Thus some nonzero displacement in this chart has valuation strictly between zero and \(1/6\). Every chart coordinate belongs to the original local field, so its absolute ramification index is at least seven.

At ratio one a degree-seven pure divided constant improves the strict inequality to \(r<1/7\). At ratio zero let \(s\) be coordinate 6 of the first chart. The only possible leading vector has ones at coordinates 6 and 20, so \(v(s)=r<1/6\). Introduce \(b=2/s^6\), write coordinate 20 as \(s(1+Y_{20})\), and write each remaining displacement except coordinate 6 as \(sY_i\). All the new coordinates have positive valuation. Through order seven in \(s\), the recorded integral monomials in the preceding chart suffice. The degree-two equations in the new chart leave a plane whose two independent leading coordinates are \(s,b\). In degree four the rows are \((s^3b,0)\) and \((0,1)\), where the letters in the top form denote leading coordinates. If the absolute ramification index were seven, both \(s\) and \(b\) would have valuation \(1/7\). Since no positive valuation could be smaller, both leading coordinates would be nonzero, contradicting \(s^3b=0\). This excludes index seven at both ratios. [Second chart](nonic_local_seventh.py)

## Binary point 4902984

At 4902984 the quadratic test leaves four direction coordinates. A degree-four pure divided constant forces \(r<1/4\). Fourth powers successively impose \(s_0=0\) and \(s_1=s_2\). On the resulting plane the degree-six calculation gives a pure divided constant, so \(0<r<1/6\). The value group of a field with absolute ramification index \(e\) is \(\tfrac1e\mathbb Z\), which implies \(e\geq7\).

To test the endpoint \(e=7\), parameterize this last plane by a row-reduced binary basis as at 573520. Take \(t\) to be the pivot displacement and use \(w=2/t^6\). The inequality above would force \(v(t)=v(w)=1/7\), so both must appear with nonzero coordinates in the leading vector. Over the rational function field of the direction ratio, the linear equations leave ten coordinates. Two rounds of square equations reduce this to four and then three. The \(t\) coordinate vanishes on all three. The exceptional polynomials are again supported at \(u=0,1\) and \(u^2+u+1=0\). The localized tests at zero, the quadratic roots, and infinity also force the \(t\) coordinate to vanish.

At the sole remaining ratio, one, fix the first coefficient and allow the displacement of the ratio as a variable. The quadratic equations leave five leading coordinates. The degree-five row space on these coordinates contains \((t^4w,0)\). At index seven the smallest chart valuation is \(1/7<1/5\), so this form must vanish, contradicting the two required nonzero coordinates. Consequently every lift at 4902984 requires \(e\geq8\). More generally, for \(8\leq e\leq12\), the inequality \(0<v(t)<1/6\) still forces \(v(t)=1/e\). The \(t\) coordinate must therefore occur in the leading vector, so only ratio one can occur at these indices. The same necessary equations allow higher ramification elsewhere in the pencil.

A nonzero finite algebra over \(\mathbb Q_2\) has a maximal ideal with a finite residue extension. Thus absence of all finite-extension points above a given special point proves zero rank for its completed local factor after inverting 2. The two remaining ranks, the original numerator equations, and the full certificate remain open.

## A finite computation for the two remaining factors

Let \(B\) be either completed local factor, \(C=B/2B\), and \(\mathfrak n\) the maximal ideal of \(C\). For this calculation use all 28 original quadrics, the ten divided cubics, and all 237 added quartics. On the full Jacobian kernel, eliminate lower-degree terms and include all monomial multiples through degree four. With zero divided-constant tags this gives the full degree-\(d\) space of relations of \(\operatorname{gr}_{\mathfrak n} C\) at each tested degree. Indeed every formal coefficient multiplying a generator may be truncated to the tested degree. The residue fields of these two points are binary.

| Mask | Dimensions in degrees 0, 1, 2, 3, 4 | Dimension of \(C/\mathfrak n^5\) |
| --- | --- | ---: |
| 573520 | 1, 14, 87, 313, 727 | 1142 |
| 4902984 | 1, 10, 48, 151, 356 | 566 |

These dimensions measure the truncated special fiber. To test for zero generic rank directly, seek an exponent \(k\) for which \(2^kB/2^{k+1}B=0\). Nakayama's lemma then gives \(2^kB=0\); conversely such an exponent exists whenever the finite \(\mathbb Z_2\)-module \(B\) has rank zero. To make a computation modulo \(2^{k+1}\) finite in the chart coordinates, first obtain \(H\) with \(\mathfrak n^H=0\). The maximal ideal \(\mathfrak m\) of \(B\) then satisfies \(\mathfrak m^{H(k+1)}\subseteq 2^{k+1}B\). The index \(H\) and the mixed-characteristic quotient remain to be calculated. [Stacks Project, Nakayama’s lemma](https://stacks.math.columbia.edu/tag/00DV)

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_local_factors.py
~~~

The [modulo-four and shared-numerator calculation](nonic-mod-four-target.md) bounds the doubled layer at 4902984 and imposes a third-coefficient condition directly from the protected identities.
