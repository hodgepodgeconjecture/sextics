# Two local factors of the three-hyperplane denominator model have zero generic rank

The [finite model](nonic-finite-three-factor.md) for the ordinary degree-nine construction has four closed points above 2. The local factor at the conjugate pair and the factor at the binary point with mask 1081344 both vanish after inverting 2. Every characteristic-zero denominator on these three hyperplanes must specialize to one of the other two binary points. All statements concern the 28 necessary denominator quadrics. A surviving denominator still has to satisfy the original affine condition and admit a common numerator for the protected source.

| Residue point in the physical coordinates | Characteristic-zero result |
| --- | --- |
| Binary mask 1081344 | Rank zero |
| Binary mask 573520 | Rank open; first direction lies in a two-dimensional vector space |
| Binary mask 4902984 | Rank open; absolute ramification index at least seven for any lift |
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

## Remaining binary points

At 4902984 the quadratic test leaves four direction coordinates. A degree-four pure divided constant forces \(r<1/4\). Fourth powers successively impose \(s_0=0\) and \(s_1=s_2\). On the resulting plane the degree-six calculation gives a pure divided constant, so \(0<r<1/6\). The value group of a field with absolute ramification index \(e\) is \(\tfrac1e\mathbb Z\), which implies \(e\geq7\). At 573520 the first-direction space has dimension two; the preceding index-three exclusion still applies.

A nonzero finite algebra over \(\mathbb Q_2\) has a maximal ideal with a finite residue extension. Thus absence of all finite-extension points above a given special point proves zero rank for its completed local factor after inverting 2. The two remaining ranks, the original numerator equations, and the full certificate remain open.

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_local_factors.py
~~~
