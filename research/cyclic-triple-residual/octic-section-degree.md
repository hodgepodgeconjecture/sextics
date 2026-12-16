# A field-degree bound on the finite octic section

Every closed point of the finite section $l_1=0$ of the 62 necessary invariant octic quadrics has residue field of degree at least 19 over $\mathbb Q$. More precisely, at each dyadic place of its field of definition the absolute ramification index must be at least 19. This is an arithmetic restriction on points of this section. The polynomial degree of the denominator under study is eight.

There is a consequence for the full projective zero set of the 62 quadrics. Every projective integral curve defined over $\mathbb Q$ in that zero set has degree at least 19 in the given projective coordinates. The [finite-section result](octic-projection-line.md#a-finite-section-for-the-next-search) ensures that such a curve cannot be contained in $l_1=0$. Its hyperplane section has length over $\mathbb Q$ equal to the degree of the curve. Indeed multiplication by $l_1$ is injective on the homogeneous coordinate ring, so the Hilbert polynomial of the section is the first difference of the curve's Hilbert polynomial. Every point in the section contributes a positive local length times its field degree. This gives the claim, including nonreduced hyperplane intersections.

## Raising valuation bounds

The [two-residue proof](octic-two-residue-points.md) forces the reduced center to be $P$ or $Q$. Normalize its unit center coordinate to one, and use the 35-coordinate model of the [moving-center calculation](octic-moving-centers.md). Make the same two coordinate subtractions as in the [two-thirds calculation](octic-third-index.md). All 32 normals and both center displacements initially have positive valuation. If a solution is defined over a dyadic local field of absolute ramification index $d$, their valuations belong to $(1/d)\mathbb Z\cup\{+\infty\}$, with $v(2)=1$.

Fix a positive integer $e$ divisible by $d$. Store an integer $m_j$ for each of the 34 coordinates other than the homogenizing coordinate $h$. At each step the invariant is $v(x_j)\ge m_j/e$. Initially $m_j=1$. Give $h$ weight zero and each other coordinate weight $m_j/e$. Use compatible roots of two in an extension to scale the coordinates and reduce the equations. Every genuine point gives a residue solution with $h=1$.

The replay uses weighted initial equations of the 62 quadrics and of the same nine groups of cubic multiples as in the two-thirds calculation. It cancels the cubic coefficients of every monomial without $h$. Each resulting cubic is divisible by $h$, which is a unit on the chart, so division supplies additional quadrics. It covers the quadratic equations by linear spaces over the binary field, restricts the cubic equations to their $h=1$ charts, and tests the resulting ideals over an algebraic closure. For each normalized coordinate $x_j$ it inverts $x_j$ in each chart where that coordinate can be nonzero. If all such charts give the unit ideal, $x_j$ has zero residue. Its original valuation is strictly above $m_j/e$ and hence at least $(m_j+1)/e$. All bounds certified in the same pass may be raised together. No choices of residue-field elements or digits of a uniformizer are needed.

There are two successful exits. Empty charts rule out the point. Alternatively the center bounds can enter one of the regions with an already empty geometric fiber, namely both displacements of valuation at least $1/2$ above $P$, or the first of valuation at least $1/2$ and the second at least one above $Q$. The implementation stops raising individual floors at or above $3/2$. Reaching that cutoff gives no exclusion by itself. The verifier requires an empty chart system or the earlier geometric result.

At $P$ with $e=16$ the unrestricted leading equations eventually allow every remaining coordinate to attain its lower bound. Split by the smaller actual center valuation $m/16$. Values at least $1/2$ have already been excluded. For $m=1,\dots,7$, assign both centers a lower bound $m/16$ and invert the normalized coordinate of one center attaining the minimum. Either center can do so, giving 14 charts. The intersection of the two choices when both attain the minimum causes no problem. The same valuation argument eliminates every chart.

The script checks both residues for $e=9,10,\ldots,18$. Every $1\le d\le18$ divides at least one of those ten integers. At indices 17 and 18 both endpoints terminate with an empty leading system. This proves the local claim without any restriction on residue degree. If a point were defined over a number field of degree at most 18, completion at a place above two would provide a local field of ramification index at most 18. This proves the global field-degree bound.

## Replay

Run from the repository root after the moving-center verification.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_section_degree.py
```

## A global test for emptiness

A scheme-length upper bound of 18 would now exclude the entire finite section, since a single closed point contributes at least 19. There is also a test that avoids determining the degree at which the Hilbert function stabilizes. It suffices to bound the dimension of the degree-16 piece of the homogeneous coordinate ring by 16.

To see this, take a putative point and divide all its homogeneous coordinates by a nonzero coordinate. Let $V_n$ be the rational span in its residue field of all products of at most $n$ of these ratios. Then $V_0=\mathbb Q$. If $V_{n+1}=V_n$, multiplication by every ratio preserves $V_n$, so it already contains the algebra they generate. That algebra is the residue field, since the ratios are algebraic and generate it. Otherwise the dimension increases by at least one. A point of field degree at least 17 therefore gives $\dim V_{16}\ge17$. Evaluation of degree-16 forms surjects onto $V_{16}$ by homogenizing with the chosen nonzero coordinate.

A rank certificate for reductions of integral homogeneous relations valid on this section would give the corresponding rank lower bound over $\mathbb Q$. A dense calculation in the 35 section coordinates has $\binom{50}{16}=4{,}923{,}689{,}695{,}575$ monomials, so obtaining a small spanning set through elimination is the outstanding computational step. The [global length calculation](octic-global-length.md) gives smaller linear and quartic tests, bounds the scheme length, and rules out pure-center equations through degree five in the homogeneous ideal. Its exact length, existence of a higher-degree point, compatibility with a shared numerator, and the protected certificate remain open.
