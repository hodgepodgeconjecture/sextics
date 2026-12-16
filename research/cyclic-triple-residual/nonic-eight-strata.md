# The eight common-numerator cases and a dyadic obstruction

The 27-parameter ordinary base-denominator family admits no certificate whose projective denominator coordinates are rational or lie in a quadratic number field. The numerator may have arbitrary complex coefficients. The complex candidate locus has dimension at most nine, improving the previous upper bound of ten. Existence over a higher-degree number field is open.

The [three-factor calculation](nonic-finite-three-factor.md) sharpens the last case to a finite complex denominator locus and identifies all five geometric residue points of its necessary equations through degree four.

## Direct test in the eight cases

Use the three linear forms \(L_1,L_2,L_3\) in the order of the [three product identities](nonic-integral-support.md). A case specifies exactly which forms vanish. When a form is nonzero its corresponding numerator coordinate must vanish. The two ordinary identities always use the same remaining numerator coordinates.

| Vanishing forms | Affine denominator parameters | Free numerator coordinates | Numerator matrix rank | Rank with source | Upper bound on complex candidate dimension |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 27 | 228 | 228 | 229 | 9 |
| First | 26 | 229 | 229 | 230 | 8 |
| Second | 26 | 229 | 229 | 230 | 8 |
| Third | 26 | 229 | 229 | 230 | 8 |
| First and second | 25 | 230 | 230 | 231 | 7 |
| First and third | 25 | 230 | 230 | 231 | 7 |
| Second and third | 25 | 230 | 230 | 231 | 7 |
| All three | 24 | 231 | 231 | 232 | 6 |

The two rank columns refer to one specified rational denominator in each case. The [replay](nonic_eight_strata.py) verifies its exact vanishing pattern. The augmented matrix has full column rank at 101, hence also over the rationals. Its nonzero maximal minor excludes a Zariski-open subset of that case. A solution must satisfy every coefficient row.

The last column bounds each entire case. Use the 28 homogeneous quadrics previously obtained by eliminating 6468 mixed products over the rationals. They are necessary for a common numerator over any characteristic-zero extension. Substitute each linear denominator chart. Integer row subtraction and division by integer content give a rationally equivalent collection of integral quadrics. In characteristic two, eliminate all cross terms from linear combinations. Any resulting sum of squares is a square of a linear form. Its vanishing imposes that linear form over the algebraic closure. Restrict and repeat. In case order given by masks 0 through 7 (the first form has bit zero), the remaining vector-space dimensions are 11, 9, 10, 8, 10, 8, 9, 7. The numbers of independent residual quadrics are 1, 0, 1, 0, 1, 0, 1, 0. These projective special-fiber dimensions bound the characteristic-zero dimensions by upper semicontinuity for the projective family over the local ring at 2. [Stacks Project, Lemma 37.30.5](https://stacks.math.columbia.edu/tag/0D4I)

Repeating the mixed-product elimination separately in each case produces precisely 28 independent denominator quadrics. Its mixed matrix has rational rank 1810 when the third form is nonzero and 1808 when it vanishes. The restrictions of the original 28 quadrics remain independent at 101 on every chart. These restrictions already belong to the new elimination space, so equality of dimensions proves that they span it over the rationals. Further progress on the complex locus requires additional compatibility conditions on the products or a separate obstruction.

## Why no rational or unramified denominator can work

Let \(K\) be a finite unramified extension of \(\mathbb Q_2\). Normalize any proposed projective denominator vector to have integral entries with at least one unit. At every step track its image in the original coordinates modulo the uniformizer 2. If every admissible residue maps to zero there, the original vector could not be primitive.

In a single step, let \(C\) be a binary column basis for a linear space containing the reduced candidate vectors. Choose pivot rows on which \(C\) is the identity and write \(E\) for the complementary coordinate columns. Every integral vector with residue in this space can be written \(Cs+2Et\). Indeed, take \(s\) to be the entries in the pivot rows. The difference in each remaining row is divisible by 2. Transform the quadrics and again take integral combinations whose reductions are independent. All transformed equations are necessary for the original point.

For \(K=\mathbb Q_2\), exhaustive enumeration gives the following counts. Two implementations agreed on every nonzero binary vector in each of the three models. The checked-in [binary replay](nonic_dyadic_denominators.py) splits the variables into two halves and evaluates all assignments.

| Model | Nonzero binary roots | Roots with primitive original coordinates | Dimension of their binary span |
| --- | ---: | ---: | ---: |
| Original | 1535 | 1535 | 11 |
| First change | 6143 | 6128 | 15 |
| Second change | 2559 | 0 | 0 |

The [geometric residue replay](nonic_unramified_denominators.py) also covers every finite residue-field extension. In the first two models, square relations force every geometric residue into the same respective 11- and 15-dimensional linear spaces. In the third model they leave 24 coordinates. A tree of 24 further splits uses explicitly verified identities \(LM=0\), with each product an exact linear combination of the current quadrics. Restriction and further square relations at all 25 leaves force the image in the original residue coordinates to vanish. This excludes every unramified completion at 2.

## The ramified quadratic fields

For \(\pi^2=2a+2b\pi\), coefficients are stored as pairs \(x+y\pi\). Each of the six choices in the table is Eisenstein, and \(\pi\) is a uniformizer. Every ramified quadratic extension of \(\mathbb Q_2\) occurs. The square class is that of \(b^2+2a\). The unramified quadratic extension was covered above. [Classification of quadratic extensions of \(\mathbb Q_2\), section 1.4](https://math.dartmouth.edu/~auel/papers/docs/AUEL_underthesiswhole.pdf)

| \((a,b)\) | Square classes represented | Primitive residues before the final lifting test | Residue classes passing that test | Primitive residues after the next change |
| --- | --- | ---: | ---: | ---: |
| \((1,0),(3,0),(5,0),(7,0)\) | \(2,6,10,14\) | 1856 each | 16 each | 0 |
| \((-1,1),(-3,1)\) | \(-1,-5\) | 800 each | 4 each | 0 |

Use the same lattice argument with \(\pi\) in place of 2. Before each reduction, a row whose constant coefficients are all even can be multiplied by \(a/\pi\). The new coefficient pair is \((ay-bx,x/2)\). These operations preserve the equations over the local field.

One step requires lifting residues from \(\pi\) to \(\pi^2\). Write a row as \(F+\pi G\) with integer quadratic forms. If the binary residue is \(z\), any lift \(z+\pi h\) must satisfy
\[
J_F(z)h+G(z)=0\quad\text{over }\mathbb F_2.
\]
Here every integer entry of \(F(z)\) is even, hence divisible by \(\pi^2\). The computation retains exactly the residue classes with consistent linear systems, then uses their span for the next lattice change. In each field the next model has zero roots primitive in the original coordinates. The [ramified replay](nonic_quadratic_denominators.py) reconstructs the integral quadrics and checks all six cases.

A number field of degree at most two embeds in a completion at 2 of local degree at most two. Since all those completions have been excluded, a denominator defined projectively over such a number field cannot produce the target, regardless of the field of definition of a putative numerator. More generally, an algebraic denominator in this family requires ramification at every place above 2 of its projective field of definition, and local degree at least three at every such place. The eight-case calculation concerns this family of degree-nine denominators. The protected complex certificate remains open.

## Replay

From the repository root with NumPy, SymPy and the project dependencies, each script below independently reconstructs the exact coefficient system before testing it.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_eight_strata.py --reproject
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_dyadic_denominators.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_unramified_denominators.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_quadratic_denominators.py
~~~
