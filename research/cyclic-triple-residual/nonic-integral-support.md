# Common numerators and integral supports in the base family

Fix the affine 27-parameter family of representatives of the [distinguished degree-nine class](nonic-moving-repair.md). Their remainders modulo the protected sextic are polynomials \(d\) in the five base variables \(X=X_0,x=X_1,y=Y_0,a=Y_1,z=Y_2\). Write \(w=X_2\). All statements below concern this affine family over an algebraically closed field of characteristic zero.

## The common-numerator test

The [replay](nonic_common_field.py) writes the two ordinary identities, after solving the first-equation lift, as
\[
d(\operatorname{div}a_0-b(\beta))-a_0(d)=0,\qquad
d\operatorname{div}b-b(d)=0.
\]
Here \(a_0\) is the degree-ten numerator field and \(b\) is its degree-seven companion. Reduce the Koszul fields jointly in the order \((b,a_0)\). Of their 231 pivots, 174 project to independent \(b\)-directions and 57 change only \(a_0\). Each denominator direction carries its own particular lift. Imposing divisibility of \(9s=9b-E\operatorname{div}b\) restricts the associated fields together. Every resulting basis vector passes both linear first-equation identities. A dense evaluation checks the coefficient arrays against the original four polynomial identities.

| Factor required of all components of \(s\) | Denominator parameters | Field parameters including all 57 remaining freedoms | Total | Result over the rationals |
| --- | ---: | ---: | ---: | --- |
| \(Xy^2\) | 27 | 80 | 107 | Inconsistent |
| \(y^2\) | 27 | 99 | 126 | Inconsistent |
| \(Xy\) | 27 | 105 | 132 | Inconsistent |

Each elimination ends with the constant one as an exact rational consequence. Together with the previous divisibility tests this rules out every common monomial factor of degree at least two. Any higher-degree monomial has a quadratic divisor. The unconditioned field and the simple factors \(X\) and \(y\) require further tests.

## Every base denominator is geometrically irreducible

The coefficient of \(X^5z^4\) is 2940 everywhere on the affine family. For a factorization \(d=fg\) into symmetry eigenpolynomials, take the factor of smaller degree \(1\leq e\leq4\). Enumerate its weight and the complementary weight. A monomial in each factor must multiply to \(X^5z^4\). For each allowed degree and weight there is exactly one such pair. Normalize the coefficient in \(f\) to one. Its partner in \(g\) is 2940.

Project the coefficients of \(fg\) to the quotient by the 27 homogeneous denominator directions and equate them to the distinguished affine origin there. This is equivalent to membership of the product in the family. The [factorization replay](nonic_base_irreducibility.py) obtains 2, 3, 4 and 5 possible charts in degrees one through four. Rational linear consequences and exhaustive branching on equations of the form \(vL=0\) close all 14 charts. The replay checks the product in every branch and passes a dense, independently multiplied, known factorization in each chart as a positive control.

To include factors permuted by symmetry, let the effective diagonal group \(G=\mu_3\times\mu_2\) act on the irreducible factors of a hypothetical reducible \(d\). Multiplicities are constant on orbits. The product of distinct factors in an orbit is an eigenpolynomial. If any such product is proper, it and its complement produce one of the excluded charts. The remaining possibility is one orbit of distinct factors, each with multiplicity one. Its cardinality divides both 6 and 9, so in the reducible case it consists of three cubics. A generator \(\sigma\) of \(\mu_3\) cycles them. Their product is a scalar multiple of \(f\,\sigma(f)\,\sigma^2(f)\), which is invariant under \(\sigma\). The pinned denominator has cubic weight one, ruling out this last possibility.

The [exceptional-surface calculation](nonic-exceptional-forms.md) lifts integrality to the protected sextic and finds two holomorphic forms in the target character.

## Replay

Run from the repository root with NumPy and SymPy and the original project dependencies.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_common_field.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_base_irreducibility.py
~~~
