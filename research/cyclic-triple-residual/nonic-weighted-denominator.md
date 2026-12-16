# Excluding ramification through 28 at 4902984

Any characteristic-zero denominator on this factor has **even absolute ramification index at least 30**. The [first-displacement calculation](nonic-first-order-parity.md) covers indices through 14. The weighted tests below exclude 16, 18, 20, 22, 24 and 26 for every residue field. At index 28 the [unique first direction](nonic-split-direction.md) reduces the calculation to two cases, both excluded. Whether this factor has a characteristic-zero point remains open. All calculations concern the 28 necessary denominator quadrics for the three-hyperplane ordinary nonic construction.

## The four cases cover all first directions

Use \(v(2)=1\), let \(r\) be the smallest physical displacement valuation and let \(m=er\). The earlier proof gives \(m>0\) even and \(6m<e\), forcing \(m=2\) through index 24. At index 26 both \(m=2\) and \(m=4\) are tested. The first direction lies in the binary plane with basis \(d_0,d_1\). At the residue of \(z_3=1\), the physical coordinates \(z_7,z_{20}\) read off its two coefficients. Write these coefficients as \(a,b\) relative to any element of order \(m\). Their common scaling is immaterial.

| Case | Condition |
| --- | --- |
| Generic | \(ab(a+b)\ne0\) |
| First axis | \(a\ne0,\ b=0\) |
| Equal | \(a=b\ne0\) |
| Second axis | \(a=0,\ b\ne0\) |

The open conditions are imposed by adjoining the inverse of the indicated nonzero polynomial. Thus the generic case includes nonbinary direction ratios in arbitrary residue extensions.

## Integral orders used in the chart

Set \(V=z_6+z_{12}\), \(S=z_0-z_7\), and \(W=V+z_7+z_{13}\). Use the [exact affine-scale identities](nonic-affine-nilpotence.md), which give \(v(SV)=3/2\), \(W/V^2\) of residue one and \(v(z_{23})>2v(V)\). When \(a\ne0\), \(V\) has order \(k=m\), \(S\) has order \(3e/2-k\), and \(W\) has order \(2k\). When \(a=0\), use the lower bound \(k=m+1\) for \(V\) and \(e+1\) for \(S\). In all cases \(z_{23}\) has order at least \(2k+1\). Centering \(V,W\) by subtracting \(2z_3\) leaves their tested residues unchanged since \(2k<e\).

The replay uses all nine independent binary square forms among the physical quadrics. For each square \(L^2=2H_L\) on the denominator, it checks the integer identity and calculates the residue and differential of \(H_L\) at the center. Binary combinations of the roots give more square identities because the cross terms in the divided square are products of roots, each of which vanishes at the binary center. They have zero first differential there. If \(H_L(p)\) is even, then \(L\) has order at least \((e+m)/2\). If the first differential also vanishes on the case being tested, its order is at least \((e+m)/2+1\). Centered physical linear forms vanishing on the first direction have order at least \(m+1\), and every centered physical form has order at least \(m\). The calculation selects an integral linear coordinate basis from these forms, giving priority to the highest proven order. Its change of basis has odd determinant.

## Computing and lifting the residue equations

Choose \(\pi\) with \(\pi^e=2\) after passing to an algebraic closure. For each chosen linear form substitute \(L_i=\pi^{w_i}y_i\). Every \(y_i\) is integral by the bounds in the original field. The homogeneous quadrics in these coordinates and their monomial multiples in degrees three and four give integral rows after division by their common power of \(\pi\). The replay reduces the coefficient vectors modulo \(\pi\), divides dependencies by \(\pi\), and repeats. A carry of two moves a coefficient up by \(e\) digits. The calculation uses 26 digits after normalizing the quadrics. Every emitted row is a necessary equation even if the retained precision does not recover the full row space.

Write \([L]_j\) for the residue of \(L/\pi^j\) when this quotient is integral. The two unit coordinates are \(z_3=1\) and \([z_1]_{e/2}=1\). The affine-scale identities give \([W]_{2k}=[V]_k^2\), including when both sides vanish on the second axis. On the other three charts they also give \([S]_{3e/2-k}[V]_k=1\). Indeed \(z_8/\pi^{e/2}\) has residue one and \(SV=4G/z_8\) with \(G\) of residue one.

The verifier computes a Gröbner basis over \(\mathbb F_2\). When the ideal contains one it obtains multipliers of the supplied equations and checks their sum is exactly one. If the ideal is proper but contains \(y_i^8\), every geometric residue point has \(y_i=0\). This increases the lower bound for the order of \(L_i\) by one because \(L_i\) is in the original field and its original value group is discrete. Repeating the computation with these increased weights retains every possible lift. Discreteness is used for the underlying linear forms before adjoining \(\pi\).

The generic case and both axes are excluded at the initial weights throughout the tested range. The equal direction at indices 16 and 18 is also excluded immediately. At indices 20, 22, 24 and 26, the equal direction with \(m=2\) initially has residue points. Refining the vanishing coordinates excludes it as well. All four cases at index 26 with \(m=4\) are excluded at the initial weights. No numerator equation or bound on numerator poles enters these exclusions.

The [replay](nonic_weighted_denominator.py) starts at the protected polynomial. Its default invocation runs all 28 charts for indices 16 through 26. It uses Python with NumPy, SciPy and SymPy, and Singular 4 on the path (or its executable path in the environment variable SINGULAR).

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_weighted_denominator.py
~~~

## Index 28 on the unique first direction

The [degree-eight relation](nonic-split-direction.md) proves \(a=b\ne0\) at every ramification index. At index 28, parity and \(6m<28\) leave \(m=2,4\). For \(m=2\) the initial chart and the first two refinements admit residue points. On the third refinement the equations generate the unit ideal. For \(m=4\) the first refinement gives the unit ideal. The replay multiplies out the identity for one in each case.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_weighted_denominator.py --indices 28 --cases equal --refine 3
~~~

The first index outside these tests is 30. The generic rank of the factor and solvability of the protected numerator equations remain open.
