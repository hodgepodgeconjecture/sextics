# Selected conics in planes through the cyclic axis

We screened a new candidate on the protected fourfold itself. A conic in the plane spanned by the cyclic axis and a base line has monic equation $w^2+Lw+M=0$, since the axis point lies outside the sextic. Here $L,M$ are binary forms of degrees one and two. For a non-invariant integral conic its three deck translates are distinct, hence their product is the entire monic plane section. Multiplication gives $C=M^3$ and $\beta=L^3-3LM$. The same identities supply degenerations to reducible conics. Selecting one orbit member avoids the automatic cancellation for the whole plane section.

## Exhaustive rational-point screen in the specified planes

| Prime | Base lines | Norm quadratics | Matched conics including degenerations | Smooth | Smooth with two independent tangent directions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 1,964,810 | 251 | 12 | 0 | 0 |
| 13 | 5,259,970 | 1,476 | 594 | 18 | 0 |
| 17 | 25,734,890 | 985 | 139 | 3 | 0 |
| 19 | 49,797,082 | 2,160 | 432 | 0 | 0 |

The scanner enumerates unique reduced row-echelon bases. Values of $M$ at zero, one and infinity recover the quadratic. Four further evaluations certify the degree-six identity. Two endpoint values determine $L$ and two more evaluations certify its cubic identity. The conic determinant separates smooth curves from pairs and double lines. The prime 19 has $k=-2$, where the binary sextic used below acquires repeated roots. Its large tangent spaces need not persist in characteristic zero.

For each conic the second driver allows all nine plane motions, including planes leaving the axis, and all five monic conic corrections. It reduces the normal map modulo the conic and compares its rank with the augmented target column. A binary remainder has the form $R_6+wR_5$, determined by seven affine evaluations. Each of the 21 smooth seeds has full rank 13, kernel dimension one and zero target obstruction. A unit minor gives smooth relative incidence of dimension one near each seed by the implicit function theorem over the local base. This excludes a smooth two-dimensional family through those lifts. This enumeration concerns rational coefficients at the indicated primes and makes no global characteristic-zero exclusion.

## A different obstructed target-sensitive seed

Take $X=S,w=Z,y=T,a=rT,x=b=0$, $r^6=-1$. Modulo 13 take $r=2$ and select $g=Z^2+7SZ+S^2$ from $f=Z^6+kS^3Z^3+S^6=gh$. Lift the coprime monic factors and simple $r$ at 13. This gives algebraic coefficients in characteristic zero. The pair of lines $g=0$ has a single node at the vertex. In this plane the normal columns for $x,a,b$ are respectively $krT^2(S^3+Z^3),6r^5T^5,krTSZ^3$. Factor corrections supply the ideal $(g,h)$ in degree six. At the node the $a$ derivative is a unit and at $T=0$ the $h$ derivative is a unit on the conic, giving the normal bundle sequence.

In the binary quotient by $(g,h)$ the Hilbert function is $(1,2,2,2,1)$. The $a$ columns have rank three in degrees zero and one. The $xT$ column has rank one in degree three. The two binary $x$ motions and the $bT$ motion give one independent condition in degree four. Both binary $b$ motions survive. Thus the four tangent coordinates split into two binary $b$ motions and two coupled motions from binary $x$ and $bT$. Ranks follow also from unit minors modulo 13, with these degree bounds giving the characteristic-zero upper bounds. Factor corrections are unique with the monic gauge.

The dualizing trace of the protected connecting class paired with two tangents is computed on the $T,h$ cover. Lift $A$ via the $a$ and factor columns. The resulting determinant uses $x_i b_j-x_j b_i$. In the affine $T=1$ chart, on $Z=\theta S$, the dualizing differential is $dS/(S g_Z(1,\theta))$. Since $A=S^3T^3$ and $h$ has binary degree four, the residue picks the binary linear term of the determinant. Equivalently take the coefficient of $z$ in that linear term at $(1,z)$ divided by $h(1,z)$ modulo $g(1,z)$, and divide by $6r^5$. Orientation changes the overall sign. This pairing vanishes on the binary $b$ subspace and its cross terms: both $x$ motions are binary. In the replay basis the two coupled motions pair to 11 modulo 13, hence give a nonzero pairing in characteristic zero.

There is a decisive second-order check. After projection modulo the full normal image, the binary-degree-two part of the quadratic equation depends only on the two coupled amplitudes $v,s$. Indeed their factor corrections have $T$-degree two, while binary $b$ motions have factor corrections of $T$-degree one. The other possible terms of binary degree two come from the $bT$ and binary $x$ parts in the original polynomial. In the recorded coordinates the two obstructions modulo 13 are
$$
-5v^2+4vs+2s^2,\qquad -s^2.
$$
They have no common projective root even over the algebraic closure. Their homogeneous resultant is therefore a unit at 13. The two-dimensional binary-degree-two cokernel is the binary quadratic space modulo $g$ and lifts with constant rank. Choosing homogeneous lifted bases gives the same nonzero-resultant conclusion in characteristic zero. Every tangent extending through order two has both coupled amplitudes zero. The nonzero pairing therefore cannot occur on the tangent plane of an integrating smooth surface at this seed. Higher contact, different degenerations and conics in planes missing the axis remain open. No nonzero global cylinder or certificate has been obtained.

## Reproduction

Run from this research directory, selecting each of 11, 13, 17 and 19 for P. The tangent script includes a protected-hash check and independently verifies both restricted polynomial identities for every candidate.

```sh
P=13
c++ -O3 -std=c++17 -DPRIME=$P selected_conics_scan.cpp -o scan
./scan --all | python selected_conics_tangent.py $P
python selected_conic_pair.py
```

The last driver independently extracts the quadratic residual from the protected sextic for each tangent and pairwise sum. The framework uses embedded deformation theory, adjunction and the dualizing residue trace as in the [mixed cubic audit](selected-cubic-seed-audit.md). Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
