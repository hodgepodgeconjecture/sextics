# Smooth conics in paired-coordinate planes away from the cyclic axis

The unrestricted local Hilbert scheme has dimension one at each of 72 smooth conics found in this screen over the field of 13 elements. The same local dimension holds at the characteristic-zero lifts described below. In particular, the 54 excess tangents in this screen cannot be used to build a surface of curves through these seeds.

## Finite search

Partition the six coordinates into three unordered pairs. In each pair prescribe a projective ratio in the projective line, allowing zero and infinity, and let the three remaining coordinates vary independently. Discard planes containing the cyclic axis. There are 38,220 retained presentations across the 15 partitions, counting possible repetitions on coordinate ends. Enumerate all smooth projective ternary quadratics up to scale over the field. Each has 14 rational points. If all 14 lie on the restricted sextic, Bézout's theorem forces a common conic component since the intersection degree is 12. The exact division driver independently checks this for every hit. No whole planes occur. All hits have three nonzero finite ratios, which determine the partition uniquely since the three plane parameters are independent.

The audit uses the original sextic multiplied by 7, and binds it to the protected instance hash. It allows all nine motions of the plane, including motions breaking the coordinate pairing, and all five conic motions after monic normalization. With $F|_P=qH$, the normal matrix consists of restricted ambient derivatives times the plane motions, and $H$ times the conic motions (up to signs and scaling). Evaluations on the 14 rational conic points determine degree-12 binary forms. The protected column is the restriction of $X_0^3Y_0^3$.

| Seeds | Tangent dimension | Rank after adjoining the protected column | Result |
| ---: | ---: | ---: | --- |
| 18 | 1 | 13 (unchanged) | Full incidence rank. Smooth relative curve germ. |
| 54 | 2 | 12 (unchanged) | A nonzero higher obstruction cuts the two-dimensional slice. |

For the first row, a unit 13-row minor gives characteristic-zero lifts by implicit solution, with local dimension one. The family described in the second row has the following separate lifting and obstruction checks.

## Monomial lifts of all 54 excess-tangent conics

Use ordered coordinates $(X,x,w,y,a,b)=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$. Write the conic parametrization as
$$
(st,s^2,dst,jt^2,hjt^2,es^2).
$$
For example the first plane has $d=1,e=2,h=5,j=1$ modulo 13 and conic $S^2=TU$ in plane coordinates $(S,T,U)=(X,x,y)$. The restricted sextic has possible $s$-degrees only $0,5,6,12$. At every seed the four equations on the four coefficients of $w,y,a,b$ have a unit determinant. Hensel lifting gives algebraic characteristic-zero solutions with the same monomial shapes. Algebraicity follows from the isolated simple solution in this square polynomial system.

Allow arbitrary quadratic coefficients in all six coordinates, giving 18 map variables and 13 target coefficients. The four frame motions (linear changes of binary parameters, including common scaling) account for the difference from the embedded-conic chart. At each lift the coefficient row of $s^9t^3$ vanishes in the differential. Indeed shifting any one quadratic monomial changes its $s$-degree by at most two; the extreme pure sixth-power terms of degree zero and twelve only move into degrees zero through two or ten through twelve. All other terms have degrees five or six. The remaining 12 rows have a unit minor. Thus the rank is exactly 12 in characteristic zero and the image contains the protected column, proportional to $s^3t^9$.

## The scalar residual equation

Eliminate the 12 independent coefficient equations before testing degree nine in $s$. In a formal slice transverse to the four frame motions this leaves a single power series in two variables. A nonzero series cuts the local dimension to one even if it vanishes on several individual arcs. Conversely, an obstruction to one arbitrarily truncated arc without elimination would not imply this dimension bound.

The Hessian of the missing row restricts to zero on the tangent kernel modulo 13. The jet driver selects a linear complement to the frame motions, makes the two remaining free parameters vary on a line, and solves the same invertible 12-column system at each order. It tests more distinct slopes than the degree in question. The first nonzero homogeneous part on this slice has degree three for 36 seeds and degree four for 18 seeds in the residue field. At the first displayed example one such coefficient is 2 modulo 13 at order three. The calculation evaluates each degree-12 binary residual at 13 affine points and uses exact Vandermonde inversion.

The center, the unit elimination minor and a transverse slice all lift at the chosen place. A nonzero reduction of a Taylor coefficient proves the lifted series is nonzero. Vanishing of a lower coefficient modulo 13 alone does not determine its characteristic-zero value. The resulting local dimension is exactly one. This conclusion concerns the full incidence of nearby smooth embedded conics, including conics leaving the original planes.

## Reproduction and scope

Run in this research directory with a C++17 compiler and Python with SymPy, PyYAML and NumPy.

```sh
c++ -std=c++17 -O3 paired_plane_conics.cpp -o scan
./scan > seeds
python paired_plane_audit.py < seeds
python paired_plane_lifts.py < seeds
python paired_plane_jets.py < seeds
```

The expected lift and projected Hessian ranks are $(4,0)$ for all 54 monomial seeds. The screen covers smooth rationally defined conics in the specified planes over one finite field. General planes, geometrically defined conics over larger fields, and other curve constructions remain available. The global supported class and exact certificate remain open. Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
