# Fifteen remaining sparse octic residues over the five-adic rationals

The [subsequent binary-plane test](octic-binary-residue-plane.md) excludes all 15 points over $\mathbb Q_5$. The [three-coordinate census](octic-three-coordinate-residues.md) extends the support bound to four.

Consider the **full** 36 homogeneous coordinates for a diagonal-invariant octic denominator. If a certificate over $\mathbb Q_5$ has at most two nonzero coordinates **after projective reduction modulo five**, its residue denominator must be among the 15 points below. Higher digits may involve all 36 coordinates. Every surviving residue requires a numerator with a pole in this normalization.

Let $(L_1,L_2,L_3)=(Y_1^2,Y_0Y_1,Y_0^2)$. The possible residues are $Y_0^6L_i$ for $1\le i\le3$ and
$$
 Y_0^6(L_i+bL_j),\qquad b\in\mathbb F_5^*,\qquad
 (i,j)\in\{(1,2),(1,3),(2,3)\}.
$$
The corresponding denominator coordinates are $20,21,22$. This is a necessary list. No numerator or characteristic-zero lift has been found at these points.

Normalize the first nonzero coordinate to one. There are $36+4\binom{36}{2}=2556$ projective possibilities. Remove the [eight excluded Fermat families](octic-rational-shear-exclusion.md). Among the other points, 53 pass the denominator equations through 25. At every one of the 53 the ordinary numerator matrix modulo five has smaller rank than its augmentation by the residual, excluding integral normalized numerators. Testing affine-linear consequences of the denominator equations at the next digit leaves 36.

For poles use the [reduced 378-column matrix and leading-pole calculation](octic-shear-pole-tests.md). In this census the undivided residual $r(p)$ may be nonzero modulo five. If the minimal pole order is one, its contribution to the first divided equation is $r(p)$. At higher pole order its contribution vanishes. Project off its span in addition to the base columns when testing the leading vector. This covers both possibilities. At 16 of the 36 points the possible leading numerator space becomes zero. Among the 20 left, the four residues $Y_0^6(Y_1^2+bX_1^2)$ each have a single projective leading numerator direction. Substitution leaves 125 possible first denominator corrections at each. None solves the unrestricted next-digit equation through 625. The isolated residue $Y_0^6X_1^2$ also admits 125 possible first corrections, all of which pass the denominator test through 625. Apply the [fraction-field column test](octic-rational-shear-exclusion.md) using the undivided residual, which is already nonzero modulo five. If the first divided matrix has nullity $k$, the augmented space has rank $379-k$. For its $k$ next divided columns to keep the total rank at most 378, they must have a nonzero dependence modulo this augmented space. Enumerate every projective dependence direction over the field of five elements and solve its linear equations for the third digit. All 125 first corrections fail. The remaining 15 give the displayed list.

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_two_coordinate_residues.py
```
