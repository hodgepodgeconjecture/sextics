# Single-component Jacobian reductions at five

A fully invariant octic denominator over $\mathbb Q_5$ cannot reduce projectively to the image of any one coordinate component of an invariant cubic vector field acting on the Fermat sextic. Equivalently, in the denominator model modulo Euler multiples and modulo five, all six spaces represented by $Z_i^5 P_i$ for weight-compatible cubics $P_i$ are excluded. The condition is imposed only on the residue. All higher digits and all numerator pole orders are allowed.

The [eight-family calculation](octic-rational-shear-exclusion.md) handles the single components $X_1,X_2,Y_1,Y_2$. The two further components are $X_0$ and $Y_0$. The monomial fields on each give independent columns in the integral coordinate model. In particular a projective point in the indicated parameter space can be enumerated by normalizing its first nonzero coefficient to one.

| Residue component | Projective points over the field of five elements | Satisfy the denominator quadrics modulo 5 | Admit a denominator correction through 25 | Survive the affine-linear test through 125 |
| --- | ---: | ---: | ---: | ---: |
| $X_0$ | 781 | 2 | 0 | 0 |
| $Y_0$ | 97,656 | 1,406 | 281 | 276 |

All 276 points lie in the five coordinates $19,20,21,22,24$. Their support sizes are one at four points, two at 32 points, three at 112 points and four at 128 points. The first three groups are [excluded by the sparse census](octic-three-coordinate-residues.md). Each point of support four uses either $19,20,21,22$ or $20,21,22,24$. The ordinary residual excludes an integral numerator throughout. After projection off the residual and base columns, the possible leading space is zero at 64 of these points. At the other 64 there is only one projective leading direction, and it admits no first correction satisfying the denominator quadrics through 125.

This also excludes the entire projective space of residue denominators represented by
$$
 Y_0^5 H_3(Y_0,Y_1) + b\,Y_0^6 X_1^2,
$$
where $H_3$ is any binary cubic and $b$ any scalar over the field of five elements. More generally, all eligible $Y_0^5P_3$ are covered by the component calculation. This finite-residue proof concerns $\mathbb Q_5$.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_single_component_residues.py
```
