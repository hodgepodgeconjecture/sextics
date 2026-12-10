# Unramified lifts across the eight Fermat families

These tests concern the eight previously constructed [families of exact residue pairs](octic-fermat-shears.md). Each family specifies a projective octic denominator in the residue field. All higher digits of the invariant denominator may vary in the full characteristic-zero parameter space.

**Seven of the eight families are excluded over every finite unramified extension of $\mathbb Q_5$, even if the normalized numerator has poles.** The remaining single-component $X_1$ family is excluded for every $\mathbb F_5$-rational residue denominator with an integral normalized numerator. In particular this covers all eight families over $\mathbb Q_5$ with an integral normalized numerator. The last result also holds over unramified extensions when the projective residue denominator is defined over $\mathbb F_5$.

## Seven geometric exclusions

For a single component take all invariant monomial cubics. For several components take the cubics independent of every active coordinate. Use their columns in the 36 denominator coordinates; removing an Euler multiple puts the last component in the prescribed gauge. The listed coordinates use zero-based indexing in the [full integral model](octic-denominator-lifts.md).

| Active components | Cubic parameters | Possible residue points after the test modulo 25 | After the test modulo 125 |
| --- | ---: | --- | --- |
| $X_2$ | 4 | None | None |
| $Y_1$ | 8 | $e_{28}$ | None |
| $Y_2$ | 6 | None | None |
| $X_1,Y_1$ | 5 | $e_6$ | None |
| $X_1,Y_2$ | 4 | $e_6$ | None |
| $Y_1,Y_2$ | 3 | None | None |
| $X_1,Y_1,Y_2$ | 4 | $e_6$ | None |

For an integral parameter inclusion $C$ and homogeneous residue coordinates $p$, take the left kernel modulo five of the coefficient matrix of $Q(Cp)$. For each integer lift $h$ of a kernel row, the polynomial $hQ(Cp)$ is coefficientwise divisible by five. A lift through 25 with arbitrary correction $w$ therefore satisfies
$$
 (hQ(Cp)/5)+hQ'(Cp)w=0\pmod5.
$$
This uses no choice of lifts of the entries of $p$. Use coordinate multiples of these rows through degree two, then eliminate the columns involving $w$. Add the original reduced quadrics. On each projective chart the unit ideal excludes geometric solutions. When a coordinate power belongs to the ideal, set that residue coordinate to zero, rebuild the equations on the smaller subspace, and again allow unrestricted $w$. At the surviving coordinate points the ordinary linear first-digit equation is consistent.

For the next digit, solve this linear equation and substitute its whole affine solution space. Project the resulting quadratic equations off the derivative at the point. In homogenized coordinates eliminate all terms free of the homogenizer $h$. The remaining linear constraints on the chart $h=1$ span a space of dimension 3 at $e_6$ and 11 at $e_{28}$, and in both cases their homogenizations include $h^2$. The contradiction applies over every residue extension.

## The $X_1$ census over the field of five elements

The single-component family has eight homogeneous coordinates. Enumerate each projective point once by setting its first nonzero coordinate to one. The filters were applied in the following order.

| Test | Number remaining |
| --- | ---: |
| All projective residue denominators | 97,656 |
| The 62 denominator quadrics modulo five | 2,031 |
| Linear system for an unrestricted lift through 25 | 301 |
| Affine-linear consequences of the next quadratic system | 140 |
| Necessary equations for the integral numerator | 0 |

The fourth row is an upper bound on lifts through 125. The replay repeatedly takes linear combinations that remove the purely quadratic terms and substitutes the resulting affine-linear restrictions. At the last 140 points it tests the ordinary numerator directly. Write $q=p+5w$ and $b=Ku+5b_1$ as in the [joint endpoint calculation](octic-shared-shear-lifts.md). In its second projection the half-order direction space has dimension zero. The only remaining column is the divided constant residual, which raises rank by one at every point. All residue numerators and all integral corrections are allowed. Only the initial projective denominator is enumerated over the field of five elements.

The [leading-pole test](octic-shear-pole-tests.md) further restricts the 140 starting residues to 15 when the normalized numerator may have a pole.

## Replay

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_unramified_shear_families.py
```
