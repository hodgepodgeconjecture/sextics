# Diagonal sextic times quadratic residue denominators are excluded over the five-adic rationals

Let $H=\sum_i Z_i^6$. No fully invariant octic certificate over $\mathbb Q_5$ has projective residue denominator represented modulo $H$ by a product
$$
    P(Z)\sum_{i=0}^5 a_i Z_i^6
$$
with $P$ a nonzero invariant quadratic and the $a_i$ not all equal. Only the residue has this prescribed factorization. Higher denominator digits may vary in the full 36-coordinate model, and numerators may have poles.

Subtract $a_5 H$ from the sextic factor to set its last coefficient to zero. The other five coefficients, up to common nonzero scaling, give 781 rational projective choices at five. The invariant quadratic has the four monomials $Y_1^2,Y_0Y_1,Y_0^2,X_1^2$, giving 156 projective choices. For each product, use the cubic field with components $a_i Z_i P$ for $0\le i<5$. Its action on $H$ is the displayed product at five. All 20 coefficients are on distinct Euler-reduced cubic-field coordinates. Thus these are 121,836 distinct reductions, including ones with all 20 of those coordinates nonzero.

Of the 121,836 products, 1,842 satisfy the denominator equations modulo five, 529 admit a denominator correction through 25, and 327 pass the affine-linear consequences of the denominator equations through 125. The latter give:

| Sextic factor modulo $H$, up to scaling | Number of quadratic factors left | Test |
| --- | ---: | --- |
| $X_1^6$ | 140 | [Single-component exclusion](octic-rational-shear-exclusion.md) |
| $Y_0^6$ | 156 | [Single-component exclusion](octic-single-component-residues.md) |
| $2Y_0^6+Y_2^6$ | 31 | Shared leading-numerator test |

The last row corresponds to the coefficient vector $(1,1,1,4,1,0)$ before subtracting $H$ and scaling. Its 31 possible quadratics are all projective binary quadratics in $Y_0,Y_1$. For each point the augmented ordinary matrix excludes an integral numerator. The leading-vector test allows a pole of any order, including a simple pole via the undivided residual. At all 31 points the possible leading space is already zero.

For the six special diagonal factors that are [Fermat triple sums](octic-fermat-triple-residues.md), there is separately a stronger geometric exclusion over all finite unramified extensions. The finite enumeration of general diagonal products uses $\mathbb F_5$-rational residue coefficients.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_diagonal_product_residues.py
```
