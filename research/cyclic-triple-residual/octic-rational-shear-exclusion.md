# All eight Fermat denominator families are excluded over the five-adic rationals

**A fully diagonal-invariant degree-eight certificate over $\mathbb Q_5$ cannot reduce to any of the eight Fermat families below.** The conclusion allows arbitrary numerator poles after projective denominator normalization and arbitrary changes in the higher digits of the denominator. In particular it applies to a rational denominator even if a numerator is initially sought over $\mathbb C$: for a fixed rational denominator the necessary ordinary numerator equations form a rational linear system.

The four single-component families use all compatible cubics on $X_1,X_2,Y_1,Y_2$, respectively. The four mixed families have active components $(X_1,Y_1)$, $(X_1,Y_2)$, $(Y_1,Y_2)$ or $(X_1,Y_1,Y_2)$ and take cubics independent of all active variables. These are [exact solutions in characteristic five](octic-fermat-shears.md). The [unramified denominator equations](octic-unramified-shear-families.md) already exclude seven families over every finite unramified extension. For the $X_1$ family, the [leading-pole test](octic-shear-pole-tests.md) leaves 15 possible rational residue denominators when poles are allowed.

## Two further digits at the last 15 residues

Fix one such residue $p$ with its first nonzero coordinate normalized to one. Write the denominator coordinates as $q=p+5w+25t$. To decide which $w$ remain possible, first enumerate every projective leading numerator direction $u$ over $\mathbb F_5$ left by the leading-pole equations. For each $u$, solve the resulting linear equations in $w$ jointly with the denominator quadrics through 125. The verifier exhausts the affine solutions over $\mathbb F_5$ and deduplicates their first corrections. This finite-residue step is where the assumption on the local field enters.

For each remaining $w$, take $c=p+5w$. The denominator equations through 625 require
$$
 Q'(c)t=-Q(c)/25\pmod{25}.
$$
The quadratic term in $t$ is divisible by 625 before division. Solve first modulo five, substitute the entire affine solution space, and project off the derivative to solve for all allowed residues of $t$. Thirteen of the 15 base points have no first correction passing these tests. Exactly 25 distinct first corrections remain at $e_7$ and 125 at $e_9$.

## Testing the fraction-field column span

Use the 378-column ordinary numerator matrix after removing the 33 universally redundant directions. Let $A=M(c)$ and let $K$ lift a basis of $\ker\bar A$. Retain the residue pivot columns $A_I$ and divide the residue dependencies by five to form
$$
 A_1=[A_I,AK/5].
$$
The reduction of $A_1$ is the same for every allowed $t$. At each of the 150 first corrections $A_1$ has residue rank 377. Adjoining $r(c)/5$ raises it to 378. Write $b$ for a lift of the unique projective residue dependency of $A_1$, and $b_{\mathrm{tail}}$ for its coordinates on the divided block.

At $q=c+25t$, the residue of the next divided column is
$$
 A_1 b/5+M'_t K b_{\mathrm{tail}}\pmod 5.
$$
This follows by substituting $M(q)=A+25M'_t$ before the two divisions. If the fraction-field numerator exists, this column must lie in the span of the 377 independent columns and $r(c)/5$ modulo five. Otherwise their augmented matrix has rank at least 379 in characteristic zero. All of its columns would have to lie in a space of dimension at most 378. The test is linear in $t$, so it allows every $t$ in the affine space from the denominator test above. In **all 150 cases** the projected equations are inconsistent. This completes the eighth exclusion without assuming a bound on the pole order.

These eight families are proper subsets of the full invariant octic search. The last finite-residue enumeration does not give the same exclusion for arbitrary unramified residue extensions.

## Replay

Run the following scripts in order from the repository root. They verify the eight-family census, the leading-pole restrictions, and the final fraction-field test.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_unramified_shear_families.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_shear_pole_tests.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_rational_shear_final.py
```
