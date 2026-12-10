# Testing octic numerators with poles at five

Use the 36 homogeneous invariant denominator coordinates and normalize the first unit coordinate to one. The [integral-numerator test](octic-shared-shear-lifts.md) leaves a separate possibility: after this normalization the numerator might have a pole. The ordinary numerator map gives two tests that apply to poles of **every** order.

## A universal rank bound

Let $G=7F$, $E=\sum_i Z_i\partial_i$, and let $W$ be a weight-compatible cubic vector field of source character. The homogeneous numerator
$$
 S(W)=6GW-W(G)E
$$
annihilates $G$. For any octic $D$, Euler's identity gives
$$
 B_D(S(W))=6G\big(D\operatorname{div}W-W(D)\big).
$$
Indeed $W(G)$ has degree eight and $E(D)=8D$. Thus $S(W)$ contributes a relation among the ordinary matrix columns for every $D$. Its coefficient on the Koszul field $G_j\partial_i-G_i\partial_j$ is $W_i Z_j-W_j Z_i$. The replay constructs these 162 coefficients for each of the 33 Euler-reduced cubic fields and checks rank 33 modulo five. The associated quotient columns exist in the specified weight. The full matrix has 411 columns, hence rank at most **378** in characteristic zero for every invariant $D$. The same unit minor allows the 33 redundant coefficient directions to be removed over the ring of integers, for every denominator. Field and valuation statements below refer to this reduced system.

## The two explicit ramified jets

For each of the two [explicit denominator jets](octic-denominator-lifts.md), take the displayed integral vector $q_*=e_a+\pi z+5w$, where $\pi^2=5u$. Write $M=M(q_*)$ for the ordinary numerator matrix and $r=r(q_*)$ for the residual. Since $r$ vanishes modulo $\pi$, the following ranks test the column span with the target $r/\pi$.

| $a$ | $u$ | Initial rank | After one division | After two divisions | With target |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 | 1 | 279 | 340 | 378 | 379 |
| 13 | 2 | 299 | 363 | 378 | 379 |

To divide, retain the columns pivoting modulo $\pi$. Take all residue dependencies of the current matrix, lift their coefficients to integers, and adjoin their column combinations divided by $\pi$. This preserves the characteristic-zero span. In the representation $A+\pi B$ a dependence $k$ contributes $Bk+\pi Ak/(5u)$. The computation records the loss of precision at each division.

Both rank comparisons persist for every $q$ with $\min_i v_5(q_i-q_{*,i})>1$ in the same normalized chart, in any common valued extension. Each transformed column uses at most two divisions by $\pi$. Thus changing $q$ in this neighborhood leaves its final reduction intact, as well as that of $r(q)/\pi$. The rank bound now forbids a solution over the fraction field. This excludes the two neighborhoods even for nonintegral numerators. At index two they include every continuation with those particular first and second digits.

## The unramified $X_1$ family

Among the original eight Fermat families, seven were already [excluded at unramified places](octic-unramified-shear-families.md) independently of the numerator. In the $X_1$ family, 140 projective $\mathbb F_5$-rational residues survived the preliminary denominator filters, and all 140 failed for integral numerators. **Only 15 of the 140 can still admit a numerator with a pole.** This bound covers every unramified extension provided the projective residue denominator is defined over $\mathbb F_5$.

Write $e_j$ for the usual coordinate vector. The 15 necessary residue possibilities are
$$
 \{e_7+t e_8:t\in\mathbb F_5\}\ \cup\
 \{e_8+t e_{10}:t\in\mathbb F_5\}\ \cup\
 \{e_7+e_8+e_9,\ e_7+4e_8+2e_9,\ e_8+4e_9,\ e_9,\ e_{10}\}.
$$
In particular all their cubic factors are divisible by $X_1$. Each would still require a solution over the fraction field.

For the test at a residue $p$ use the 378-column matrix, denote $M_0=M(p)$, and take an integer lift $K$ of its residue kernel. If the normalized ordinary system has a solution with a pole, clear its minimal power of five. This gives a primitive integral coefficient vector $b$ with $M(q)b$ divisible by 25: the canonical residual at these denominators is already divisible by five. Write $q=p+5w$ and $b=Ku+5b_1$. Necessarily $\bar u\ne0$ and
$$
 (M_0K/5+M'_wK)\bar u=0\pmod{\operatorname{im}\bar M_0}
$$
in the residue field. This condition is independent of the pole order.

The denominator test has already expressed $w$ modulo five in an affine space and imposed a system of quadrics on its parameters. In the displayed equation, project off all columns multiplying a free parameter of $w$. The constant columns then give linear restrictions on $\bar u$. Substitute their kernel and repeat. At 20 starting residues the leading vector vanishes. At another 105 residues its projective direction is unique; the linear equations for $w$ are inconsistent with the normalization or with affine-linear consequences of its quadrics. These exclusions hold over the algebraic residue field. The other 15 residues make up the displayed list. The [final fraction-field test](octic-rational-shear-exclusion.md) excludes all 15 over $\mathbb Q_5$ by enumerating the leading directions and the next denominator correction.

## Replay

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_shear_pole_tests.py
```
