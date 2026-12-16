# Index six and two uniform valuation exclusions on support 1345

The 63 necessary denominator quadrics on the fully diagonal-invariant octic support $1345=(X_1,Y_0,Y_1,Y_2)$ have no projective point over a finite extension of $\mathbb Q_2$ of absolute ramification index six. The coefficient $t$ and the residue degree are arbitrary. Together with the [previous bound](octic-1345-index-five.md), a number field defining such a denominator must have absolute ramification index at least seven at **every** place over two.

Use the [index-four coordinates and lifting test](octic-1345-index-four.md). Write $E=v_\pi(2)$, with $v_\pi(\pi)=1$, and $a=\min_i v_\pi(z_i)$ for the 27 normal coordinates after projective normalization. At least one of the four centers is a unit, every normal vanishes in the residue field, and writing $z=2u$ rules out $a\ge E$ and $z=0$. Thus $1\le a<E$. The test permits the unknown first digit of $2/\pi^E$ after normalizing its residue, and tests the equations over the algebraic closure of the residue field.

| $a$ at $E=6$ | $h=a/E$ | Numbers of charts at successive depths |
| ---: | ---: | --- |
| 1 | $1/6$ | 1, 2 |
| 2 | $1/3$ | 1, 4, 4 |
| 3 | $1/2$ | 1, 3 |
| 4 | $2/3$ | 1, 2 |
| 5 | $5/6$ | 1 |

The five searches visit 20 charts in total. Repeating them with contained supports retained visits 6, 33, 16, 3 and 1 charts respectively, with the same outcome. No terminal chart admits both a unit center and a normal attaining $a$. The lifting test uses $v_\pi(2)=6$ in every row, including those where $a/6$ reduces to a fraction with a smaller denominator.

## Two orders excluded at arbitrarily high index

At every $E\ge 6$, neither $a=1$ nor $a=E-1$ can occur on this support. These statements apply to the same 63 equations, including at $t=0$. A single computation at six suffices for both families.

For $a=1$, the root and its two children are all the charts used at six. Each coordinate weight on these charts is between zero and two. Every quadratic coefficient digit therefore has weight $Ek+d$ for a binary place $k$ and a monomial weight $0\le d\le 4$. Distinct $k$ blocks are separated by at least $E-4\ge2$. Both the order of the pivot comparisons and the terms at offsets zero and one from each row minimum are independent of $E$. Ties use the same row and column order, so the integral row operations are identical by induction. On each surviving term the binary place $k$ is unchanged, so the unit correction is identical too. The root gives the same two children for every $E\ge6$, and both close as at six.

For $a=E-1$ the root weight of a term of normal degree $j$ at binary place $k$ is
$$
 Ek+(E-1)j=E(k+j)-j,\qquad j\in\{0,1,2\}.
$$
Successive $k+j$ blocks are separated by at least $E-2$. For $E\ge4$ this is already at least two. Within a block the offset is $-j$. The same pivot, coefficient-plane and unit-correction argument applies, and the root closes. In combination with the smaller-index exclusions, at any remaining index one must have $2\le a\le E-2$.

## The upper half of the valuation interval is empty

For a genuine denominator on this support, $h=a/E\le1/2$ for **every** index $E$. The [divided quartic on the nonzero chart](octic-1345-difference-projection.md) already proves this for $t\ne0$. Here is a second witness covering $t=0$.

Specialize the two ordinary identities at $t=0$ before eliminating numerator products. This gives 66 quadrics in 30 variables. In the original $W$ coordinates, $t=2w_4$. Drop this coordinate, keeping all four centers and their numbering. For $1/2<h<1$ the leading quadratic cover has only center coordinate 3 potentially nonzero, and a center must be a unit. It suffices to run that cover at $h=2/3$. A monomial of normal degree $j$ with a coefficient of valuation $k$ has weight $k+jh$. The ordering and ties are constant on this interval because $j$ is 0, 1 or 2 and $k$ is integral. This also keeps the integral pivot operations fixed.

Adjoin $\rho$ with $\rho^2=2$ and use $z=\rho u$. If $h>1/2$, then $u$ has zero residue, so the projective residue on this chart is precisely $e_3$. Form the 30,690 quadratic monomial multiples of the 66 normalized quadrics. The [integer witness](octic-1345-zero-t-divided-quartic.json) uses 15,650 nonzero multipliers. Their sum has all 40,920 quartic coefficients divisible by $\rho^2$. After division its coefficient on the fourth power of coordinate 3 is odd. Its values at two pure-normal points will also be used below. This quartic must vanish on every lift and is a unit at $e_3$, a contradiction. The replay checks the full polynomial in $(\mathbb Z/8)[\rho]/(\rho^2-2)$. The two specialized charts together give the asserted bound; the six-index exclusion above uses only the common 63 rows.

## Below one half there is a single possible direction

Use the original 31 coordinates, including $w_4$. For every $0<h<1/2$, the projective first normal direction must be $[e_{22}]$ over the algebraic closure of the residue field. This conclusion uses only the common 63 quadrics.

First rescale by an element of valuation $h$ and project the leading quadratic cover to the normal coordinates. The ordering argument above makes one sample $h=1/3$ valid throughout $(0,1/2)$. One can adjoin a root of two of the required valuation for this calculation. Another choice of scale multiplies all first normal coordinates by the same residue unit. Writing $m=e_{10}+e_{14}+e_{20}$, the replay puts every projected space inside one of two planes,
$$
 \mathbb P\langle e_{22},e_{24},e_{29}\rangle,\qquad
 \mathbb P\langle m,e_{22},e_{24}\rangle .
$$

Independently view the same point on the chart $z=\rho u$. A least-valuation normal coordinate $z_j$ is nonzero. Multiply the projective tuple $(c,z/\rho)$ by $\rho/z_j$. Each center now has valuation at least $1/2-h>0$, and the normals become $z/z_j$. Thus the residue is the same projective first normal, with all centers zero. It must satisfy every divided equation on the half-weight chart, even when $h$ is strictly smaller than one half.

The 1,953 linear multiples of the 63 quadrics give 1,953 independent leading cubics after dyadic row cancellation on that chart. Pull them back to each plane, writing $(A,B,C)$ in the respective displayed bases. On the first plane their span contains $B^3,C^3$. On the second it contains $C^3,A^2B+BC^2$. Hence only the first basis point in plane one, or one of the first two basis points in plane two, can occur. Their union leaves $[e_{22}]$ and $[m]$.

Now use all quadratic monomial multiples on the half-weight chart. The first six $\rho$-digits yield 29,295 independent leading quartics, attaining the upper bound $63\cdot496-\binom{63}{2}$ from the independent pairwise commutations. Evaluate each binary quartic at the two points by taking the parity of its coefficients on monomials supported there. Four replay rows take value one at $m$ and all rows vanish at $e_{22}$. This excludes $[m]$ for the whole interval $0<h<1/2$. At $h=1/2$ the centers can survive this rescaling, so a separate boundary calculation is needed.

## The zero chart forces an even ramification index

The divided quartic from the 66 specialized equations also evaluates to one at each of the two pure-normal points left by the cubic test. In the specialized numbering these are $e_{21}$ and $e_9+e_{13}+e_{19}$, since $w_4$ was deleted. Thus at $t=0$ the entire open interval $0<h<1/2$ is excluded. Combined with the upper-half exclusion, this forces **$h=1/2$**, hence **even $E\ge8$**, at every dyadic place of a defining number field. A denominator on this chart would in particular need a coefficient field of even degree, since its degree is the sum of the local products of ramification index and residue degree.

On the $t\ne0$ chart the earlier divided quartic evaluates to one at the mixed point as well as at $e_3$. All 29,728 independent leading quartics from the 64 quadrics vanish at $e_{22}$ on the half-weight chart. This attains the bound from pairwise commutations, so obtaining another obstruction there requires additional equations, higher degree, or more local information. The remaining interior residue is $[e_{22}]$. It has a direct meaning for the [finite difference projection](octic-1345-difference-projection.md). The rows of $(L_0-L_1,L_0-L_2)W$ vanish on the four center columns. After division by two their column 22 has just one nonzero entry, $-1$ at the $X_1^2$ coefficient of $L_0-L_1$. So the reduction of the projective difference direction is $[X_1^2:0]$ throughout the interior.

## Replay

From the repository root, run

```sh
p=research/cyclic-triple-residual
OPENBLAS_NUM_THREADS=1 python -u "$p/octic_1345_index_four.py" --through 6
OPENBLAS_NUM_THREADS=1 python -u "$p/octic_1345_index_independent.py"
OPENBLAS_NUM_THREADS=1 python -u "$p/octic_1345_divided_quartic.py"
```

The [index replay](octic_1345_index_four.py) and [index-independent replay](octic_1345_index_independent.py) rebuild the equations from the [fixed target](../../data/cyclic-triple-residual/instance.rec). Add `--all-supports` to the index replay to retain contained coordinate supports as a cross-check. The global certificate remains open.
