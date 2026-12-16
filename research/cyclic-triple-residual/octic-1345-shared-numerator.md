# A shared-numerator equation for the invariant octic support 1345

On support $1345=(X_1,Y_0,Y_1,Y_2)$ the two ordinary identities imply a homogeneous cubic independent of all 1,953 linear multiples of the previous 63 quadrics. The cubic separates the denominator search according to the distinguished coefficient $t$. At $t=0$ the specialized calculation gives 66 independent quadrics in 30 variables. At $t\ne0$ there is a new explicit quadric, raising the count to at least 64 in the original 31 variables. Existence on either chart remains open.

## Recovering the cubic

Write the ordinary equation as $b(x)+M(x)k=0$ modulo multiples of $F$. Here $x$ is the 31-vector of denominator coefficients with $x_0=t$. The quadratic vector $b$ is fixed by the distinguished and cubic-field lifts of the first identity. The 162 free numerator coefficients form $k$, and $M$ is linear in $x$.

Eliminate all products $x_i k_j$ with $i>0$ and all multiples of $F$ by exact integer row operations. Five output rows have independent linear forms on $tk$. A minor at 101 selects them, and a rational matrix inverse puts them in the form $t u+P(x)=0$. The five new numerator coordinates are $u=k_{\rm pivot}+Sk_{\rm free}$, with zero-based pivot columns $23,34,49,89,118$. All five entries of $P$ are homogeneous quadrics.

In the original equations replace $k_{\rm pivot}$ by $u-Sk_{\rm free}$. Eliminate products with the remaining free coordinates, retaining every $x_i u_j$. An output row $B(x)+H(x)u=0$ now gives the genuine shared-numerator consequence $tB(x)-H(x)P(x)=0$. No division by $t$ was used. In degree three at 101 the old quadrics have rank 1,953, the full number of their variable multiples. One new row is independent modulo this space, proving independence over the rationals as well. The [replay](octic_shared_cubic.py) reconstructs this primitive integer cubic $G$ with 901 nonzero monomials.

## An exact quadratic on the nonzero chart

Let $x_{23}$ denote the coefficient of $X_1^2Y_0\,\partial_{Y_1}$. On setting $t=0$, every term of $G$ is divisible by $x_{23}$. The [integer witness](octic-1345-quadratic-witness.json) supplies $s\ne0$ and 20 coefficients $w_j$ such that
$$
  sG-x_{23}\sum_j w_j q_j = t c Q
$$
for a nonzero content $c$ and a primitive quadratic $Q$. The replay reconstructs the left side in all cubic monomials, checks divisibility by $t$ coefficientwise, and extracts $Q$. It has 477 nonzero terms. Adjoining $Q$ raises the quadratic rank at 101 from 63 to 64. For $t=0$, rebuilding the two identities directly yields 66 independent quadrics, allowing all ordinary numerator coefficients again.

From the repository root run the following. The optional output includes both integer polynomials, the parameter labels, and the nonzero-chart qualifier on the quadric.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_shared_cubic.py --output shared-equations.json
```

## Coordinate hyperplanes

Any certificate on this support has to be transverse to **at least three** of its four coordinate hyperplanes through the correction field $V$. For each pair of possible transverse coordinates, allow all weight-compatible cubics there. At the other two active coordinates require $Z_i$ to divide $V_i$. Use every such field before fixing any Euler gauge, and retain the full numerator in the ordinary construction before projection. These six cases cover every field with at most two transverse components. The [graded quotient calculation](octic-graded-support.md) gives the following dimensions at 101.

| Allowed transverse coordinates | Parameters | Quadrics used | Quotient dimensions starting in degree three |
| --- | ---: | ---: | --- |
| $X_1,Y_0$ | 25 | 80 | 925, 410, 4, 0 |
| $X_1,Y_1$ | 25 | 68 | 1,225, 653, 0 |
| $X_1,Y_2$ | 23 | 74 | 652, 241, 0 |
| $Y_0,Y_1$ | 25 | 68 | 1,225, 653, 14, 0 |
| $Y_0,Y_2$ | 23 | 88 | 414, 209, 4, 0 |
| $Y_1,Y_2$ | 23 | 75 | 575, 163, 0 |

```sh
export OPENBLAS_NUM_THREADS=1
for pair in 13 14 15 34 35 45; do
  python -u research/cyclic-triple-residual/octic_support_grevlex.py 1345 --allow-transverse "$pair" --through 6 || exit 1
done
```

The case allowing all transverse components except $Y_1$ also has empty projective complex locus. Its 27 parameters and 78 quadrics give dimensions 1,548, 924, 4 and 0 in degrees three through six. Therefore **$Y_1$ must be transverse**. In denominator parameter order, at least one of $x_{17},x_{21},x_{23},x_{24}$ must be nonzero. They multiply the terms $Y_2^3$, $Y_0^3$, $X_1^2Y_0$ and $X_0X_1Y_2$ in $V_{Y_1}$ respectively. Along with $Y_1$, at least two of $X_1,Y_0,Y_2$ are transverse.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_support_grevlex.py 1345 --allow-transverse 135 --through 6
```

## A second constraint from the same numerator

The [quartic replay](octic_shared_quartic.py) retains products of the same numerator vector $k$ with denominator coordinates $x_0=t$, $x_9$, and $x_{10}$ in turn. This recovers five, three and one linear forms on $k$. Exact rational row reduction gives one dependency across the nine forms. Write the corresponding equations as $x_a L_a(k)+P_a(x)=0$, with the linear combinations chosen so that $L_0+L_9+L_{10}=0$. Multiplying out gives
$$
 H=x_9x_{10}P_0+t x_{10}P_9+t x_9P_{10}=0.
$$
This identity also holds when any of the three coordinates vanishes. Its primitive integer representative has 1,290 terms.

On the nonzero-$t$ chart, $H$ is independent of all homogeneous quadratic multiples of the strengthened system of 64 quadrics. The verifier substitutes a fixed integer matrix with 24 columns and computes the restricted quartic quotient at 101. It has dimension 366 on 17,550 monomials. Thus the multiples have rank 17,184. This attains the characteristic-zero upper bound $64\binom{25}{2}-\binom{64}{2}$ from the independent commutation relations. The restricted $H$ has nonzero remainder. The augmented rank is consequently at least 17,185 over the rationals, proving the claimed homogeneous independence before restriction as well. Whether $H$ removes geometric points from the remaining locus is open.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_shared_quartic.py --output shared-quartic.json
```
