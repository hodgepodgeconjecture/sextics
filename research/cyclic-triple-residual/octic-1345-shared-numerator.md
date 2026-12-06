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
