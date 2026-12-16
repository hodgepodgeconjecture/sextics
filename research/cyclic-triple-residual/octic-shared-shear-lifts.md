# An integral numerator excludes both ramified shear endpoints

Let $v(5)=1$. Consider a fully diagonal-invariant octic certificate in the 36 homogeneous denominator coordinates $q$ of the [ordinary equations](first-octic-direction.md). Normalize the unit coordinate to one and scale its numerator by the same factor. At a place of absolute ramification index two above five, **no such certificate with an integral numerator reduces to the $X_1,Y_1$ shear plane**. This includes all residue numerators. All first and subsequent denominator corrections may leave the plane.

The [denominator calculation](octic-denominator-lifts.md) left two points of this plane, $e_6$ and $e_{13}$, representing $X_1^5X_2^3$ and $X_1^5X_0^3$. Denominator equations alone have jets through $\pi^3$ at both points. Here the joint equations give a contradiction at that precision. More generally, at **any** ramification index and either endpoint $e$, an integral numerator is impossible if every entry of $q-e$ has valuation at least $1/2$. This last statement concerns proximity to the exact coordinate point.

## Integral identities in a neighborhood of an endpoint

Write $G=7F$. For parameter $q$ use $D(q)$ equal to seven times the original denominator and $N(q)$ an integral linear first-equation lift, so $N(q)(G)=A D(q)$. For the 35 cubic fields use $D=V(G)$, $N=AV$. For the distinguished coordinate add
$$
 \frac{12348}{5}Y_0^2Y_2^2
 (G_{Y_1}\partial_{X_0}-G_{X_0}\partial_{Y_1})
$$
to the recorded numerator. This removes its two nonintegral coefficients. The replay checks every coefficient of all 36 first identities over the integers.

Put $B_D(N)=D\operatorname{div}N-N(D)$ and $r(q)=B_{D(q)}(N(q))$. Write the second identity as
$$
 r(q)+M(q)b=0.
$$
The columns of $M(q)$ are $B_{D(q)}(S_j)$ for the 162 source-weight Koszul syzygies, followed by 249 multiples of $G$ for the quotient. The source-weight projection suffices since the denominator is invariant. The gradients reduce to unit multiples of the six fifth powers, a regular sequence. In the relevant degree the Koszul generators are independent modulo five and span the kernel in characteristic zero. Their unit minor makes the coordinates of any integral syzygy integral. The quotient is integral by polynomial division with a unit leading coefficient. Thus $b$ ranges over integral vectors for every numerator covered by the claim.

Let $Q$ be the 62 integral necessary denominator quadrics, $J=Q'(e)$, $T=r'(e)$, $M_0=M(e)$, and $M'_v$ the directional derivative of $M$ along $v$. Both $r(e)$ and $Q(e)$ are divisible by five. Use a finite extension containing $\rho=\sqrt5$, so $q=e+\rho y$ with $y$ integral by the proximity hypothesis. All coordinates and column combinations in the calculation are over the field of five elements unless a division is shown.

## First correction

Let $K$ be an integer lift of a basis of $\ker(\bar M_0)$. Reducing the second equation modulo the ideal $(\rho)$ gives $b=Ku+\rho b_1$ for integral $u,b_1$. This follows by reducing the unit pivots of $M_0$. Since $5=\rho^2$, the ring of integers modulo $(\rho)$ is an algebra over the field of five elements, including when this quotient has nilpotents. The two divided equations give
$$
 Jy=0,\qquad T(y)+M'_yKu+M_0b_1=0\pmod\rho.
$$
Normalize $y_a=0$ at $e=e_a$. Take the kernel of $J$ on this chart. Project off $M_0$ and eliminate the products of denominator coordinates with $u$. At $e_6$ this gives five independent linear relations and restricts $y$ to a 14-dimensional space modulo $(\rho)$. At $e_{13}$ the tangent space has dimension 25. Multiplying the projected ordinary rows by each first-direction coordinate and eliminating the products with $u$ yields 17 homogeneous quadrics there. The equations use a shared residue numerator. These are polynomial row combinations, so the linear restrictions hold even over the quotient ring just described.

## Second correction

Write $q=e+\rho Ls+5w$ with integral parameters, where $L$ is the integer lift of the first linear space. In the direct sum of the ordinary coefficient rows and the 62 denominator rows, project off the following columns:
$$
 (M_0,0),\quad (M_0K/5,0),\quad (T(w),Jw),\quad
 (M'_wK,0),\quad (M'_{Ls},0).
$$
Here $w$ ranges over a whole basis of 36 directions. For terms with other unknown coefficients include every column and every indicated coordinate direction independently. The division by five is checked coefficientwise. The last matrix has zero quotient columns.

To see why this projection works at arbitrary ramification, take an integer lift of any residue row functional annihilating those columns. Its value on every coefficient of the order-$\rho$ terms is divisible by five: these terms use $(T(Ls),JLs)$, $(M'_{Ls}Ku,0)$ and $(M_0b_1,0)$. After division by five their contributions therefore vanish in the residue field. The constant and quadratic terms that remain are exactly the projections of
$$
 (r(e)/5,Q(e)/5)+(r(Ls),Q(Ls)).
$$
In particular the argument allows fractional valuations between zero and $1/2$ for coefficients of $s,u,b_1$.

| Endpoint | Initial tangent dimension | After joint linear constraints | Residue kernel dimension | First quadratic constraints | Second rows | Combined rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $e_6$ | 19 | 14 | 132 | 0 | 19 | 19 |
| $e_{13}$ | 25 | 25 | 112 | 17 | 106 | 107 |

In the basis consisting of the constant followed by all quadratic monomials in $s$, the row $(1,0,\ldots,0)$ belongs to the final span at both endpoints. At $e_6$ the second rows suffice. At $e_{13}$ the 17 first quadratic constraints add exactly the missing rank. This rules out geometric residue solutions and proves the stated exclusion. A numerator with a pole after projective denominator normalization is outside this calculation.

The [rank test for numerators with poles](octic-shear-pole-tests.md) also excludes two explicit neighborhoods without an integrality assumption.

## Replay

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_shared_shear_lifts.py
```
