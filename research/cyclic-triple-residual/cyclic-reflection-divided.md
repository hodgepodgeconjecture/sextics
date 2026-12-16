# The two transverse motions at reflection seed I

For the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), all **28,800** orthogonal orientations of [seed I](cyclic-reflection-surfaces.md#two-extra-involutions) over the field of five have the following property. Every component of the smooth-source map germ through this reduction in characteristic zero has dimension at most one modulo frames. The maps may break $\gamma$, vary the source and the line bundle, and lift with arbitrary ramification.

There is a positive result in the eight cases where all the divided leading tests for transverse motions pass. Each has an algebraic lift to an actual family of maps on the fixed fourfold. At the marked lift the completed map ring modulo frames over $\mathbb C$ is
$$
 \mathbb C[[p,t]]/(t^2).
$$
The extra tangent is obstructed. These eight have nonzero reduced source test. This result does not settle other residue points, seed II, or limits at the boundary of the smooth-source chart. It gives no certificate.

## The equations in four variables

Use the [unrestricted chart and ranks](cyclic-reflection-surfaces.md#beyond-the-equivariant-charts). Write the canonical coordinates as $a^2,b^2,m=ab,z$, with $z^3=D(a,b)$ at the seed. The section bundle starts at $3K$. Work over $R=\mathbb Z_5$, extending unramified if needed to split $\mu_3$. For each orientation we may either rotate the first four binary rows or pull back $7F_*$ by a lift of the rotation. The second convention keeps the reference involution fixed. Its action on the canonical output exchanges the first two exponents.

Choose a slice for frames, pivot variables, output frames and complementary equations respecting the two symmetries at the reference point. Such choices lift by averaging, allowing the involution to act also on the ambient coefficients until specialization. After removing frames and solving unit pivots, we have two free variables $P=(p,q)$ of shift zero and two $Y=(r,s)$ of shift two. All four are reflection positive. The six negative residuals vanish identically modulo five. Indeed on this fiber the involution is a symmetry, so uniqueness of the pivot solutions makes the output positive for arbitrary free variables. Divide the six by five, which preserves every horizontal component. Write the resulting rows as $g,Q_1,\ldots,Q_4,L$ in shifts $0,1,2$ respectively, and retain the original positive row $B$ in shift one.

The exact $\gamma$ action gives, with orders taken in $Y$ alone,
$$
 g=g_0(P)+O(Y^3),\qquad
 L=\ell(P)Y+O(Y^4),\qquad
 (Q_1,\ldots,Q_4,B)=H(P)[r^2,rs,s^2]^t+O(Y^5).
$$
The fixed part $Y=0$ is the binary chart modulo frames. One way to check the identification is to use the binary presentation with its five frame directions. In the canonical model on the fixed part one can put the smooth conic back in standard form. The cubic then varies as $z^3=D$ after scaling, there is no invariant Picard tangent, and the sections have precisely the binary degrees of the presentation. The latter has $43-5=38$ parameters before imposing the equations, the same as $48-10$ here.

The value $g_0(0)$ modulo five is, up to a unit, the ordinary left kernel applied to the error divided by five. It eliminates 23,188 orientations immediately. In the remaining 5,612 choose a binary solution modulo 25 by correcting the pivot variables. It need only reduce to the seed. The following calculations take place at that solution.

## Computing the divided coefficients

Write $M_i$ for the linearization of $7F_*$ in shift $i$ with frames removed. In shift two omit the conic changes involving $z$, using the three changes of the other coordinates by multiples of $z$. In shift one omit the cubic changes involving $z^2$, using changes of $z$ by a linear form in the other coordinates. Their coefficients are units in the respective frame blocks. The resulting sizes and ranks are

| Shift | Rows | Columns | Rank at five | Negative cokernel dimension |
|---|---:|---:|---:|---:|
| 2 | 35 | 36 | 34 | 1 |
| 1 | 33 | 28 | 28 | 4 |

For a basis $V$ of the reduced kernel of $M_2$ written in columns, take any lift and compute
$$
 \overline\ell=\lambda_2(M_2\widetilde V/5)\pmod 5,
$$
where $\lambda_2$ spans the reduced left kernel. This computes the divided linear coefficient. Each vector in its kernel can be lifted to a vector $v$ with $M_2v=0$ modulo 25 by a correction divisible by five.

Compute the coefficient $b(v)$ in order two along this vector modulo 25. The [replay](cyclic_reflection_divided.py) uses the two affine charts and [overlap calculation](cyclic-genus-four-node.md#checking-the-entire-hilbert-germ) for all six sections. It varies the cubic relation, includes the Picard change $\rho$ and checks that both charts give the same output. The replay checks $\rho=0$ modulo five, so $\rho^2=0$ modulo 25. In addition to changing the relation in the constant and linear terms one must use the Hessian of the **actual** polynomial, with diagonal multiplier $1/2=13$ modulo 25.

Solve $M_1W+b(v)=0$ modulo five. This is possible for all reduced vectors by the vanishing of the full quadratic map at the reference point. Solutions are unique modulo five. Form
$$
 D(v)=\frac{M_1\widetilde W+b(v)}5\pmod 5.
$$
For the four divided quadrics apply to $D(v)$ the reduced left kernel rows annihilating the positive eigenspace. For the last test below apply the entire reduced left kernel.

Here are the independence checks behind this computation.

* Changing the lift of $W$ adds an image column. Changing the corrected first vector by five times a reduced tangent makes no projected change, by polarization of the vanishing quadratic map at five.
* The constant and first-order equations hold modulo 25. The quadratic error is a multiple of five. Thus a change of frames on the output acts on the divided error by its value at the residue point, and an implicit pivot correction in order two contributes only an image column. This allows the use of the explicit overlap splitting even if that splitting does not commute with reflection.
* In equivariant coordinates the negative equations are divisible by five as series. Their divided leading coefficients modulo five therefore depend only on the reduction of the chosen binary point. For the positive equation this last assertion would be unwarranted. We test it only at a binary point with a verified lift.

## The projective direction test

If $\overline\ell\ne 0$, evaluate the four quadrics on the sole projective kernel direction. Otherwise compute the three columns by polarization. With rank three there is no common zero in the projective line. At rank two the replay checks that the kernel point $[a:b:c]$ has $ac\ne b^2$, so the same conclusion holds over the algebraic closure.

| First decisive test after the constant | Nonzero reduced source test | Zero reduced source test |
|---|---:|---:|
| Nonzero linear row, direction fails | 2,912 | 2,432 |
| Three independent quadrics | 148 | 104 |
| Two independent quadrics | 4 | 4 |
| Nonzero linear row, direction survives | 8 | 0 |

For the first three rows put $I=(r,s)$ in the local ring after imposing the divided and retained equations. In the fiber of the associated graded algebra $\bigoplus I^n/I^{n+1}$ at the closed point, the two degree-one generators satisfy the linear and quadratic relations just tested. The fiber vanishes in sufficiently high degrees by the projective test. Thus $I^n/\mathfrak m I^n=0$ for some $n$, and Nakayama gives $I^n=0$. Every reduced horizontal component lies in $Y=0$. The [reflection locus theorem](cyclic-reflection-surfaces.md#consequence-for-the-protected-equation) excludes a surface there on $F_*$. This argument includes components with ramification.

## What happens in the last eight

The divided row $L$ eliminates one transverse variable by a unit derivative. The divided $g$ eliminates one invariant variable as well. To check the latter assertion, let $J$ denote the ordinary binary differential at the solution modulo 25 and $K$ the two ordinary reduced motion columns lifted to integers. For the ordinary reduced left kernel row $\lambda_0$ the replay checks
$$
 \lambda_0(JK/5)\ne 0\pmod5 .
$$
Indeed $JK$ vanishes modulo five and correcting these columns on the pivots after division adds only image columns. This is the differential of $g_0$ up to a unit and choice of basis, since the undivided error at the binary solution vanishes modulo 25.

We now have a regular ring $R[[p,t]]$ before the shift-one residuals, with $t$ of shift two. Each remaining residual is divisible by $t^2$. To exclude any horizontal component of relative dimension two it suffices to show that one such series is nonzero. We do this at a point of the invariant curve $t=0$.

First move the binary solution by five times an ordinary motion and correct on the pivots by multiples of 25. The replay verifies all 37 equations modulo 125. After solving the ordinary unit pivots this gives $g_0=0$ modulo 25. Its unit derivative now lifts the point to an exact invariant map with the indicated coordinates modulo 25. The free binary coordinates can be fixed algebraically. The characteristic-zero ordinary Jacobian has full row rank by the divided derivative and the 36 unit pivots, so the resulting square nonsingular lift with those coordinates fixed is algebraic.

At this point redo the transverse computation. The linear row remains nonzero, and the four negative projections still vanish on its kernel. The **full** projection of $D(v)$ is nonzero in every case. To see the characteristic-zero consequence, $M_2$ has full row rank there by its divided derivative. Its kernel has an integral generator reducing to the kernel direction tested. A characteristic-zero solution in order two along this generator would be integral since $M_1$ has a unit maximal column minor. Reduction modulo 25 would then make the full projection vanish. The same reasoning works after extension of the DVR.

Consequently some shift-one residual has nonzero quadratic coefficient at this marked characteristic-zero point. It cuts the dimension as claimed. After completing there in characteristic zero the residual is a unit times $t^2$, and all the others belong to $(t^2)$. This proves the asserted local ring and explains why retaining the positive row matters.

## Replay

Run from the repository root after the [reference replays](cyclic-reflection-surfaces.md#replay).

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_reflection_divided.py" --workers 4
~~~
