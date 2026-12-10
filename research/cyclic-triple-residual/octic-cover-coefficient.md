# The cover coefficient of an invariant octic must change

Let $F$ be the pinned sextic and $A=X_0^3Y_0^3$ the protected source. Put $u=X_2^3$. The sextic is monic quadratic in $u$, so every fully diagonal-invariant degree-eight denominator has a unique remainder $d+ue$ modulo $F$. The octic $d$ and quintic $e$ involve only $X_0,X_1,Y_0,Y_1,Y_2$. Write $e_*$ for the coefficient of $u$ in the [known first-equation lift](first-octic-direction.md).

**For every fully diagonal-invariant octic certificate over the complex numbers, $e$ must lie outside the line spanned by $e_*$.** This includes the exclusion of $e=0$. The calculation applies throughout the invariant parameter space, including the Jacobian slice.

## Restricting the denominator

Modulo Euler multiples, the first identity $N(F)=AD$ gives the denominator parameters $t,v_1,\ldots,v_{35}$ of the [ordinary equations](first-octic-direction.md#exact-equations-on-all-35-invariant-parameters). In these coordinates $e=t e_*+L(v)$, where $L$ takes each cubic Jacobian correction to its coefficient of $u$. The rational matrix of $L$ has rank 21. The coefficient functional
$$
\lambda(e)=[X_0Y_2^4]e-[X_1Y_0Y_2^3]e
$$
vanishes on every column of $L$ and gives $26460$ on $e_*$. The verifier uses the common scale factor 35 of the ordinary equations and obtains $926100$ on the first column. Thus $e$ is proportional to $e_*$ exactly when $L(v)=0$. This leaves the parameter $t$ and 14 independent kernel directions. The resulting 15-dimensional vector space includes arbitrary corrections in that kernel.

## Imposing the second identity

Choose an integral basis over the rationals for the kernel by clearing denominators. Restrict the denominator and its first-equation numerator to the 15 resulting parameters, denoted by $s$. Add the full space of numerator syzygies with coefficients $k_j$. Averaging provides a numerator in the required character whenever an invariant denominator works. Expand $D\operatorname{div}N-N(D)=FC$, allow all products $s_i k_j$ to vary independently, and eliminate those columns and the coefficients of $C$ over the rationals. Their rank is 1374. Every actual solution satisfies the resulting integral quadrics in $s$.

At each of 101 and 103 these quadrics have rank 77. Their products with the 15 coordinates span all 680 cubic monomials. Thus a maximal minor of the integral cubic coefficient matrix is nonzero modulo each prime, proving full rank over the rationals. In particular every coordinate cube belongs to the ideal over the complex numbers. Their common vanishing forces $s=0$, which supplies no projective denominator.

For a constructive search one can choose a basis of the 21-dimensional image of $L$ and normalize one nonzero coordinate of $L(v)$ to one. These charts cover all remaining fully invariant octic candidates, including $t=0$. A candidate still requires a single set of $k_j$ satisfying the original second identity.

## Replay

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_cover_coefficient.py
```
