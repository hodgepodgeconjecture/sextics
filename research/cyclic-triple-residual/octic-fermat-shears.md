# Octic solutions at five and the first lift to 25

The pinned sextic $F$ reduces to $H=\sum_j Z_j^6$ modulo 5. Write $A=X_0^3Y_0^3$ and use the variable order $(X_0,X_1,X_2,Y_0,Y_1,Y_2)$. The following fully diagonal-invariant octic denominator and degree-nine numerator satisfy both ordinary identities in characteristic five:
$$
D=X_1^5X_2^3+Y_1^5Y_0^3,\qquad
N=A(0,X_2^3,0,0,Y_0^3,0).
$$
Direct expansion gives $N(H)=AD$ and $D\operatorname{div}N-N(D)=0$. The denominator is coprime to $H$, and $D$ and the components of $N$ have no common factor. The coefficient of $X_2^3$ in the cover remainder is $X_1^5$.

## Families of exact residue pairs

For a cubic invariant vector field $V$, use the integral pair at five given by $D=V(F)$ and $N=AV$. Assume $V$ has a single component in a variable absent from $A$, or has several such components, all independent of the coordinates they differentiate. In the single-component case $V=P\partial_i$, the terms containing $\partial_i P$ cancel. In the second case $\operatorname{div}V=0$ and $V(V_i)=0$. In both cases
$$
N(F)=AD,\qquad D\operatorname{div}N-N(D)=-A\sum_{ij} V_i V_j F_{ij}.
$$
Every second partial of $F$ vanishes modulo five. Thus the residue pair satisfies both identities. For the families below, $\bar D=\sum V_i Z_i^5$ is nonzero for $V\ne0$ because the degree-three coefficients give disjoint monomial supports on different components. Also $H$ is irreducible by smoothness. If $H$ divided $\bar D$, its quadratic multiplier would give the same multiplier times $Z_j$ on every component by uniqueness of the degree-three representation in the fifth powers. Each family omits some coordinate, forcing that multiplier to vanish.

The table lists all cubic monomials of the required weight on the indicated components, with the stated independence restriction in the last four rows.

| Active coordinates allowed | Number of parameters |
| --- | ---: |
| $X_1$ | 8 |
| $X_2$ | 4 |
| $Y_1$ | 8 |
| $Y_2$ | 6 |
| $X_1,Y_1$ | 5 |
| $X_1,Y_2$ | 4 |
| $Y_1,Y_2$ | 3 |
| $X_1,Y_1,Y_2$ | 4 |

**None of these projective residue pairs admits an ordinary lift modulo 25 over the integers of any finite unramified extension of $\mathbb Q_5$.** The obstruction holds at every geometric residue point. Within a single-component family the different cubics multiply the same rational field by a common factor in its numerator and denominator. A putative lift may change every coefficient independently and break that common factor. The displayed two-component example already has no such factor.

## Lift calculation

Lift the coefficients of $V$ arbitrarily to the unramified integer ring. Any lift of the prescribed pair to precision 25 has the form $(D+5d,N+5n)$. Reducing its first identity after division by five gives $n(H)=Ad$. Each admissible denominator monomial $m$ has $Am$ divisible by some $Z_j^5$. Choose the numerator term $Am/Z_j^5$ on that component. All additional numerators for this $d$ come from the Koszul relations on the six fifth powers, which form a regular sequence. The monomial grading projects general corrections onto the required weights in both linearized equations. Thus using those weights tests all corrections to the prescribed residue pair.

Write $B_d(n)=d\operatorname{div}n-n(d)$. The second lift identity is
$$
 B_{\bar D}(n)+B_d(\bar N)=A\sum_{ij}V_i V_j\overline{F_{ij}/5}\pmod{H}.
$$
The right side retains the mixed coefficients of the pinned sextic. Division by the monic polynomial $H$ in $X_2$ gives unique remainders. If $p$ are the parameters of $V$, the resulting system is $M(p)y=b(p)$ with one shared vector $y$ for all corrections, $M$ linear and $b$ quadratic. For each degree from zero through two, multiply the rows by all monomials of that degree in $p$. Eliminating the columns involving $y$ gives necessary homogeneous equations purely in $p$. The replay normalizes the first nonzero coordinate on each projective chart and computes its Gröbner basis over the field of five elements. A unit ideal excludes the entire chart over the algebraic closure. When a coordinate power vanishes, it restricts to the smaller supported family and repeats the elimination. All charts are exhausted.

The result concerns lifts of the prescribed shared pairs in this integral model. Other residue numerators, general invariant cubic fields, and lifts with fractional five-adic valuations are outside the calculation.

The [denominator lifting tests](octic-denominator-lifts.md) vary the residue numerator as well and follow the whole projective $X_1,Y_1$ shear family in the characteristic-zero denominator model.

The [unramified denominator tests across all eight families](octic-unramified-shear-families.md) vary the residue numerator and distinguish geometric residue loci from the finite-field census.

All eight families are [excluded over the five-adic rationals, allowing numerator poles](octic-rational-shear-exclusion.md).

## Replay

From the repository root run

```sh
python research/cyclic-triple-residual/octic_fermat_shears.py
```
