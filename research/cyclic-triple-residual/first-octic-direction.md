# The first denominator class outside the Jacobian ideal

For the protected source $A=X_0^3Y_0^3$ on the pinned sextic, multiplication by $[A]$ has its first nonzero kernel in degree eight. That kernel is a single invariant line over the rationals. An explicit representative solves the first ordinary certificate equation exactly. Its obstruction to the second equation survives in the Jacobian ring for every choice of numerator with that denominator. Changing the representative gives a concrete quadratic problem.

There is also a stronger lower bound for symmetric supports. **Every degree-seven denominator that transforms by a character of the diagonal group is excluded over the complex numbers**, for all 18 characters. A possible degree-seven denominator would have to mix characters. The [unrestricted lower bound](small-denominator-bound.md) already excludes every degree six or less.

The [projection-line calculation](octic-projection-line.md) bounds the complex dimension of the invariant octic obstruction locus by one. The [dyadic arithmetic calculation](octic-dyadic-fibers.md) excludes its projective points over all number fields of degree at most three.

## Exact first equation

Let $R=\mathbb Q[Z_0,\ldots,Z_5]/J(F)$ and $E_1$ be $N(F)=AD$. The [replay](octic_source_lift.py) uses the hash-checked input and no precomputed ranks. It appends all degree-$d$ monomial multiples of $A$ to the Jacobian columns in degree $d+6$ in each character, and checks the sum of the Jacobian ranks against the regular-sequence Hilbert series.

| $d$ | $\dim R_d$ | Rank of multiplication by $[A]$ | Kernel dimension |
| --- | ---: | ---: | ---: |
| 6 | 426 | 426 | 0 |
| 7 | 666 | 666 | 0 |
| 8 | 951 | 950 | 1 |

The modular minors at 101 give characteristic-zero lower bounds on the multiplication ranks. Degree-six injectivity also implies injectivity in smaller degrees. Indeed any nonzero class below degree six has a nonzero multiple of degree six by the perfect pairing in the Artinian complete intersection, whose top degree is 24.

For the reverse bound at degree eight we supply the [rational polynomial tuple](octic-source-lift.json) $(D_*,N_*)$. It has 15 denominator monomials and 22 numerator monomials. Direct expansion gives $N_*(F)=AD_*$. The invariant Jacobian block in degree eight has rank 39 over the rationals and at 101; adjoining $D_*$ gives rank 40 at 101. Thus $[D_*]\ne0$ over the complex numbers. This proves the exact rank and uniqueness of the line. The character Hilbert dimensions used to check Jacobian ranks are obtained by counting monomials with all exponents at most four. Indeed the Koszul character series is the same as for the Fermat gradients, since all six pure sixth powers have weight zero.

## Degree-seven denominators in a single character

By injectivity in degree seven, any candidate is $D=V(F)$ for a quadratic vector field $V$. The representation is unique because the first Koszul relations between the quintic partials have total degree ten. Write $N=AV+K$, where $K(F)=0$. Modulo $J(F)$ the second equation implies
$$
 [A\,\textstyle\sum_{i,j} F_{ij} V_i V_j]=0\quad\text{in }R_{14}.
$$
Here $F_{ij}$ denotes a second partial. This deduction retains the full ordinary equation $D\operatorname{div}N-N(D)=FC$. Adding $qE$ to $V$, with $q$ linear and $E$ the Euler field, changes $D$ by $6qF$ and preserves the equation modulo $F$ after adding $AqE$ to $N$. Remove exactly the monomials divisible by $Z_5$ in $V_5$ to choose a representative. A genuine denominator coprime to $F$ remains nonzero.

The three diagonal weights are those in the [degree-six proof](small-denominator-bound.md). For a semi-invariant $D$ of character $h$, each monomial in $V_i$ must have weight $h+\mathrm{wt}(Z_i)$. The [quadratic replay](low_degree_corrections.py) forms **every** equation above in this space. At 101 the corresponding homogeneous ideal contains every monomial of some degree at most five, separately for each of the 18 characters. Thus none of the 18 projective systems has a geometric point. The degree-14 Jacobian block ranks equal their characteristic-zero dimensions. As in the degree-six proof, these are reductions of the projective systems over $\mathbb Z_{(101)}$, and projectivity rules out characteristic-zero points. This covers every hypersurface with a degree-seven equation transforming in a single character. General sums of characters can have cross terms and are outside this exclusion.

## The second equation and its dependence on the representative

Put $B_D(N)=D\operatorname{div}N-N(D)$. For any syzygy $K(F)=0$, the entries of $K$ and $\operatorname{div}K$ belong to $J(F)$. To see the divergence claim, express $K$ as a sum of polynomial multiples of the Koszul relations. The terms in the second partials cancel by antisymmetry. Thus $[B_D(N)]$ is independent of the lift of $E_1$ for fixed $D$. In degree 16 the Jacobian block of weight $\mathrm{wt}(A)$ has rank 1424 in characteristic zero and at 101. Adjoining $B_*=B_{D_*}(N_*)$ gives rank 1425 at 101. Consequently the displayed $D_*$ cannot satisfy the ordinary second equation with any numerator.

Every degree-eight solution of $E_1$ outside $J(F)$ has, after scaling, the form $D=D_*+V(F)$ for a cubic vector field $V$. One first-equation lift is $N_*+AV$. Reducing its second equation modulo $J(F)$ gives the necessary condition
$$
 0=[B_*+A(D_*\operatorname{div}V-2V(D_*)-\textstyle\sum_{i,j}F_{ij}V_iV_j)]\quad\text{in }R_{16}.
$$
The cross term follows by differentiating $N_*(F)=AD_*$ along $V$. In particular $N_*(V(F))\equiv D_*V(A)+AV(D_*)$ modulo $J(F)$. All terms and signs use $F$ as recorded, with the factor seven removed from the integral Hessian used in the replay.

For invariant $V$, the six coordinate components have $(5,8,4,8,8,6)$ cubic monomial directions. Four Euler multiples account for the difference between 39 coefficients and 35 independent adjustments modulo $F$. The obstruction lies in a 59-dimensional character block. At 101 the coefficient matrix of the linear part has rank 35; adjoining $B_*$ raises it to 36. These minors and the Euler upper bound show that the linear part alone cannot cancel the obstruction over the complex numbers. Including the quadratic coefficients gives rank 59. These ranks concern the coefficient columns; solving for products of the same 35 variables is a further condition.

There is a projective test for sparse corrections. Homogenize with $t$, giving $t^2 B_*+t$ times the linear part plus the Hessian quadratic part. For each of the 15 pairs of coordinate indices, allow arbitrary invariant cubic entries on these two coordinates, including **every** admissible monomial, and set the other four entries to zero. No Euler gauge is removed on any pair. In each case the homogeneous ideal over the algebraic closure at 101 contains a full graded piece in degrees three through five. Flat Jacobian ranks and projectivity again lift the exclusion to characteristic zero. Hence no invariant correction supported on at most two coordinate entries solves the obstruction. The replay computes each successive homogeneous quotient by multiplying all preceding relations by the variables and equating duplicate monomial reductions.

The full 35-parameter invariant system, arbitrary mixed-character corrections, and the degree-eight branch with $D\in J(F)$ remain open. An actual zero of the displayed obstruction would be a specific denominator to test in the **full linear** system for $N,C$. It would take exact verification of both equations to give a certificate.

## Exact equations on all 35 invariant parameters

The [equation exporter and fixed-parameter checker](octic_equations.py) performs fraction-free integer elimination. It can reconstruct both the 59 independent Jacobian-quotient quadrics and a stronger set of **62 independent rational quadrics** on the same chart. Each output records the 35 monomial vector fields, the homogenizing coordinate $t$, and the order of the 666 degree-two monomials. Setting $t=1$ covers the invariant degree-eight class outside the Jacobian ideal. The generated integer rows can be large, so the reproducible exporter is stored on the branch.

For the stronger system write the 36 basic denominators as $D_i$ and their first-equation lifts as $N_i$, including $(D_*,N_*)$. Let $q=(t,v_1,\ldots,v_{35})$. A first-equation numerator for a denominator in this chart may be chosen in the source character by averaging. Every such numerator is $\sum q_i N_i+\sum k_j K_j$, where the 162 degree-nine fields $K_j$ are the homogeneous Koszul generators in the required character with quartic multipliers. In the second equation, treat all $q_i k_j$ temporarily as independent variables. The 249 degree-ten multiples of $F$ account for the arbitrary right side. The resulting 6,081 nuisance columns have exact rank 1,420. Projecting the 666 symmetric quadratic columns gives 62 nonzero integer rows. Their reductions at 107 are independent, proving exact rank 62. Every genuine solution satisfies all 62 quadrics. The product relaxation means a common zero still requires a check in the original system.

For a proposed rational adjustment, the checker fixes $q$, restores the shared 162 coefficients $k_j$ and tests the ordinary equation by exact linear algebra. At the zero adjustment the coefficient and augmented ranks are 378 and 379. Export or test from the repository root with

```sh
python research/cyclic-triple-residual/octic_equations.py --ordinary --output octic-quadrics.json
python research/cyclic-triple-residual/octic_equations.py --test parameters.json
```

The input for the second command is a JSON array of 35 integers or rational strings in the export order. The first equation is already exact on the chart; the second command decides the full ordinary system for that denominator.

We also [searched the full chart numerically](octic_numerical_search.py), using 24 real and 24 complex initializations on the 59 necessary equations, with their coefficient rows orthonormalized and the denominator scale specified in the code. The smallest observed residual norm was about 0.0493 in this normalization. This search produced no point for exact recovery and gives no lower bound on the residual at other parameter values. The rank computations, degree bounds and sparse exclusions above are independent of the numerical search.

## Control on the Fermat fiber

On $F_0=\sum_i Z_i^6$, let $I$ contain three coordinates and separate $X_0$ from $Y_0$. Then $D_I=\sum_{i\in I}Z_i^6$ and $N_i=AZ_i/6$ on $I$, zero otherwise, satisfy both strict equations. There are 12 oriented choices. The [Fermat deformation replay](fermat_join_deformation.py) allows arbitrary homogeneous first-order changes of $D,N$ and the full multiple $F_0 C_1$ in the ordinary second equation. It separates the six distinct Fermat characters of the mixed monomials in $F-F_0$. For all 12 displayed tuples, individually, the coupled direction is obstructed already at first order. This concerns these particular numerator-denominator tuples at the Fermat fiber.

Run the linked Python programs from the repository root. The algebraic ranks and polynomial identities use exact arithmetic. Prepared with OpenAI Codex assistance for the research branch.
