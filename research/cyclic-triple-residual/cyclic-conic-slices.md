# A dimension test for conics at five

At the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), no surface of distinct conics can specialize through **any of 5,292 divided incidence points** described below. The test allows arbitrary motions of the conic and of its plane in characteristic zero. The sample restricts the *reduction* to a paired plane and a smooth conic over the prime field in its specified coordinates. It leaves out other planes, further residue fields for the conic, and singular reductions.

The calculation also illustrates a hazard for the [two-parameter strategy](cyclic-two-parameter-simplicity.md#a-sufficient-geometric-input). In 114 cases the divided special-fiber normal calculation has nonzero alternating pairing for at least one first-layer label, both parameter directions lift to first order, and all vertical quadratic obstructions vanish. In the full two-variable vertical calculation the first nonzero obstruction has degree three in 36 cases and degree five in 78 cases.

## The divided chart

Write $7F=7F_0+5S$ with notation as in the [simplicity proof](cyclic-two-parameter-simplicity.md). A smooth conic in the special fiber lies on a plane in $F_0=0$. Indeed after choosing its three plane coordinates to be the binary quadratics $s^2,st,t^2$, the nine products of a fifth power of one coordinate and another coordinate are linearly independent. Their binary exponents $5i+j$ are distinct for $0\le i,j\le2$. The restriction of the Fermat sextic in characteristic five is a combination of just those products.

Pair the six ambient coordinates and in each pair use the lesser index as an independent coordinate $r_i$ and the greater as $\rho_i r_i$, with $\rho_i^6=-1$. There are $15\cdot6^3=3240$ such planes over $\mathbb F_{25}$. Write $M$ for this substitution. Lift the three roots to true sixth roots of $-1$ over the unramified ring. Normalize the conic $g$ by fixing one coefficient to one.

For any characteristic-zero conic specializing as above, the plane in this chart necessarily has second entries
$$
 \rho_i r_i+5L_i(r)
$$
with integral linear forms $L_i$, even after ramification. To see this, normalize the valuation by $v(5)=1$. If the smallest positive valuation among the corrections were less than one, divide the restricted sextic by a uniformizing power of that valuation. Its reduction would be a nonzero linear combination of the nine $r_i^5 r_j$ vanishing on the conic. This contradicts independence. The division is legitimate since $g$ is primitive and its complementary quartic has at least the same valuation as the product by Gauss's lemma. For the same reason the complementary quartic is divisible by five in the original incidence equation.

After dividing by five the special fiber has equation
$$
 S|_M + 42\sum_i \rho_i^5 r_i^5 L_i = g h
$$
in the ordinary ternary polynomial ring, with $h$ quartic. The nine coefficients outside the box determine $L_i$ uniquely. The remaining equations are precisely
$$
 S|_M=gh\quad\text{in}\quad T=\overline{\mathbb F}_5[r_0,r_1,r_2]/(r_0^5,r_1^5,r_2^5).
$$
Multiplication by $g$ from $T_4$ to $T_6$ is injective by the same independence on the conic. The two dimensions are 15 and 19. For each of the 3,100 smooth projective quadratics over $\mathbb F_5$ the replay checks injectivity, uses four cokernel rows to test every plane, and recovers the unique $h$ on a match. There are 10,044,000 plane and conic pairs in the test.

## Local dimension with all motions allowed

The differential is $J(e,k)=he+gk$ in $T_6$, deleting the normalized coefficient of the variation $e$ of $g$. Thus there are 20 variables and 19 equations. The following bounds come from the [replay](cyclic_conic_slices.py).

| Tangent dimension $m$ | Number | Degree sufficient to certify the dimension bound |
| ---: | ---: | ---: |
| 1 | 2,852 | 1 |
| 2 | 2,096 | 10 |
| 3 | 332 | 6 |
| 5 | 12 | 6 |

When $m=1$ the tangent bound suffices. Otherwise eliminate the independent linear equations in complete local rings. The program chooses a partial inverse $P$ with $JPJ=J$ by row reduction and a basis of cokernel tests $K$. It takes $m-1$ independent vectors in $\ker J$ as the linear terms of a formal hyperplane slice in the $m$ free coordinates. At each higher degree form $b$, the part of $ek$ from preceding orders. The pivot correction is $-Pb$, and $Kb$ gives the coefficients of the remaining equations. This computes a genuine slice because all corrections use only pivot columns, complementary to the kernel. The nonlinear term is exactly bilinear.

With one slice variable it suffices to find a nonzero coefficient. Otherwise at truncation degree $d$ make rows of all monomial multiples of the residual series modulo terms above degree $d$. Each series starts at degree at least two, so shifts through degree $d-2$ suffice. If deleting the last degree lowers rank by the number of monomials of that degree, every degree-$d$ monomial vanishes modulo the equations and terms of degree $d+1$. Nakayama's lemma kills the $d$-th power of the maximal ideal. Hence the sliced germ has dimension zero and the original germ has dimension at most one. Choices of directions are only a means to find a witness. Every slice used is tested for independence and the required rank, also valid over algebraic extensions.

This gives the characteristic-zero bound as well. The divided model is of finite type over a discrete valuation ring and is the ordinary incidence chart after inverting five. A horizontal component with generic fiber dimension at least two through one of these closed special points would have special local dimension at least two there, by the dimension formula and the principal ideal theorem applied to five. This argument does not require the entire divided model to be flat. It does not assert that every special point lifts.

## Why the pairing test alone would mislead

For the family $7F_0+5(aS+bB)$ use $(a,b)=(1,0)$ in this chart. The $a$ column is already in the differential image via variation of $h$. Of the cases with $m=2$, exactly 198 also admit the $b$ column and have identically zero quadratic obstruction on the two vertical tangents. Thus $K(B|_M)=0$ and every coefficient of $K(ek)$ on that tangent space is zero.

The divided normal map on the special conic has entries $r_0^5,r_1^5,r_2^5,h$ up to signs and units. This uses the three rescaled plane motions and the conic motion. For each tangent $(e,k)$ write the ordinary product $he+gk=\sum r_i^5 D_i(e,k)$ to recover the rescaled linear motions. For another tangent $(f,l)$ and a restricted monomial $U$, choose $j$ with nonzero $r_j^2$ coefficient in $g$, and let $i,p$ be the other indices. The determinant test is the coefficient of $r_i^4r_p^4r_j$ in
$$
 U\big(D_j(e,k)f-D_j(f,l)e\big)\pmod{(g,r_i^5,r_p^5)}.
$$
All $g$ here have coefficients in the prime field, and the replay finds such a $j$ in every tested case. On the cover $r_i\ne0,r_p\ne0$ lift $U$ via the corresponding two slots of the divided map. Wedging their difference with the tangents gives the displayed numerator over $r_i^5r_p^5$ up to a unit. The trace on $H^1(C,\mathcal O_C(-1))$ picks this coefficient. Indeed the complete intersection $(r_i^5,r_p^5,g)$ has one-dimensional top degree nine with this basis, by monic division in $r_j$. Equivalently the boundary to $H^2(\mathbb P^2,\mathcal O(-3))$ divides by $g$ and takes the coefficient with all exponents $-1$. Each restricted monomial is used up to a nonzero scalar.

The protected label alone gives zero in all 198 cases. The other labels detect 114. This is a calculation for the divided map in characteristic five, with no inference of nonvanishing over characteristic zero. Repeating the unsliced recurrence in both vertical coordinates gives the obstruction orders reported above. These cases are a reason to demand an actual family in the geometric criterion.

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_conic_slices.py
~~~
