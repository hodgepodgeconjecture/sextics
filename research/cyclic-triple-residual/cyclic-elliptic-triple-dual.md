# A ramified fiber and the ordinary scaling

**Result for review.** On the [triple-root plane](cyclic-elliptic-triple.md) of the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), suppose the smooth elliptic source has reduced common divisor twice a fiber over zero, now **ramified**, so this divisor is $4P$. Assume the reduced projection is birational and $v$ is a unit at $P$. There is no lift with integral variables in the ordinary scaling described below. This is a conditional exclusion. The valuation estimates establishing the weights for two distinct points need a new argument at one ramified point.

## 1. One value and one derivative

Use $e=5$, $u=x^3$, $q=x^2$ on reduction, and $Y^2=H(x)$ with $H_0=0$, $H_1\ne0$ on reduction. On the lift normalize $u_2=q_3=0$ in the scalar part and $u_3=q_2=1$, as in [the two-point calculation](cyclic-elliptic-triple-projection.md#5-where-the-weights-come-from). Normalize one unit coefficient of the odd part of $v$. By ordinary scaling we mean that in the pair basis $1,Y$ the coefficients at zero have at least the following orders, with $\nu(e)=1$.

| Row | constant | $x$ | $x^2$ | $x^3$ |
|---|---:|---:|---:|---:|
| $u$ | 3 | 2 |  |  |
| $q$ | 2 | 1 |  |  |
| $A$ | 2 | 1 |  |  |
| $B$ | 1 |  |  |  |
| $C$ | 11 | 10 | 9 | 8 |

The frame, including the three transverse rows, is integral as before. Allow arbitrary motion of $H_0$ with positive valuation and arbitrary coefficient ramification subject to these bounds.

On reduction the equation is
$$
                2(x^5A+B)=3xv^2+(3x^2+2x)v+x^6 .
$$
Write $v=P(x)+(\gamma+\beta x)Y$ with at least one of $\gamma,\beta$ nonzero. The odd part is $x(P-3-2x)(\gamma+\beta x)Y$. Since $A_0,A_1$ vanish, its scalar multiplier after removing $xY$ is constant. At $\beta=0$ this would force $P-3-2x$ constant and then the scalar degrees four and five would force $H_3=H_4=0$. Thus $\beta\ne0$, $P=3+2x$. If $\gamma=0$ the scalar degree four forces $H_1=0$, impossible. Normalize $\gamma=1$. Then $B_1=4$, $A_2=\lambda=4\beta^2 H_4$, and $A_3=0$.

Put $x=eZ$ and reduce the scaled identity in the free rank-two algebra over the polynomials in $Z$. It now has $Y^2=0$. Thus $V=3+Y$ with **nonzero** derivative in $Y$. The calculation of the [leading polynomial](cyclic-elliptic-triple.md#3-two-sheets-and-nine-equations) uses only polynomial identities and gives the same $P_i$ with $B_1=V-V^2=4$. The infinity comparison still gives $a=A_1-\lambda r$ scalar in the leading variables, using $3\beta^2 H_4=2\lambda$. This comparison is the odd coefficient of $x^{16}$ in the divided equation at the next order, as at distinct points. Centering the quadratic and solving $W,g,c$ work over the dual numbers since $V(2-V)$ is a unit. The linear and constant entries of $C$ are free pairs while its cubic and quadratic entries are scalars.

Define the six polynomials after these solves by
$$
         E=(P_7,P_6,P_5,P_4,P_3,P_2-fP_3).
$$
They are regular near $V=3$. The scalar data must satisfy $E_0,\ldots,E_3=0$ (indexing the list from zero). Since $V^5$ is scalar, the odd parts of **all six** must vanish. Thus for the coefficients of $Y$ in the three centered unknowns we require
$$
          \left.\frac{\partial E}{\partial(f,D,b,V)}\right|_{V=3}
                      (f_Y,D_Y,b_Y,1)^t=0.                          \tag{1}
$$

## 2. No exceptional parameter

The matrix in (1) has rank four at every geometric solution of the first four scalar equations, for **every** $\lambda$. Here is a polynomial row certificate of this fact.

The [driver](cyclic_elliptic_triple_dual.py) uses the [symbolic elimination](cyclic_elliptic_triple_finite.py) giving $F=S^6 E$ with $S=V(2-V)$. For the last column it computes
$$
                  S^6 E_V=F_V-(S_V/S)F
$$
in characteristic five before setting $V=3$. The correction matters in the last two rows, whose scalar values need not vanish. All four columns are thus multiplied by the same nonzero constant.

Use weights $1,2,3,2$ on $f,D,b,a$. Reduce monomials by the four scalar equations in weights zero through 23, leaving polynomial coefficients in $\mathbb F_5[\lambda]$. The pivot rows at weight $w$ come from the monomial multiples of the four equations with respective multipliers of weight $w-4,\ldots,w-7$. Coefficients at weight $w$ are constant in $\lambda$, so Gaussian elimination here only divides by nonzero field elements. The lower terms have already been reduced. There are 70 free monomials, including 1, of weights at most 14. For the argument we only need these reductions to be valid identities modulo the four equations.

Multiply each of the six derivative rows by each of the 70 monomials, then reduce each entry. The maximum weight required is $14+9=23$. This gives a 420 by 280 matrix over $\mathbb F_5[\lambda]$, with 70 coordinates for each of four entries. The [row elimination](cyclic_elliptic_triple_dual.cpp) orders terms first by exponent of $\lambda$, then by column. When two rows lead in the same column, use the lower-degree row to cancel the other's leading coefficient with a monomial multiple. This uses no polynomial denominators. The final 280 pivots are **all constant**, checked directly by inspecting the rows above each leading position.

The derivative rows with their monomial multipliers therefore generate even the four constant unit vectors modulo the scalar equations. At any scalar solution the evaluated six rows span the full four-dimensional row space. This contradicts (1). In particular the obstruction includes the special values where the 70-dimensional algebra of [the coincident-value calculation](cyclic-elliptic-triple-projection.md#8-coincident-values-for-a-birational-projection) might cease to be generated by $a$.

## Replay

Use NumPy, SymPy and g++ with C++17 and assertions enabled.

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_triple_dual.py
~~~

The missing case is a different scale at the ramification point. In a local uniformizer the orders of the reduced $u,q$ are six and four. In particular a small odd coefficient of a lifted row can contribute at a different order from the scalar coefficient at the same power of $x$.
