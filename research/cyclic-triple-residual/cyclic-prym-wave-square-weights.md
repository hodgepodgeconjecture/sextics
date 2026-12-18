# The two directions of regularity for the square section

**Result for review over $\mathbb C$ at $k=5/7$.** The common weight on the [center cover](cyclic-prym-wave-square-trace.md#the-rational-curve) has zero holomorphic space in the character needed for the traced moment. Regularity on the generic $d$-curve alone leaves five parameters. Regularity on the generic $x$-curve as well eliminates them all. This already holds before imposing closedness or a value for the moment.

The independent two-direction argument and two finite-field checks were supplied by `hodgepodgeconjecture` for [the original construction](https://github.com/hodgepodgeconjecture/sextics/blob/6e6729af79ab1ac5c9b058989d3e7fa558edd6c0/research/cyclic-triple-residual/cyclic-prym-wave-square-trace.md). Both checks were reproduced. Here we give a separate [rational replay](cyclic_prym_wave_square_weights.py) and identify the two tangent spaces whose intersection causes the vanishing. Prepared with OpenAI Codex assistance.

## The character required after summing the positions

Use $z=\rho^{-3},\ w=z^2-4$, independent $x,\rho,d$, and
$$
 \begin{aligned}
 B&=(1+2k/w)x,\qquad M=kx-3zd,\qquad C=k^2x^2/w+3\rho z d^2,\\
 D&=C+B^2M-kB,\qquad f=k^2-4MC,\qquad \ell=k^2wD+(k^2+w)f,\\
 E&=1+x^6+2zd^3,\qquad g=f\ell E,\qquad
 \mathcal Y^6=P=w^{10}f^4\ell^5 E.
 \end{aligned}
$$
Here $M,C,D$ denote the subscript-zero quantities in the center calculation. Both generic univariate polynomials $g$ are squarefree at full degree, as checked below. The simple roots of $E$ away from $f\ell$ give degree six for the cover.

Sum all 24 positions with the **same** two-form at a fixed center. By the [inner identity (2)](cyclic-prym-wave-square.md#the-identity) and [outer identity (2)](cyclic-prym-wave-square-trace.md#the-rational-curve) the summed differential is a base one-form times $\mathcal Y$, with the common reference scales stripped off. In particular the logarithmic differential of $z^2E/j^3$ is on the base. The [trace convention](cyclic-prym-wave-moment.md#the-field-and-the-moment) holds $Z,\theta$ common. Only the character inverse to $\mathcal Y$ can contribute in the sum over its six choices.

A further finite extension carrying a common weight can be traced down first by the projection formula. Trace preserves holomorphicity on smooth proper models in characteristic zero. For instance, at a divisorial valuation pass to an unramified residue extension and use parameters with $t=v^e$. The sum over the roots preserves regularity in the horizontal coefficients. For a term involving $dv$, a power $v^i$ can survive only for $i\equiv e-1\bmod e$, compensating the denominator of $dv=dt/(ev^{e-1})$. This suffices by regularity in codimension one on smooth models. Projection to the character also preserves regularity by birational invariance. Thus one need only consider
$$
 \sigma=\frac{\iota_V(dx\wedge d\rho\wedge \mathrm d d)}{\mathcal Y},
 \qquad V=X\partial_x+R\partial_\rho+U\partial_d ,
 \qquad X,R,U\in K(x,d),\quad K=\mathbb C(\rho).
$$

## Both complete generic curves

Fix one direction $s=d$ or $s=x$. At a moving finite root $\gamma$ of multiplicity $j=1,4,5$ in $P$, write $s=\gamma+v^e$ with $e=6/\gcd(6,j)$ after a residue extension. Then $\mathcal Y$ has order $ej/6$ between one and $e-1$. In terms containing $dv$ the factor $v^{e-1}$ from $ds$ allows no pole of the corresponding rational coefficients, since such a pole would have order at least $e$. In the horizontal term, using the motion $d\gamma$, the remaining coefficient must also be regular and its adjusted value must vanish. This is precisely tangency to the root, or $g\mid V(g)$ for all roots together. At unbranched finite points all three coefficients must be regular.

At infinity use $d=v^{-1}$ or $x=v^{-2}$, respectively. The orders give the following bounds.

| Variable | Degree of $g$ | Degree of $P$ | Pole order of $\mathcal Y$ | Degree bounds on $X,R,U$ |
|---|---:|---:|---:|---|
| $d$ | 9 | 30 | 5 | $3,3,5$ |
| $x$ | 12 | 33 | 11 | $5,4,4$ |

For example $dx$ costs three orders at the latter infinity, and a power of $x$ costs two. By unique factorization $K(x)[d]\cap K(d)[x]=K[x,d]$. Thus the bidegrees in $x,d$ are bounded by
$$
                   X:(5,3),\qquad R:(4,3),\qquad U:(4,5).              \tag{1}
$$
There are 74 coefficients. The leading $d$ coefficient of $g$ is in $K^\times$, so divisibility over $K(x)$ gives divisibility in $K[x,d]$. By squarefreeness we can test tangency to each of $f,\ell,E$ separately.

## Two surviving planes with zero intersection

For $B_0=f$ or $\ell$ the **whole** space satisfying (1) and tangency just to $E,B_0$ is
$$
       \boxed{\quad (a+b x) B_0(\rho\partial_\rho+d\partial_d),
                              \qquad a,b\in K .\quad}                  \tag{2}
$$
These two dimensions always work. Indeed $E$ depends only on $x,d/\rho$ and the field is divisible by $B_0$. The bounds follow from the two cubics. The rank calculation below proves that no other fields work. The two spaces intersect trivially since $f,\ell$ are relatively prime of degree three in $d$. This identifies the obstruction on the center cover. Even the three choices of $\rho$ together cannot give a nonzero full trace with a shared holomorphic weight in each group.

### Independent calculation over the rationals

Differentiate each branch polynomial $A=f,\ell,E$ before evaluating $\rho=2$. At this value specialize $d=1$ and $x=1$ in turn for the full-degree squarefreeness tests on $g$. For the linear conditions specialize $d=1,\ldots,10$ and reduce
$$
                  X A_x+R A_\rho+U A_d\pmod{A}
$$
in **$x$**. In (1) order the fields as $X,R,U$ and the monomials by increasing $x$ exponent, then increasing $d$ exponent. Stack the coefficients of the remainders in increasing order at each $d$. Each of $f,\ell$ gives 30 rows and $E$ gives 60. Clear each row by the positive least common denominator and divide by the positive gcd, leaving zero rows zero.

Each 90-row pair with $E$ has rational rank 72. For a direct check of the intersection, take the first 24 rows of $f$, the first 24 of $\ell$, then the first 26 of $E$. The exact integer determinant has 1002 digits in absolute value and is $3617$ modulo $10007$. All divisions are defined at this specialization. These rows are necessary, so rank lower bounds suffice without any interpolation assumption. Each nonzero minor gives a nonzero rational function over $K$ before evaluation. No unknown vector field needs to specialize at $\rho=2$. This proves (2) and the vanishing, also after extending the coefficient field.

For comparison, the supplied check used the coefficient equations $V(g)=Hg$ with a cofactor of bidegree at most $(4,4)$, and independently remainders in $d$ at sampled $x$. The bidegree follows from the bound $(16,13)$ on $V(g)$. Clearing a factor depending only on $\rho$ changes $H$ by a multiple of $R$, within this bound on $H$. The two ranks reproduced at $(p,\rho)=(1009,3),(1013,7),(1021,7),(1031,8),(1033,11)$ were 99 with the cofactor and 74 without it.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_square_weights.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. The analytic closed weights over a small bidisc and the original moment identities remain valid. The result concerns the shared compact input on this cover. It leaves separate weights at individual inner points, other moving divisors and the [protected certificate](../../data/cyclic-triple-residual/instance.rec) open.
