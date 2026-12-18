# Separating the marked position from the parameter of the weight

**Results for review at the fixed coefficient.** In the [period construction](cyclic-prym-compact-periods.md) the factor $dt$ imposes a restriction when $t$ is also the marked position. In fact **no individual component** then contributes to the protected sector, even if we split the incidence. This follows from a rank-208 calculation in the pencil $u/w$.

We give a construction avoiding this restriction. On one moving point take arbitrarily many holomorphic weights defined over the point field itself. Their restrictions to a generic $u/w$ fiber are independent, and their outputs are independent modulo **all** compact adjoints over the algebraic closure of the shape field. The remaining issue is the trace back to the spatial base. These assertions before trace do not establish a certificate. The [protected problem](../../data/cyclic-triple-residual/instance.rec) is open.

This note and the [replay](cyclic_prym_transverse.cpp) were prepared with OpenAI Codex assistance.

## A condition on a supporting threefold

Use the [protected pair](cyclic-prym-single.md) $V$ in the primitive middle cohomology of the fixed fourfold $X$. Let $f:Y\to X$ be a map from a smooth projective complex threefold, or resolve a rational map. Put $b=u/w$ on $X$. Assume $b f$ is nonconstant and resolve this pencil on $Y$. For a general surface fiber $S_b$, possibly disconnected, we have
$$
 \boxed{\quad
   \ker\big(H^2(Y)\longrightarrow H^2(S_b)\big)
                \ \subset\ \ker(\pi_V f_*) .
 \quad}                                                                 \tag{1}
$$
Use rational cohomology and its complexification. Thus if the protected projection is nonzero, the fixed part of the family of surface cohomologies contains a copy of **all 372 dimensions** of $V(1)$ as a rational Hodge structure. In particular one needs at least 67 independent restrictions of holomorphic two-forms. Vertical images in $X$ cannot contribute by the [single-support result for hyperplanes](cyclic-prym-single.md#one-irreducible-component).

The geometric input for (1) is that in the smooth pencil of sextic threefolds $X_b$, the two nontrivial characters of the rotation of $T$ receive **no nonzero map of variations** from a weight-one geometric variation twisted by $(-1)$. Indeed in one character even the flat span of the four holomorphic three-forms is the whole 208-dimensional character. Use the polarization pairing with the opposite character. An incoming map has types $(2,1),(1,2)$, hence pairs to zero with holomorphic three-forms, and the pairing with their successive derivatives is still zero by flatness. Conjugation gives both signs. This works after finite base change since the span can be computed on an ordinary analytic disk.

Here are the details passing to fourfold cohomology. Resolve the pencil on $X$ by blowing up its smooth base $u=w=0$ and lift $f$ after further resolution. The smooth fibers are the original hyperplane sections since the center is Cartier on each. Shrink to a nonempty affine base open where both families are smooth and proper. A class in the left kernel restricts to zero on all these surface fibers by flatness. Thus on the open total space it lies in Leray step one. Step two is zero since the base is affine of dimension one. The Gysin map in this step is induced on base $H^1$ by the map
$$
                  R^1 g_{Y*}\mathbb Q(-1)\longrightarrow R^3 g_{X*}\mathbb Q
$$
for the two smooth families $g_Y,g_X$. This functoriality follows by using the graph over the base and fiber integration, or by relative duality. The rotation of $T$ acts over the base. Its nontrivial projection of the image vanishes by the preceding paragraph. Returning to $X$ leaves only the omitted hyperplanes and the base locus. Projection to $V$ also uses translates by the order-six group, still giving a finite union of hyperplanes.

For clarity, on $(3,1)$ these supports give zero projection by resolution, the weight sequence and the single-support result cited above. The image of the left kernel after projection is a rational Hodge structure, hence has only type $(2,2)$ after this vanishing and conjugation. The left kernel is polarizable, so its $(2,2)$ image after twist comes from rational $(1,1)$ classes, algebraic by the Lefschetz theorem. There is no algebraic class in $V$ by [irreducibility over every finite extension](cyclic-prym-global.md). One may spread cycles and specialize to algebraic points since the target is fixed. This proves (1).

Likewise a nonzero projected image of $H^2(Y)(-1)$ must fill $V$. Spread to a number field as in [the projected rank argument](cyclic-prym-single.md#the-projected-rank). After comparison, the two signs are inequivalent absolutely irreducible representations by the connected group calculation. Both must occur since the image is rational on the Betti side and the individual signs are interchanged by conjugation. The quotient statement in (1) now gives the fixed-part assertion by polarizability. All restrictions of global classes are fixed under monodromy.

## Computing the flat span

Set $u=bw$ and use coordinates $v,T,x,y,w$. The equation at $b=0$ and the change to the general fiber are
$$
 \begin{aligned}
   F_0&=v^6+T^6+x^6+y^6+w^6+k vT^3xy,\qquad k=5/7,\\
   F_b-F_0&=k\big[b w^2(yT^3+v y^3)+b^2 w^4xy+
                      b^3 w^3(T^3+vxy)\big]+b^6w^6 .
 \end{aligned}
$$
The central fiber is smooth by reduction at five. Use the character with $T$ exponent divisible by three in the numerator. By the Griffiths description and the regular gradient sequence its four Hodge dimensions in order are $4,115,88,1$. Indeed use exponents in $[0,4]^5$ of total degrees $1,7,13,19$ at Fermat. Character dimensions are constant along a smooth deformation in the invariant family.

For a monomial $X^m$ of total degree $6j+1$ use the symbol $[m]=j!\operatorname{Res}(X^m\Omega_4/F_0^{j+1})$ with the standard projective volume. The box symbols still give a basis at $F_0$. In fact put $\alpha=(1,3,1,1,0)$ and apply Griffiths reduction for $m_i\ge5$,
$$
    [m]=\tfrac{m_i-5}{6}[m-6e_i]
             -\tfrac{k\alpha_i}{6}[m+\alpha-6e_i] .                        \tag{2}
$$
Omit a term with zero coefficient. The first term lowers the pole. At the same pole follow the second term until it vanishes, reaches the box, or repeats. A cycle has length divisible by six by its first coordinate and multiplier of absolute value less than one. Hence one can always solve for the repeated symbol. This proves spanning, and the dimension gives independence.

Use the four initial holomorphic numerators $v,x,y,w$. For each, expand the simple pole at $b=0$. In flat coordinates its Taylor coefficient of order $n$ uses counts $a,b_1,c,d,e,f$ of the six displayed terms in order, with
$$
 a+b_1+2c+3d+3e+6f=n .
$$
Take the initial numerator times those monomials, with the symbol normalization just given. Its multiplier is
$$
       \frac{(-k)^{a+b_1+c+d+e}(-1)^f}{a!\,b_1!\,c!\,d!\,e!\,f!}.
$$
This follows either by differentiation in the complement or by the multinomial expansion since the factorial of the pole index is already included. These coefficients are the Gauss–Manin Taylor rows.

The replay treats the $w$ factor separately. For the other four variables only the six residues $m+i\alpha$ modulo six can occur. It stores six coefficients and uses a cyclic shift for the second term of (2). Through order 62 the stack has the following ranks, each computed at both primes 1009 and 1013.

| Last order | 0 | 30 | 60 | 61 | 62 |
| --- | --- | --- | --- | --- | --- |
| Rank | 4 | 123 | 206 | 207 | 208 |

All divisions in the calculation are by units at the prime used. At 1009 the replay also reverses the priority of the four variables and checks equality of every matrix entry. The last rank gives the full characteristic-zero span by a nonzero minor.

## Moving the parameter independently

On the slice $uw=1$ the marked coordinate $t=a=u^3$ satisfies $t^2=b^3$. In particular every holomorphic weight containing $dt$ restricts to zero on $S_b$. This applies even on a finite cover of the point field. It explains why splitting (7) of the [holomorphic weight construction](cyclic-prym-compact-periods.md#putting-the-weight-in-the-point-field) by itself cannot finish that construction.

Here is a variant for every $N\ge1$. Replace the parameter in that weight construction by a new variable $\xi$. Keep $Z,W,\xi$ independent on the threefold of periods, with
$$
     \lambda_1=\epsilon,\qquad \lambda_2=1,\qquad\lambda_3=\xi+1 .
$$
Use the first-sheet form $\alpha$ of (2) there and let $J(\xi)=\prod_{i=1}^N(\xi-c_i)$ for distinct generic constants $c_i$. Take the $N$ weights
$$
       \sigma_j=\xi^j\alpha\wedge
               \frac{P(\xi)\,d\xi}{\sqrt{P(\xi)^2J(\xi)^2+\delta D_0(\xi)}},
                       \qquad 0\le j<N.                                    \tag{3}
$$
Choose the degrees and zeros as in (5) there, with $D_0$ of high enough degree for the last multiplier as well. The same proof gives holomorphic extension. Use an algebraic horizontal column for $\alpha$ whose limit at $\epsilon=0$ has nonzero logarithmic residue on a branch of $Z=0$ at each of the $\xi=c_i$. These are finitely many open linear conditions. Each holds for some column by the interval integral near $p=0$ in that calculation. One may normalize the frame at an ordinary configuration as there and choose constant algebraic coefficients outside the finitely many proper hyperplanes.

Over $\mathbb C(Z+W,ZW,\xi)$ take one finite field carrying all the data and a primitive element $f$. We can arrange $df\wedge\alpha\wedge d\xi\ne0$ by adding a constant multiple of $Z+W$ or $ZW$ to $f$. Indeed their differentials span the two relative directions. This change preserves primitivity.

Use the actual spatial base $y,x,v$ of the [triangle equation](cyclic-prym-triangle.md#shape-variables), and write $\ell$ for any rational function of these spatial variables and the marking $t,W^{1/3}$ regular at the generic initial point. For instance take $\ell=vt$. Use an independent parameter $\eta$. Impose
$$
 \begin{aligned}
 \xi&=s-r+\eta\ell,\qquad &t&=\xi+\eta f,\\
 Z+W&=-r-kt,& ZW&=e+st+t^2+t^{-2}.
 \end{aligned}                                                            \tag{4}
$$
Take a branch through the initial marking at $\eta=0$. The two implicit equations for $\xi,t$ have invertible linearization in these variables at zero on the generically étale cover. The three period coordinates stay independent by specialization. On the moving point $(t,W^{1/3})$ we recover $\xi$ by the first equation and $f$ by the second, so all weights belong to its field. They pull back holomorphically.

In (4) one has $dt\wedge\sigma_0=\eta\,df\wedge\sigma_0\ne0$. Thus on the geometric generic surface over $t$ the restriction of $\sigma_0$ is nonzero and $\xi$ remains nonconstant. Consequently the restrictions in (3) are independent even over the algebraic closure of $\mathbb C(t)$. They remain so after finite extensions, including the change to the $b$ parameter. On a smooth projective model this gives independence in holomorphic cohomology as well.

The $N$ outputs $\Theta(t,W^{1/3})\wedge\sigma_j$ are independent over the constants modulo compact connection images over the algebraic closure of the shape field. To see this, assume a nonzero linear combination gives such an image. Descend a putative identity including its constants as in the [limit argument](cyclic-prym-compact-periods.md#limits-of-the-weight). Use Puiseux series successively at $\eta=0,\delta=0,\epsilon=0$. At each step divide the entire identity by the lowest power occurring among the $N$ scalar coefficients. The constant relation still has a nonzero coefficient vector and the compact connection is independent of the parameters. Choose the branch giving $d\xi/J(\xi)$ in the second step. At the limit $\xi=t=s-r$. Some $c_i$ is not a zero of the resulting polynomial of degree $<N$. The two residues at $Z=0$ and $t=c_i$ give a nonzero multiple of the marked derivative on
$$
     s=r+c_i,\qquad e=-s c_i-c_i^2-c_i^{-2},\qquad W=-r-kc_i.
$$
The [collision proof](cyclic-prym-compact-periods.md#the-remaining-curve-calculation) applies on every such generic line. Indeed smoothness at $r=2$ and at $r=-k c_i$, nonvanishing of $F_a$ at coalescence and full rank of the holomorphic derivative along the line are open conditions verified at $c_i=1$. This is a contradiction.

Taking $N=67$ therefore meets the restriction count and supplies 67 independent outputs before the final trace. It does not test whether the required Hodge structure is present, or whether the point trace has nonzero protected projection. The next construction problem is to choose the relation between $\xi$ and the spatial variables so that a **single component** gives such a projection. The principal-divisor cancellation is still a concern for the sum over components.

## Verification

~~~sh
d=research/cyclic-triple-residual
scratch=$(mktemp -d)
g++ -O3 -std=c++17 -Wall -Wextra "$d/cyclic_prym_transverse.cpp" -o "$scratch/replay"
"$scratch/replay"
~~~

The program checks the two Taylor ranks and the reversed reduction. The pencil, cohomology and moving-weight arguments are for review.
