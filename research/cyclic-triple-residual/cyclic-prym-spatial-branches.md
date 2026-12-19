# Two normal speeds absorb the cubic term

**Construction for review.** On the [exact fourfold](../../data/cyclic-triple-residual/instance.rec) the thirteen infinitesimal trace directions from the [spatial determinant curve](cyclic-prym-spatial-determinant.md) lift through **order three** after changing the matrix. We use just one additional product, a quartic times a quadric. The two normal speeds have the same cube but different ordinary traces. Opposite parity gives their difference in the complete alternating calculation. In particular the pairing with $u^3x^3$ survives.

The part of the construction matching the spatial square works algebraically to all orders. The first remaining error is a commutator. For these prescribed jets its order-four coefficient cannot be canceled even by an unrestricted matrix correction. This separates two problems in continuing the relation. The calculation gives no actual parameter surface and the [protected certificate](cyclic-prym-wave.md#the-moving-term) remains open. This note and the [replay](cyclic_prym_spatial_branches.py) were prepared with OpenAI Codex assistance.

## A simultaneous interpolation

Use the spatial notation and the algebraic curve of [presentations](cyclic-prym-spatial-determinant.md#the-family-on-the-threefold). In particular
$$
       F=M+T^3(T^3+L),\qquad L=k(u^3+vxy+uwy),\qquad k=5/7 .
$$
Work near the point lifting the seed at 13, over $\mathbb C$, allowing étale localization. Write $p$ for the eleven entries in the presentation and $P(p)=\det N+h i=M$. Write $D=D(p)$ for the odd matrix with square $M I$, formed from $(N,\operatorname{adj} N)$ and $(h,i)$. For a variation $X$ denote the derivative of the scalar polynomial by $J X$ and that of the matrix by $D_X$. A variation of relative weight $\chi$ and degree change $r$ uses the weight and degree of each slot plus $\chi$ and $r$. Thus $JX$ has degree $6+r$ and weight $\chi$. Differentiation gives
$$
                         D D_X+D_X D=(JX)I.
$$

The following equations hold simultaneously along an open of the curve:
$$
 \boxed{\qquad J U=v a,\qquad J V+uw\, a=k v^3 uwy .\qquad}             \tag{1}
$$
Here $a\in S_{4,(3,2)}$, $U$ has relative weight $(3,2)$ and degree change $-1$, and $V$ has relative weight $(0,2)$ and degree change zero. These equations use, respectively, the vanishing and nonvanishing of the same quartic in two multiplication tests. We need $v a$ zero modulo the presentation ideal but $uw\,a$ equal there to the **nonzero** obstruction for the scalar normal shift.

To prove (1), use the four coefficients of $a$, five of $U$ and ten of $V$ in that order. The first eight rows are $va-JU$ and the remaining twelve are $uw\,a+JV$. The first block has a zero row at $x^2w^3$. Indeed $h,i$ have zero $w^3$ coefficients along the curve. The determinant is a polynomial in $u,v,w,xy$, and matching $x^3w^3,y^3w^3$ gives an invertible two-by-two system since the $x^3,y^3$ parts of $h,i$ are independent at reduction. In $JU$ only the three $a_j$ slots of $N$ varied by multiples of $y$, and $h,i$ varied by multiples of $x^2$, can enter. These give the asserted zero row.

Using the orders from the spatial replay, deletion of that row leaves determinant **7** modulo 13. In particular we can solve algebraically in characteristic zero. In the reduction,
$$
                     a=12u^3y+10ux^2w+v^3y+2vxy^2.
$$
Take also $J V_0=k v^3(u^3+vxy)$ with a weight-zero variation, by the original 17-column minor. This handles all of $L$.

## The two matrices in the spatial variables

Use a parameter $\tau$ and put
$$
 H(\tau)=
   \begin{pmatrix}
    D(p+\tau X(\tau))&a(\tau)I\\
    \tau uw I&-D(p+\tau X(\tau))
   \end{pmatrix},\qquad a(0)=a,\quad X(0)=V+V_0.
$$
Choose the functions so that
$$
             H^2=(M+\tau v^3 L+\tau^2 v^6)I .                         \tag{2}
$$
Indeed, subtract $M$ in this equation and divide by $\tau$. The scalar system at $\tau=0$ is exactly the second equation of (1) with the weight-zero correction. Its differential on $X,a(\tau)$ is $J$ together with multiplication by $uw$ on quartics of first weight three. We allow all three second weights. In each of the two nontrivial second weights the combined rank is twelve modulo 13. Together with the 17-row block this gives all 41 rows. Choose a maximal minor and keep the other unknowns at their values at $\tau=0$. The implicit function theorem for this polynomial system gives algebraic solutions on an étale neighborhood. This works with the curve parameter still free.

Let $\omega$ be a primitive cube root of unity and set
$$
            \Phi=\begin{pmatrix}
               v I &(1-\omega)D_U\\
                 0&\omega v I
            \end{pmatrix}.
$$
Then
$$
              \Phi^3=v^3 I,\qquad [H(0),\Phi]=0.                    \tag{3}
$$
The first equality uses $1+\omega+\omega^2=0$. The upper right block of the commutator is $(1-\omega)(D D_U+D_U D-v a I)$, zero by (1). Use the original grading and its reversal on the two copies, so $H$ is odd and $\Phi$ even. Add one to all degree offsets on the second copy relative to the first. With the convention of polynomial degree equal to total degree plus column offset minus row offset, $H$ has total degree three and $\Phi$ total degree one.

## Returning to the fourfold

Take $\tau=t^3$. Define
$$
 \begin{aligned}
 A&=T I-t\Phi,\qquad
 B=(T^2 I+tT\Phi+t^2\Phi^2)(T^3+L+t^3 v^3),\\
 \mathcal D&=\begin{pmatrix}H(t^3)&A\\B&-H(t^3)\end{pmatrix}.
 \end{aligned}
$$
Use the grading and its reversal once again, now subtracting two from the offsets in the second copy. Thus $\mathcal D$ is odd of total degree three. The diagonal equations are exact:
$$
        AB=BA=(T^3-t^3v^3)(T^3+L+t^3v^3)I,\qquad
                          H^2+AB=F I.
$$
The other two equations are commutators $[H,A]$ and $[B,H]$. By (3) both are zero modulo $t^4$. This gives the desired factorization through order three, varying along the actual curve.

For the trace at $t=0$ take all six ambient derivatives and the two derivatives in the curve parameter and $t$. Order the blocks by the two copies used in $H$. The matrix and all these derivatives are block upper triangular in this ordering. On the diagonal, one has exactly the [scalar calculation](cyclic-prym-spatial-determinant.md#the-normal-trace-on-the-fourfold) on $D$ with speed $v$ and on $-D$ with speed $\omega v$. On the latter, changing the sign of $D$ has no effect since it takes six derivatives in the product, while the grading reversal changes the sign of the supertrace. Thus with the same normalization the complete answer is
$$
                     (1-\omega)\,v T(2T^3+L) P_C ,                   \tag{4}
$$
where $P_C$ is the degree-13 polynomial one-form of the spatial determinant curve. The [rank calculation](cyclic-prym-spatial-determinant.md#the-rank-calculation-and-algebraic-image) therefore gives all thirteen directions, with a nonzero pairing at the center on $u^3x^3$. The two-speed calculation uses the full matrix trace before taking the Jacobian quotient.

### The next compatibility

Fix the jet just constructed through order three. Even allowing arbitrary new polynomial entries at order four, the jet does not extend. To see this, set $T=0$ **after** forming the coefficient of $t^4$ in the error. In the upper right block of $\mathcal D^2$ that coefficient is $-[H'(0),\Phi]$, the derivative here being in $\tau$. Inside this block take the lower left block for the two copies in $H$. The result is
$$
                          -(1-\omega) v u w I .                      \tag{5}
$$
At $T=t=0$ the two off-diagonal blocks $A,B$ vanish. Consequently the corresponding block of an order-four correction to the square has the form $-D Z-Z D$ for some matrix $Z$, since $H(0)$ is upper triangular with diagonal $D,-D$.

It remains to check that $v u w I$ cannot occur this way. Reduce modulo $h,i$ so the cubic pair splits into two blocks with opposite matrix signs. On the first of these, projecting to the upper diagonal block would give
$$
                   N C+C'\operatorname{adj}N=v u w I\pmod{h,i}.
$$
Take degree three. The adjugate disappears and $C$ can be taken linear. In the first diagonal entry project to weight $(3,0)$. Only the $b_1$ slot of $N$ times a multiple of $w$ can enter, since there is no linear monomial of weight $(3,0)$ or $(5,0)$. The $w^2$ coefficient of $b_1$ is nonzero. No linear combination of $h,i$ can help, by their independent $x^3,y^3$ coefficients. Comparing $w^3$ and $uvw$ gives the contradiction.

This test requires the specified lower orders. It allows changing the fourth coefficient even outside the block pattern. In searching for a surface, one can now ask for a different initial extension or normal action which retains (4) and absorbs the return map (5). Solving only (2), even exactly with both parameters, misses that compatibility.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_determinant.py
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_branches.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. The second script imports the first. It checks the polynomial linear systems and ranks modulo 13 and prints the minor and quartic coefficients. As additional checks of signs and block conventions it evaluates the matrix identities at 32 points with seed 149 and $\omega=3$ modulo 13. The proof of those identities uses the polynomial equations above and does not rely on point sampling.
