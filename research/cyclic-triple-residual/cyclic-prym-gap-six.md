# A parity constraint at the first possible gap

**Result for review.** Take any two complementary triples of linear forms defining smooth plane sections of the [fixed sextic](../../data/cyclic-triple-residual/instance.rec). In the [two-curve test](cyclic-prym-two-curves.md) put $r=a+b-d$. Success requires $r\ge6$. If $r=6$, **both planes are stable under parity**
$$
                (u,v,T,x,y,w)\longmapsto (u,v,T,-x,-y,-w).
$$
The proof uses exact polynomial identities over $\mathbb Q$ and permits complex choices of the planes. Together with the [rotation test](cyclic-prym-rotation.md), this leaves at $r=6$ only the mixed parity splits, with dimensions $2+1$ and $1+2$ in the two parity spaces, where the pair is not stable under rotation of $T$. The note and [replay](cyclic_prym_gap_six.py) were prepared with OpenAI Codex assistance. No support is exhibited.

## A single surviving bidegree

Use point coordinates $(U,W)$ adapted to the split and write $I=(U)$, $J=(W)$. The only possible bidegrees in $S/(I^{a-2}+J^{b-2})$ have entries at most $a-3,b-3$. At $r=6$ this leaves exactly the bidegree $(a-3,b-3)$ in degree $d$.

Let $F_i$ be any block of bidegree $(i,6-i)$ in $F$. For **every** $C$ of degree $d-6$ one has
$$
               F_i C\in I^{a-2}+J^{b-2}+(F).
$$
Indeed replace $C$ by just its block $C'$ giving the surviving bidegree, taking zero for an absent block. Then $F_i C$ agrees with $FC'$ in the truncated ring. By the [pairing on the original powers](cyclic-prym-two-curves.md#the-obstruction-on-the-original-powers), all seven $F_i$ must therefore have zero protected projection in the Jacobian ring if the test succeeds.

Let $R$ be the linear involution of point coordinates acting by $+1,-1$ on the respective three-dimensional spaces, and let $Z$ denote the original coordinate column. It follows that all coefficients in $s$ of
$$
                            F(Z+sRZ)                                  \tag{1}
$$
have zero protected projection. Indeed this polynomial is the sum of the seven blocks multiplied by $(1+s)^i(1-s)^{6-i}$. The converse follows too by independence, though only necessity is used here.

## Eliminating the off-diagonal blocks

Write $R_{ij}$ with the row first, so the entry $R_{Tx}$ is the coefficient of $x$ in the transformed $T$. Use $R^2=1$, $\operatorname{tr} R=0$ and the vanishing in (1) at orders **two and three**. The following describes a replay by rational row operations and zero tests.

1. Expand the order-two and order-three coefficients of $7F(Z+sRZ)$. Keep exactly the monomials of weights $(0,0,1)$ or $(1,0,1)$ in the [polynomial convention](cyclic-prym-adjoint.md#3-saturation-and-the-jacobian-ring). In particular $x,y,w$ have **odd total exponent**, accounting for the volume character. Reduce modulo the linear multiples $Z_j\partial_i(7F)$. Each has a distinct term $42 Z_i^5 Z_j$ and all remaining terms have every exponent at most four, so reduction is direct. Equate the resulting 67 coefficients in each order to zero.
2. Use the 36 entries of $R$ and a last variable specialized to one. In degree two include the involution equations and all products of the trace with one variable. In degree three include products of these quadratic equations, including the projected quadrics, with a variable, keeping those products of protected weight. For these weights use $\operatorname{wt}(R_{ij})=\operatorname{wt}(Z_j)-\operatorname{wt}(Z_i)$. Add the projected cubics. The two row spaces on the respective monomials have ranks **119, 739**.
3. Reduce these matrices by rational row operations. Whenever some variables are forced to zero, remove the affected monomials and reduce again. In a one-term equation, if all factors except powers of one entry are nonzero, that entry vanishes. If all factors are nonzero we have a contradiction. In a two-term equation, a known nonzero term forces every factor of the other term to be nonzero. To prove a further entry zero, temporarily assume it nonzero and check for contradiction using the same rules.

Here are the entries forced to vanish in order, suppressing $R$.
$$
\begin{array}{c|l}
 \text{direct}&vy,\ yv\\
 \text{by contradiction}&ux,\ Tx,\ xT,\ yu\\
 \text{direct}&uy,\ Ty,\ xu\\
 \text{by contradiction}&uw,\ Tw,\ yT,\ wu,\ wT\\
 \text{by contradiction}&vx,\ xv
\end{array}
$$
Thus all entries connecting opposite parity spaces vanish except possibly $R_{vw},R_{wv}$. If either is nonzero the same two-term rules force both nonzero and the one-term rules force every entry between $\langle v,w\rangle$ and its coordinate complement to vanish in both directions.

## The last block

In this exceptional case the block in the order $(v,w)$ is
$$
                 \begin{pmatrix}p&b\\ c&-p\end{pmatrix},\qquad
                        bc\ne0,\quad p^2+bc=1
$$
by the involution equations. The protected monomial $v^3w^3$ occurs in none of the degree-six Jacobian generators. In (1) its coefficient is
$$
                  20s^3\big((1+sp)^3 b^3+(1-sp)^3 c^3\big).
$$
The orders three and four force $b^3+c^3=p(b^3-c^3)=0$. Hence $p=0$, $bc=1$ and $b^6=-1$.

The eigenvectors $(v,w)=(b,1),(b,-1)$ with other entries zero lie on $X$. The gradient of $F$ there vanishes on the coordinate complement of $\langle v,w\rangle$ and annihilates the corresponding eigenvector by Euler. Each three-dimensional eigenspace is the direct sum of this eigenline with a two-dimensional space in the complement. Both plane sections are therefore singular, contrary to hypothesis. This proves the parity constraint.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_gap_six.py
~~~

Use Python 3.10 or later with the dependencies of the existing polynomial reader, including NumPy, SymPy and PyYAML. The replay uses exact rational arithmetic. It prints both ranks, the five groups of zero entries and the forced zeros in the last block case.
