# Three moving poles with the prescribed wave coefficient

**Construction for review.** On the original [wave curve](cyclic-prym-wave.md#normalization), three moving poles suffice for a local analytic solution after elliptic projection. This includes the actual coefficient $M$. The system below is solved for all six evolution derivatives. An **algebraic** solution on the indicated open set would imply the protected certificate. Local analytic solvability alone gives no such implication. Prepared with OpenAI Codex assistance.

Use $A,B,C,K,p,I,J,\phi,M,\Omega$ as in [logarithmic interpolation](cyclic-prym-wave-interpolation.md). Put $H=I(2IJ'-3I'J)$, with prime denoting $\partial_v$. Keep the six unknown functions in
$$
           h=v^3+l v^2+n v+m,\qquad U_C=c_0+c_1v+c_2v^2 .
$$
Assume the roots of $h$ are distinct and $h$ is coprime to $v p U_C$. Work where
$$
               ABC\Delta\ne0,\qquad \Delta=(4A^2+9Bl)m+6BC.
$$

## Pointwise solution

Choose two more polynomials $U_A,U_B$ of degree at most two, $V=\sum_{j=0}^5 d_jv^j$ and a scalar $\chi$. Write
$$
 \mathscr D=U_A\partial_A+U_B\partial_B+U_C\partial_C+V\partial_v,\quad
 P=12(V-d_0)/v-8C d_5,\qquad Z=-27\chi(v^2+lv+n).
$$
Solve the **linear** identities
$$
 \begin{aligned}
 \mathscr D I &= PI/3+(9/2)\chi hJ'+ZJ,\\
 \mathscr D J &= PJ/2+(81/2)\chi hII'+6ZI^2,\\
 l d_5-d_4&=M.
 \end{aligned}                                                         \tag{1}
$$
The first two differences have degree at most five. Use coefficients in increasing order of $v$ for each left side minus right side and then the last row. The columns from $U_A,U_B,V$ in increasing order and finally $\chi$ give determinant
$$
                      -1464114717117504\,A B^2 C\Delta.
$$
The degree five and four rows of the first identity imply
$$
       d_5=-81m\chi/B,\qquad d_4=18(2A^2m+3BC)\chi/B^2,\qquad
       \boxed{\chi=-MB^2/(9\Delta)} .                                  \tag{2}
$$
The last formula uses the last row of (1). Thus the elliptic contribution will generally be essential.

Here is the reason for the linear system. By $27p=4I^3-J^2$, (1) implies
$$
                         \mathscr D p=Pp+\chi hH.                        \tag{3}
$$
Conversely, in (3) a polynomial multiplier of $p$ is forced to be $P$ by long division. Use $p=-27v^{12}-54Cv^8+O(v^7)$ and $\deg hH\le10$. Then $I,J$ are coprime, so after subtracting the displayed scaling and $\chi h$ terms in (1) the two remainders must be $ZJ,6ZI^2$. In the first one $\mathscr D I-PI/3$ has degree at most five, and the quotient of $hJ'$ by $J$ is $6(v^2+lv+n)$. This gives exactly the displayed $Z$.

## Evolution

First use the unique representative of degree at most two for
$$
       \partial_C h=-(U_A\partial_A h+U_B\partial_B h+Vh')/U_C
                                                     \pmod h.           \tag{4}
$$
Then $\mathscr D h/h$ is polynomial and we impose
$$
 \partial_C U_C=-\partial_A U_A-\partial_B U_B-V'
                         +\mathscr D h/h+P/6+Mh.                        \tag{5}
$$
This has degree at most two. Indeed the degree four and three terms of $\mathscr D h/h$ are $3d_5 v^4+(3d_4-ld_5)v^3$ and one uses the last row of (1). All derivatives on the right are determined by $A,B$ derivatives and (4), since $U_A,U_B,V,\chi$ are already solved algebraically.

For the vector field $F=\mathscr D/h$ these equations give the rational divergence identity
$$
          \operatorname{div} F-F\log p/6=M-\chi H/(6p),                  \tag{6}
$$
using volume $\Omega\wedge dv$. Thus the right side times $\Omega\wedge\phi$ has primitive $\iota_F(\Omega\wedge\phi)$, lifting derivations to $Y^6=p$. The remaining term is removed by the elliptic projector of the [wave test](cyclic-prym-wave.md#the-moving-term). In detail $H\phi/(81p)$ comes from $U\,dU/W$ on the constant curve $(U,W)=(I/Y^2,J/Y^3)$ and the trace of $\phi$ there vanishes. On top forms one can apply identity minus normalized pullback of trace to the primitive itself, since trace commutes with the absolute differential and wedging with $\Omega$ gives the relative trace on the last factor. This does not require a base primitive for $\chi\Omega$.

### The individual moving terms

At the three roots $t$ of $h$ put
$$
        R_t=\frac{(U_A,U_B,U_C)(t)}{h'(t)},\quad
        b_t=R_t/Y_t,\quad \sigma_t=\iota_{b_t}\Omega .
$$
Equation (4) gives $R_t(t)=V(t)/h'(t)$. Equation (3) gives $R_t\log p(t)=P(t)/h'(t)$. The simple residues of (6) give $6\operatorname{div}R_t=P(t)/h'(t)$, so each $\sigma_t$ is closed. Indeed $F$ is the sum of $(R_t+R_t(t)\partial_v)/(v-t)$ and $u\partial_v$ for $u=\operatorname{quo}(V,h)$, so the double poles of its divergence cancel. Its contribution from the three poles is exactly
$$
       \sum_t r_t\phi/p=M\phi-d_v(u/Y)-\chi H\phi/(6p).                  \tag{7}
$$
Here $r_t$ is the [moving numerator](cyclic-prym-wave-interpolation.md#the-test). Conversely a match of this type modulo relative exact forms gives a quadratic $u$ with linear coefficient $-M$ by the exact rows in that note. Multiplying the corresponding $F$ by $h$ recovers the polynomial degrees above. Multiplying (6) by $6hp$ gives (3) with a polynomial multiplier of $p$, since tangency makes $h\operatorname{div}F$ polynomial. Thus (1), (4), (5) describe this three-position projected match on the stated open set. The unrestricted test can require additional positions.

For a further constraint write $\eta_t$ for the pullback of $dU/W$ by the moving sheet. Along $(R_t,R_t(t))$ the terms $PI/3$ in (1) account for differentiating $Y_t^2$. This gives
$$
 \frac{\eta_t\wedge\sigma_t}{\Omega}=\frac{Z(t)}{h'(t)}
                                  =\frac{27\chi m}{t h'(t)}.
$$
The three sums with weights $1,t,t^2$ are $-27\chi,0,0$ by partial fractions.

## Actual local motions

On any unramified analytic branch of $M$ at a general base point impose, on its initial $C$ slice,
$$
                       h=(v-1)(v-2)(v-3),\qquad U_C=M v^2.
$$
The hypotheses are open, and (4), (5) give a first-order analytic Cauchy system solved for all six normal derivatives. Cauchy–Kowalevskaya gives a local analytic solution. All positions move. To check this, at initial shape $(1,2,3)$ evaluate the homogeneous pointwise calculation divided by $M$, using normalized input one. Then $\chi/M=-1/1485$ and the initial speeds $\partial_C t=V(t)/U_C(t)$ are
$$
                      -31/180,\qquad-493/495,\qquad-7867/1980 .
$$
This is a test of nonvanishing on the shape space, independent of any choice or regularity of the actual branch of $M$ at that particular sample. The [replay](cyclic_prym_wave_cubic.py) verifies the symbolic determinant and polynomial identities, and checks the three residues and (7) in a first jet with constant input one.

The open problem in this construction is algebraicity of *some* choice of motion with the desired source. The displayed initial data serve only to exhibit analytic solutions. Neither convergence nor the three pointwise moment identities settle algebraicity.
