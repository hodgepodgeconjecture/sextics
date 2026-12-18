# Logarithmic interpolation at the twelve branch points

**Equivalent test for review.** This gives an explicit primitive formula for the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term). It takes finitely many moving points. The exact residues needed to replace all proper derivatives can be put over a single decic, including the constant elliptic direction. A [smaller projected construction](cyclic-prym-wave-cubic.md) uses three moving points. The protected problem is open. Prepared with OpenAI Codex assistance.

## The test

Write $A,B,C$ for $\alpha,\beta,\gamma$ in the [wave normalization](cyclic-prym-wave.md#normalization), $K=\overline{\mathbb C(A,B,C)}$, $\Omega=dA\wedge dB\wedge dC$. Use **the coefficient** $M$ in (2) there. Recall
$$
 I=A^2+3Bv,\qquad J=2A^3+9ABv+27(v^6+Cv^2+1),\qquad
 Y^6=p=(4I^3-J^2)/27,\qquad \phi=dv/Y.
$$
All forms are over the constants. For a vector field $b$ on $K$ write $b\log f=b(f)/f$.

Choose finitely many nonconstant $t\in K$ with $p(t)\ne0$, sixth roots $Y_t$ of $p(t)$, and vector fields $b_t$ with $\operatorname{div}_\Omega b_t=0$. Put
$$
 R_t=Y_t b_t,\qquad \sigma_t=\iota_{b_t}\Omega,\qquad
 \lambda_t=R_t\log p(t),\qquad D_t=R_t(t).
$$
Thus $\sigma_t$ is closed, or equivalently $6\operatorname{div}R_t=\lambda_t$. The derivative in $\lambda_t$ includes the motion of the mark.

The protected test is exactly solvability, with $a,c\in K$, of the twelve equations
$$
 \boxed{\displaystyle
       \sum_t R_t\log(\alpha-t)=u(\alpha),\qquad
       u(v)=a-Mv+cv^2,\qquad p(\alpha)=0.}                              \tag{1}
$$
Here $\alpha$ denotes a root, so its derivative includes its own motion as well. Equivalently one can do the interpolation in $K[v]/(p)$, using $R_t(\alpha)=-(R_t p)(\alpha)/p'(\alpha)$ where $R_t p$ acts only on coefficients.

For sufficiency, set
$$
 r_t=\frac{\lambda_t p-R_t p-D_t p'}{6(v-t)}.
$$
These are polynomials of degree at most eleven, and $6r_t(\alpha)/p'(\alpha)=R_t\log(\alpha-t)$. Thus (1) implies
$$
                   Mp-\sum_t r_t=u'p-u p'/6.                           \tag{2}
$$
Indeed both sides have degree at most twelve, and they agree in degree twelve since $p_{11}=0$. Their difference vanishes on all twelve distinct roots. A **field primitive** of $M\Omega\wedge\phi$ is
$$
             \sum_t \sigma_t\wedge\frac{Y_t}{Y}\,d\log(v-t)
                             -\frac{u(v)}Y\Omega.                      \tag{3}
$$
Use the absolute differential. The terms $-dt$ in $d(v-t)$ give precisely the velocity corrections in $r_t$.

## Including all proper derivatives

Here are details for necessity. Use the relative de Rham group of the function field in the character of $\phi$. Write $L$ for its ten-dimensional proper subspace, with the elliptic line **included**. For a marked sheet put $\nu_t=Y_t\phi/(v-t)$ and $\Theta(t)=\nabla[\nu_t]$. At infinity use $-Y_\infty v\phi$ with $Y_\infty^6=-27$. The connection derivatives have zero residues, hence $\Theta(t)$ takes values in $L$. They satisfy $\nabla\Theta(t)=0$. We use the [wedge construction](cyclic-prym-wave-wedge.md#the-moving-differential) without the projection.

For the ten roots of
$$
                         h(t)=t^{10}+At^3+Bt^2+C
$$
the map
$$
       (\Omega_K^1)^{10}\longrightarrow\Omega_K^2\otimes L,\qquad
                     (\xi_t)\mapsto\sum_{h(t)=0}\Theta(t)\wedge\xi_t   \tag{4}
$$
is an isomorphism. Ten is minimal for this surjectivity by dimension. The polynomial is irreducible over $\mathbb C(A,B,C)$ by linearity in $C$ and primitivity. The points are distinct, moving and unbranched.

For the determinant use increasing coefficients of $v$ through degree twelve as numerators of $\phi/p$. These give proper forms. At a branch the character rules out residues, and at infinity they are regular. Exact forms here have precisely the three independent numerators
$$
                 6(v^j)'p-v^jp',\qquad j=0,1,2,
$$
up to linear combination. Indeed an eigenprimitive has the form $g(v)/Y$. It can have at most simple poles on the curve at ramification points and none elsewhere. Thus $g$ is a polynomial of degree at most two. This also proves the numerator quotient realizes $L$.

Remove $Y_t/6$ from $\Theta(t)$ and take for each $i=A,B,C$ the numerator
$$
     \frac{p(v)(p_i(t)+p'(t)t_i)/p(t)-p_i(v)-p'(v)t_i}{v-t},
           \qquad t_i=-h_i(t)/h'(t).
$$
Work in the decic algebra. Taking the ten coefficients in $t$ in place of evaluation at the ten roots is an invertible change by the Vandermonde matrix. For each coefficient from zero through nine let $x,y,z$ be the three resulting length-thirteen rows. Use three blocks for $dB\wedge dC,dC\wedge dA,dA\wedge dB$. First take each exact row above in turn, inserting it in each block separately. Then for each coefficient take the three rows
$$
                     (0,z,-y),\qquad(-z,0,x),\qquad(y,-x,0).
$$
At $(A,B,C)=(1,2,3)$ the rational determinant of order 39 reduces to $51,301$ modulo $1009,1013$ respectively. All inverses exist there in characteristic zero. See [the exact replay](cyclic_prym_wave_interpolation.py). This proves (4).

By the product rule, applying $\nabla$ to (4) gives $-\sum\Theta(t)\wedge d\xi_t$. Hence **every** proper connection derivative can be realized by exact two-forms on those ten positions.

## Reducing arbitrary poles

Field exactness expresses $M\Omega\otimes[\phi]$ as a connection derivative in the group allowing arbitrary poles. This follows by taking the relative derivative first in an absolute divergence, as in the [wave argument](cyclic-prym-wave.md#the-moving-term). Split off the residues of the input two-form using the classes $[\nu_t]$. Each orbit contributes a closed base two-form since residues commute with connection and the output is proper. Branch points contribute none.

Stationary marks may be eliminated before (4). At a constant finite $t$, use $g=(Y-Y_t)/(v-t)$. This has simple poles on the other five sheets over $t$ and simple poles on all six at infinity. At a chosen infinity sheet use $g=Y-\kappa v^2$, $\kappa^6=-27$ the leading coefficient there. This has double poles at the other five infinity sheets only. Project the absolute closed differential $d\log(g-e A^9)$ to the character of $\phi$, with a general nonzero constant $e$. In each case its relative residues on the chosen orbit are a nonzero multiple of those of $\nu_t$, since the sum over all six sheets projects to zero. There are no other stationary residues. Indeed at every other constant finite position the finite values of $g$ have growth at most $O(A^6)$ above $A=\infty$ with $B,C$ fixed generically, by the explicit polynomial $p$. At the removable position use $p'(t)/(6Y_t^5)$ in the finite case, and at the removable infinity sheet the value is zero. One may exclude the finitely many $e$ giving a zero over a root of $p$.

The relative class of this closed differential is horizontal. Subtracting the appropriate multiple tensored with the closed residue two-form thus changes no output. After this operation and (4) only moving terms remain. By the moving formula their output is $\Omega\otimes[\sum_t r_t\phi/p]$. The three exact rows then give (2) for some quadratic $u$, whose linear coefficient must be $-M$ by degree twelve. This proves necessity, including all the third-order adjoint images. Only the proper part used a bound of ten positions.
