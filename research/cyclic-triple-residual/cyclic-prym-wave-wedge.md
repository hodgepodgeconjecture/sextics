# Explicit moving points generate every adjoint term

**Theorem for review.** In [wave equation (8)](cyclic-prym-wave.md#the-moving-term) use the nine positions
$$
                t_i=i+\alpha+(i+1)\beta+(i+1)^2\gamma,
                      \qquad 0\le i<9 .
$$
Their moving terms with **exact** residue two-forms give exactly the image of the wave operator and all seven third-order adjoints together. In fact one can match the full nine-component differential *before* taking adjoints. The analogous statement holds with seven positions for the [second quartic pencil](cyclic-prym-wave-seven.md).

This gives an explicit way to absorb all connection corrections into moving poles. We give a first-order test over the coefficient field, with two columns of unknowns for the nine positions and any additional closed residues. Exact residues alone cannot supply the original compact target, by [the compact image calculation](cyclic-prym-wave-targets.md). I have no construction of the needed non-exact contribution. The [replay](cyclic_prym_wave_wedge.py) checks both invertible matrices. Prepared with OpenAI Codex assistance.

## The moving differential

Use $(a,b,c)$ for the three shape coordinates in either system, so they denote $(\alpha,\beta,\gamma)$ in the first. Write $r=9,7$ respectively. Take $K=\overline{\mathbb C(a,b,c)}$, $\Omega=da\wedge db\wedge dc$ and let $\Omega^j$ denote the $j$-forms of this field over the constants. On the corresponding curve $Y^6=p(v)$ let $T$ be the rank-$r$ kernel after removing the constant elliptic directions in character $\zeta^{-1}$. Use the flat connection $\nabla$ on $T$. In both systems $[\phi]=[dv/Y]$ and the indicated derivatives through order two form a basis.

For any allowed moving point $t$ define
$$
             \nu_t=\frac{Y_t}{v-t}\phi,\qquad
             \Theta(t)=\pi\nabla[\nu_t]\ \in\ \Omega^1\otimes T ,
$$
where $Y_t^6=p(t)$ and $\pi$ removes the elliptic directions. Use the previous infinity convention when needed. The individual connection derivatives of the relative class have zero residues, since the residues of $\nu_t$ are constant on the marked sheets. They are therefore proper classes. Flatness and horizontality of $\pi$ give $\nabla\Theta(t)=0$. These statements concern derivatives in the group of relative differentials modulo exact differentials, with arbitrary poles allowed before differentiation. The proper group injects into this group on a curve.

Identify a triple $h$ with the two-form $\sigma=\iota_h\Omega$. For closed $\sigma$, the uncontracted moving term is
$$
                    \Theta(t)\wedge\sigma\in\Omega^3\otimes T .
$$
This follows by the [moving formula](cyclic-prym-wave.md#the-moving-term), since $\sum_j\partial_j h_j=0$. For each individual coordinate $j=a,b,c$ the $j$ component of $\Theta(t)/Y_t$ is the projection of the proper class of
$$
       \frac{1}{6(v-t)}
        \left(\frac{p_j(t)+p'(t)t_j}{p(t)}p(v)-p_j(v)-p'(v)t_j\right)
        \frac{\phi}{p(v)} .                                           \tag{1}
$$
Here $t_j=\partial_j t$, $p_j$ differentiates coefficients and $p'$ differentiates $v$. To get (1) one cancels the double pole with a relative exact form. In the scalar notation of the earlier tests, express a top form as $\Omega\otimes\sum_s h_s[\partial^s\phi]$ and take $\sum_s(-1)^{|s|}\partial^s h_s$. For the moving term this is precisely $\mathcal R(t,h)$ or $\mathcal R_7(t,h)$.

## A square matrix

Use $t_i=i+a+(i+1)b+(i+1)^2 c$ for $0\le i<r$. The map
$$
       \mathcal D:(\Omega^1)^r\longrightarrow\Omega^2\otimes T,\qquad
             (\xi_i)\longmapsto\sum_i\Theta(t_i)\wedge\xi_i              \tag{2}
$$
is an isomorphism over $K$. This number of positions is minimal for surjectivity of (2) by dimension.

Here is a determinant proof. Remove the factor $Y_{t_i}$ from each marked column, using (1). Write $A,B,C$ for the three $r$ by $r$ matrices with these columns for $j=a,b,c$, respectively. Group the input one-forms first by coordinate and then by mark. The output groups are the basis coordinates of $T$ for each of $db\wedge dc,dc\wedge da,da\wedge db$. The scaled matrix is
$$
            \begin{pmatrix}
                0&-C&B\\
                C&0&-A\\
                -B&A&0
            \end{pmatrix}.
$$
When $A$ is invertible put $U=A^{-1}B$, $V=A^{-1}C$. Its determinant is $(\det A)^3\det(UV-VU)$ by block elimination. Reduce (1) by the order-two matrix in the [first](cyclic-prym-wave.md#the-ten-relative-classes) or [second](cyclic-prym-wave-seven.md#operators-elliptic-projection-and-moving-points) calculation. Use *unscaled* derivatives in the order listed there. For the second system use the same choices of the three elliptic maps as in its replay. The points are unbranched and the following values hold modulo $1009$.

| $r$ | $(a,b,c)$ | $\det A$ | $\det B$ | $\det C$ | $\det(UV-VU)$ | block determinant |
|---|---|---:|---:|---:|---:|---:|
| 9 | $(1,2,3)$ | 705 | 625 | 119 | 477 | 406 |
| 7 | $(8,5,3)$ | 365 | 880 | 350 | 151 | 66 |

All divisions are at units. In the second calculation the two finite sections are simple algebraic choices at this point, as checked in the earlier replay. Thus the determinants are nonzero in characteristic zero. Restoring the $Y_{t_i}$ factors preserves invertibility.

## Replacing connection derivatives by moving terms

For every collection of one-forms the product rule gives
$$
            \nabla\mathcal D((\xi_i))
                     =-\sum_i\Theta(t_i)\wedge d\xi_i .                \tag{3}
$$
By (2) this proves the equality of spaces
$$
 \boxed{\displaystyle
    \nabla(\Omega^2\otimes T)
          =\left\{\sum_{i=0}^{r-1}\Theta(t_i)\wedge d\xi_i:
                                            \xi_i\in\Omega^1\right\}.}  \tag{4}
$$
In particular for an explicit primitive in the proper connection, negate its image by the inverse of (2) and differentiate the resulting one-forms. This produces the required exact residues.

The scalar of the left side of (4) runs over exactly the sum $\mathcal I_r$ of the formal adjoint images in the corresponding wave test. Indeed its image is contained there by the [connection quotient proof](cyclic-prym-wave.md#operators-from-the-curve), also valid with the [six relations in the smaller system](cyclic-prym-wave-seven.md#operators-elliptic-projection-and-moving-points). Conversely if $g\in\mathcal I_r$, then $g\Omega\otimes[\phi]$ is in the left side and has scalar $g$. The connection primitive can also be computed from an expression in adjoints by integrating each operator by parts on $[\phi]$ and using its annihilation relation. Taking scalars in (4) therefore proves the assertion for the full adjoint images, as an equality before quotienting.

The extra non-exact terms in the two wave tests may be retained unchanged. For example let $\mathfrak m=M\Omega\otimes[\phi]$ for the first test, or use (3) of [the second test](cyclic-prym-wave-seven.md#the-smaller-system) directly. The certificate is equivalent to the literal equality
$$
                \mathfrak m=\sum_j\Theta(u_j)\wedge\sigma_j            \tag{5}
$$
with finitely many allowed positions and **closed** algebraic two-forms, with no connection or adjoint terms. In fact any previous solution leaves a connection derivative after subtracting the moving terms, so (4) supplies all the remaining terms with the indicated fixed list of positions. Equation (5) conversely gives a solution of the previous test by taking scalars. It is important to allow arbitrary additional positions in this equivalence.

## First-order equations for the remaining residues

After any extra terms have been chosen, write $m$ for the remaining column to match in $\Omega^3\otimes T$ with $\Omega$ removed. At the $r$ designated positions let $D_a,D_b,D_c$ be columns giving the coefficients of the two-forms in cyclic order, **multiplied** by $Y_{t_i}$. Put
$$
 \delta_j=\partial_j-\tfrac16\operatorname{diag}_{i}
                         (\partial_j\log p(t_i)),\qquad j=a,b,c ,
$$
with total derivatives. Then one can eliminate the column $D_a$. It suffices to solve
$$
 \begin{aligned}
       (\delta_b-\delta_a\circ U)D_b
        +(\delta_c-\delta_a\circ V)D_c&=-\delta_a(A^{-1}m),\\
       D_a&=A^{-1}m-U D_b-V D_c .
 \end{aligned}                                                        \tag{6}
$$
This is just (5) for these positions and the $r$ closure equations. With no extra positions, solvability of (6) for general closed residues is sufficient. For a fixed choice of extra terms, solvability with **exact** residues is equivalent to the residual column being zero in the proper connection quotient. Closedness alone need not imply exactness.

The entries of the columns in (6) may be sought in any finite coefficient field containing $A,B,C,m$ over $\mathbb C(a,b,c)$. Indeed (6) has coefficients there and normalized trace commutes with every derivative. For the exact version, first trace each two-form to the coefficient field with its own $Y_{t_i}$ adjoined, and project to the character of $1/Y_{t_i}$ under that Kummer extension. Both operations preserve exactness, and the resulting scaled column entry is the normalized trace of the original entry. This follows also when the extension has degree less than six. Thus no search for additional algebraic coefficients of these particular corrections is needed.

The point of (6) is to search for non-exact closed residues while retaining the full freedom of the higher operators. It does not assert that the displayed positions alone support the compact class.
