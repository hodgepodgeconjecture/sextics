# Recovering moving inputs from the desired output

**Construction test for review.** Prescribe a separable polynomial in the level $\lambda$ over $\mathbb C(z,a)$. The equations below give a rank condition under which the pole coefficients for a prescribed pair $(A_*,B_*)$ can be recovered by **finite differentiation**, without solving any differential equation. Even a local analytic solution with these levels then gives a rational primitive, by symmetric descent. The rank condition holds for two general levels with two differentiations and for three with three. A choice of levels passing the subsequent compatibility test for the protected target remains open.

There is a second use of the same matrices. An algebraic support contributing through complete intersections must have a large family of closed forms invisible to the [absolute one-form tests](cyclic-prym-wave-moment.md). We describe how to detect this constraint before attempting to recover the primitive. This gives a reason to **choose special moving families**. The ranks for the prescribed pair and for the one-form tests are different. The [replay](cyclic_prym_wave_recovery.py) checks the ranks on the actual data and compares with a separate tangent calculation. Prepared with OpenAI Codex assistance.

## Prescribed graphs, arbitrary slopes

Use equations (1)–(3) of [the linear system](cyclic-prym-wave-series.md#the-lift-independent-of-the-level), with the same polynomial degree bounds. Require $\lambda(4-\lambda)\ne0$. In that notation put
$$
      f=((p_z)_{\rm coeff},(q_z)_{\rm coeff})^t,\qquad
      g=((p_a)_{\rm coeff},(q_a)_{\rm coeff})^t .
$$
Each stack has length 25. The subscript is a component, and the coefficients are in increasing total degree, then increasing $u$ exponent. Write the 31 coefficients of $(A,B)$ as one column.

With $f$ free solve (1),(2) of that note together. This is a square system of size $180+21+10=211$. Where its determinant is nonzero, there are matrices $O,B_1,L$ of sizes $31\times25,25\times25,25\times25$, rational in $z,a,\lambda,\lambda_z,\lambda_a$, with
$$
       (A,B)_{\rm coeff}=O f,\qquad g=B_1 f,\qquad
       \partial_z f=-\partial_a(B_1 f)-L f.                            \tag{1}
$$
The last equation uses the rows of (3) through degrees four and three respectively, putting all terms other than base divergence into $L$. In the test below one can always include the eleven higher rows as separate checks.

Here is why the higher rows vanish on the general open of the [complete intersections](cyclic-prym-wave-transport.md#all-six-slopes-at-once). Choose $d^2=4-\lambda$. The system (4) of that note has a unique normalized tangent lift with
$$
                         v_z=\lambda(p_z+r q_z/d).
$$
It gives a solution of the square system by the [comparison](cyclic-prym-wave-series.md#comparing-to-the-complete-intersections). For any jets of the free data the divergence residual in the four-variable identity is
$$
 \frac{-6P}{I^3-P/\lambda}
                (J R_p+I^2 R_q),
$$
where $R_p,R_q$ are left minus right in (3) of the linear system. In the tangent calculation it is $-6P(JH_0+dI^2H_1)/(\lambda I^3-P)$ with $H_0,H_1$ of degrees at most four and three. Coprimality of $I,J$ and $\deg R_q\le4<6$ prove the bounds. The formula therefore holds identically wherever the square system is defined. These arguments concern the indicated lift. They do not require that every primitive admit the lift.

### High-order freedom for one scalar

The row $b$ of $O$ for $[u^3]A$ measures the distinguished [elliptic moment](cyclic-prym-wave-moment.md#two-coefficient-extractions) up to a fixed base factor. In (2) of the linear system it is given by
$$
             b f=\frac{[u^3](\lambda_z q_z+\lambda_a q_a)}{3(4-\lambda)}.
$$
For one general moving level, the matrix of rows $b B_1^j$, $0\le j\le24$, is invertible. The determinant at $z=8,a=1,d=3+(z-8)$ is $595$ modulo $1009$.

Consequently the scalar output can be prescribed through **all orders up to 24 at a point**. At order $h$ the new free column is $\partial_a^h f$. The derivatives $\partial_z^i\partial_a^{h-i}(b f)$ see it by the rows $b(-B_1)^i$, $0\le i\le h$. Everything else uses previously chosen data. For analytic levels one can take a polynomial initial function on $z=8$ and solve (1) locally by Cauchy–Kowalevski. In the other direction a solution with scalar output zero, near a point of this open, has at most $24+23+\cdots+1=300$ free constants. From order 24 on, all its new derivatives are forced. These facts alone give no global holomorphic two-form.

## Recovery for a sum

Use $m$ distinct levels $\lambda_i$ with the square systems invertible. Let $C_h$ be the matrix sending
$$
 \left(\frac{\partial_a^j f_i}{j!}\right)_{1\le i\le m,\,0\le j\le h}
       \quad\longmapsto\quad
 \left(\frac{\partial_z^l\partial_a^j}{l!\,j!}\sum_i O_i f_i
                                           \right)_{l+j\le h} .        \tag{2}
$$
Build the matrix by differentiating (1). In Taylor notation the coefficient of $s^{l+1}t^j$ of $f$ is
$$
       -\frac{(j+1)[s^l t^{j+1}](B_1 f)+[s^l t^j](L f)}{l+1},
                \qquad s=z-z_0,\quad t=a-a_0 .
$$
Only lower $s$ exponents enter on the right. The matrix has $25m(h+1)$ columns and $31\binom{h+2}2$ rows. It uses derivatives of the levels through order $h+1$.

**Recovery rule.** Assume $C_h$ has full column rank over the field of the levels. Take the right side of (2) from the desired pair. Use any invertible set of rows to recover the columns, and retain their order-zero entries $f_i$. Form the solution of the square system for each $f_i$. Check the sum of the pairs and all divergence equations (3) **as identities in the field**. This test is necessary and sufficient for the indicated system with these prescribed levels, even if a solution is sought in a larger differential field with commuting derivations.

Indeed any solution gives (2), so its entries $f_i$ are the reconstructed elements of the original level field. Conversely the checked identities give the primitive directly. This reasoning works also for an analytic solution on any open chart where the data embed, since field identities can be tested on germs. It is important to differentiate the *reconstructed functions* in the check. A successful truncated solve at a single point is insufficient.

Suppose now that $(A_*,B_*)$ is rational and the levels are all roots of a separable polynomial over $\mathbb C(z,a)$. In the splitting field Galois permutes the levels, commutes with differentiation and preserves the unique solution if one exists. Consequently
$$
                   \sum_i\frac{Jp_i+I^2q_i}{I^3-P/\lambda_i}          \tag{3}
$$
is rational. Its plane denominator has degree at most $12m$. The field of definition of the individual residues need never be computed. For example one may work with each unknown in the finite algebra of one root and use trace for the sum. Extension to the splitting field just diagonalizes this algebra, so the same ranks apply. For the [scalar pair or a nonzero compact combination](cyclic-prym-wave-transport.md#the-fixed-targets-and-equation-8-of-the-wave-test) the test gives a sufficient condition for the protected certificate.

### Ranks at the protected coefficients

Use prefixes of $d_1=3+s,d_2=4+3s,d_3=5+2s+6t$ with $z_0=8,a_0=1$ and $\lambda_i=4-d_i^2$. The three square determinants are $93,701,345$ modulo $1009$. Use column blocks in the order of the [linear replay](cyclic_prym_wave_series.py), omitting the two free blocks. Within each block use the order above. The last column in the table appends the jets of the [26 compact pairs](cyclic-prym-wave-targets.md#the-26-right-sides) as 26 additional columns.

| levels | order | rows | columns | rank | augmented rank |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 31 | 25 | 25 | 31 |
| 1 | 1 | 93 | 50 | 50 | 76 |
| 2 | 1 | 93 | 100 | 93 | 93 |
| 2 | 2 | 186 | 150 | 150 | 176 |
| 3 | 2 | 186 | 225 | 186 | 186 |
| 3 | 3 | 310 | 300 | 300 | 310 |
| 3 | 4 | 465 | 375 | 375 | 401 |

These are maximal ranks, so nonzero minors at the indicated prime give the same ranks in characteristic zero and on a nonempty open of level jets. In particular the first two levels allow arbitrary first-order data and the three allow arbitrary second-order data. For the three, a 16-dimensional space of constant compact combinations still fits at order three at the point. At order four none does. These ranks refer to literal pair matching without extra exact terms. This calculation explains why giving algebraic levels a general motion is insufficient even though the residue data can be recovered. It does not test the algebraicity of the [constructed analytic levels](cyclic-prym-wave-transport.md#evolution-and-closure).

## Choosing levels using the compact restrictions

Here is a distinct check on a proposed **support**. It only uses the absolute one-forms and the mixed components of a holomorphic two-form. In particular it applies without requiring literal pair matching.

For a pair of the indicated degrees write
$$
       R_1=\sum l_i u^i=\frac{A}{3z},\qquad
       H=\sum y_i u^i=\frac{B-3m_0 A}{27z^2}.
$$
In this section $m_0,b_0,c_0$ are the cubic coefficients called $m,b,c$ in the [original chart](cyclic-prym-wave-moment.md#the-field-and-the-moment), so $m_0,b_0$ are linear in $x$ and $c_0$ is quadratic. The velocity $R R_1+H$ of the original cubic gives precisely this $(A,B)$. Form a linear map $\Pi$ by taking the $x$ coefficients in the following four polynomials, through degrees $8,3,1,0$ respectively,
$$
 \begin{aligned}
  &m_0 b_0 y_1+\tfrac1{12}(b_0^2-4c_0m_0)b_0 y_5
       -\tfrac12 b_0^2 l_0-2m_0(1+x^6)l_2,\\
  &b_0 y_3-\tfrac43 c_0 l_2,\qquad y_4,\qquad l_3 .                    \tag{4}
 \end{aligned}
$$
This is the quotient by the regular line and its three first derivatives, with the first two coordinates cleared by $m_0 b_0,b_0$. Use [the reduction rules](cyclic-prym-wave-moment.md#the-other-directions-and-a-construction-constraint) and $6[u^5]=-b_0[R]-2c_0[u]$. There is no $Ru^4$ term. Thus (4) detects exactly the five absolute tests on this space of variations. Its rank is 14. Indeed leaving out $l_2$ makes the first polynomial divisible by $b_0$ of degree at most six **before division**, and the second divisible by $b_0$ of degree at most three. This gives at most $6+3+2+1$ coefficients, with two more for $l_2$. The replay verifies the lower bound.

### Why (4) measures the actual support

Assume the complete curves in the transport calculation are smooth and connected, with the stated twelve distinct points at infinity, and use the opens where the tangent matrices are invertible. Take all level conjugates over $z,a$ and close the list under parity $\beta$, using distinct $\lambda$ values. For the geometric calculation work after finite base extension, choose $d_i$ and $\ell_i$ as in the transport note, and include all sixth-root sheets. Project to the required character in $W$ and sum the parity translates.

A holomorphic two-form on a smooth proper model of a point field can first be traced onto its image. On one smooth family of complete curves, write it as $\iota_v\Omega/\ell$ in the notation of [the residue calculation](cyclic-prym-wave-transport.md#regularity-on-the-complete-curves). The components $v_z,v_a$ belong to the space of normal polynomials of degree at most four. The other components belong to the corresponding space through degree six. Indeed they are regular on the affine curve, and at infinity the base components have poles of order at most four. The other coordinates have simple poles, so applying $v$ allows two further orders. These pole bounds imply the degree bounds by the leading-form argument at the twelve points, also for higher degrees since the normal $u$ exponent is at most five. Closedness gives (1). To normalize $[ru^5]v_x=0$ subtract a base multiple of the vertical tangent field with $v_x=2rJ_u-3dr^2I_u$, the cross product of the two gradients. Its two-form is a base multiple of $dz\wedge da$. Such a term is closed and gives zero in the proper quotient after elliptic projection. In fact these twelve points together form the full inverse image of the same elliptic point, and the horizontal two-form is common to them. The corresponding Gysin class is pulled back from the elliptic family. This also explains why a choice of vertical normalization is harmless.

For precision compare the tests directly on a normalized vector. For the form $\omega_g$ of [the moment calculation](cyclic-prym-wave-moment.md#five-tests-on-the-proper-curves) write $g_u=g$ and let $g_x,g_z,g_a$ be its horizontal coefficients before division by $Y^5$. With $F=J^2-d^2 I^3$, write $U=V/F$ as in [the divergence identity](cyclic-prym-wave-transport.md#one-pole-factor). Put $\dot P=12I^2 A-2JB$. At the branches of $P$, $\dot P=U(P)$. Therefore
$$
 \sum_{P(\alpha)=0}\frac{g(\alpha)\dot P(\alpha)}{P'(\alpha)^2}
     =-\sum_{F(t)=0}\frac{\sum_j g_j(t)V_j(t)}{F'(t)P(t)},             \tag{5}
$$
by the residues of $\sum_j g_j V_j\,du/(F P)$. The index runs over $u,x,z,a$ and primes are $u$ derivatives. There is no residue at infinity since $\deg_u g\le8,\deg_u g_j\le10$ for the other entries, and $\deg_u V_j\le12$. At a position $t$, $V=Jv$ on the four coordinates, $F'=JL_0/r$ with $L_0=2rJ_u-3dr^2I_u$, and $W=\ell r=\theta Y$. Thus the right side is the trace of $\omega_g\wedge\sigma$ against the base volume up to sign and the common factor $\theta/(27z^2)$. The left side measures (4) by the principal part calculation, with $P=27z^2\Delta$. This comparison does not pair an arbitrary field representative with a nonclosed form. It works directly on the actual Gysin data.

### A necessary rank loss for a successful support

Combine (2) with $O_i$ replaced by $\Pi O_i$ and denote the result by $\bar C_h$. The same replay gives

| levels | order | columns | rank of $\bar C_h$ |
|---:|---:|---:|---:|
| 1 | 1 | 50 | 42 |
| 1 | 2 | 75 | 75 |
| 2 | 5 | 300 | 294 |
| 2 | 6 | 350 | 350 |

The bound on the rank is $14\binom{h+2}2$ since a regular invertible minor locally gives 14 coordinates for (4). The maximal ranks at these jets therefore hold on nonempty opens in characteristic zero.

If a level support succeeds, the [compact inverse theorem](cyclic-prym-wave-inverse.md) and [seven-dimensional image of the tests](cyclic-prym-wave-moment.md#the-other-directions-and-a-construction-constraint) require **at least 19 independent solutions over the constants** of
$$
                \sum_i\Pi O_i f_i=0,\qquad \text{with (1)}.           \tag{6}
$$
Indeed take lifts of independent compact outputs killed by the tests. By (5) the mixed fields, summed on each level with the character weights, solve (6). For a fixed choice of $d$ use $\ell$ to identify the sheets by $W=\ell r$. The change to a different $\ell$ then multiplies the test form by a constant sixth root of unity, exactly the character weight used to combine the two-forms. Changing $d$ to $-d$ amounts to $r\mapsto-r,\ell\mapsto-\ell$. One can make all these comparisons after pulling the supports and forms to a common finite extension of the base and shrinking. The parity translates are included as further data in the same chart, so (5) uses the same reference scales for all terms. If the mixed fields cancel identically on each level, only base two-forms remain after the same summation. As explained above they are removed by elliptic projection, which contradicts independence. The use of the whole orbit is essential here.

Thus $\bar C_h$ cannot have full column rank at the generic point for **any** $h$ for such a support. For sufficiently large $h$ its nullity must even be at least 19. To see the latter, use the jets of 19 independent local analytic germs at an ordinary point. Their spans in the full jet space already have dimension 19 at some finite order, by the descending sequence of kernels in a finite-dimensional constant space. Equation (1) expresses all these jets by their pure $a$ coefficients. A nonzero minor persists on an open. These requirements hold for the stated smooth construction with invertible lifts. They do not cover singular curves or rank loss of the tangent system itself.

The useful combination for a construction would be **loss of rank for the reduced tests** together with **full recovery for the literal output**, possibly after adjusting the latter by an exact term. The two rank tests give different equations for choosing the levels. Another option is to use a different moving family where a geometric source of the 19 invisible directions is already present.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_recovery.py
~~~

Use Python 3.10 or later with python-flint, SymPy, NumPy and PyYAML. The script uses Taylor coefficients over the prime field with 1009 elements, checks all rows of the lift, compares the first $O$ to 25 independent computations in the preceding tangent replay, and imports the protected variations for the augmented ranks. The geometric arguments are for mathematical review.
