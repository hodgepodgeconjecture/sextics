# Linear equations for the sums of moving levels

**Construction criterion for review.** The [moving solution in a completion](cyclic-prym-wave-transport.md) uses nonlinear transport for separate levels. Here the level can be removed from the polynomial lift. The 25 directions from motion of one level form a pencil of codimension-six subspaces with a common 19-dimensional subspace. There is a **linear** recurrence for weighted sums that bypasses the individual levels altogether. Algebraic generating functions for the recurrence would give a protected certificate. No algebraicity is required of separate roots.

There is also an example at the end with an algebraic moving family, a globally holomorphic input, a nonzero elliptic moment and an explicit primitive. It exploits a rescaling available in that model. I do not have algebraic generating functions for the protected coefficients. The [replay](cyclic_prym_wave_series.py) checks the linear algebra at those coefficients, the symbolic recurrence identity and the primitive in the example. Prepared with OpenAI Codex assistance.

## The lift independent of the level

Keep $I,J,P=4I^3-J^2,Q,W^6=QP$ from [the transport calculation](cyclic-prym-wave-transport.md#where-to-place-the-poles), with $k=5/7$. Write
$$
        \delta v=\operatorname{div}v-\tfrac16 v\log Q,\qquad
        \mathcal T(v)=vP-6P\delta v,\qquad
        S(A,B)=12 I^2 A-2J B .
$$
The aim is $\mathcal T(U)=S(A_0,B_0)$ for the pair giving the [original scalar](cyclic-prym-wave-transport.md#the-fixed-targets-and-equation-8-of-the-wave-test), or for any nonzero constant combination of the 26 compact targets. In particular one may take $A_0=3zu^3,B_0=9zmu^3$.

In this note $p,q$ denote vector fields in order $u,x,z,a$. The letters $s,b,C,h$ denote auxiliary polynomials, with $b$ distinct from the coefficient in the original cubic. All degree limits are ordinary total degrees in $x,u$ over the coefficient field in $z,a$.

| inputs | maximum degrees |
|---|---|
| $p_u,p_x,p_z,p_a$ | $6,6,4,4$ |
| $q_u,q_x,q_z,q_a$ | $5,5,3,3$ |
| $s,b,C,h$ | $5,1,5,4$ |
| $A,B$ | $3,5$ |

Omit $u^6$ in $p_u,p_x$ and $u^5$ in $q_x$. Subscripts on vectors denote components. The three linear identities are
$$
 \begin{aligned}
 pI&=2I s-bJ,\\
 pJ&=\tfrac32 I qI+(3s+C)J-(6b+h)I^2-\tfrac32 I^2 A,\\
 qJ&=hJ+I(B-4C).
 \end{aligned}                                                        \tag{1}
$$
**Prescribe $p_z,q_z,A,B$ freely**. There is a unique solution for the other entries. Indeed use the remaining columns in table order and rows of degrees at most $7,11,10$ respectively. In each block take increasing degree and then increasing $u$ exponent, with left minus right in (1). The matrix has size 180 and determinant $350$ at $z=8,a=1$ modulo $1009$. Thus the linear maps are defined over $\mathbb Q(z,a)$. They use no derivatives of the inputs.

### A single level

Put $\lambda=4-d^2$, with $\lambda(\lambda-4)\ne0$. Use
$$
       Y=Jp+I^2q,\qquad D=I^3-P/\lambda,\qquad U=Y/D .
$$
Here $D$ denotes the new denominator. We have
$$
            \mathcal T(U)=S(A,B)
$$
if and only if the following hold, assuming (1) and $\lambda$ a function of $z,a$,
$$
 \begin{aligned}
 p\lambda&=2\lambda C-2B,&
 q\lambda&=3(4-\lambda)(A+\lambda b),                                 \tag{2}\\
 \delta p&=4s-\tfrac23 C+\tfrac{5}{3\lambda}B,&
 \delta q&=h-6b+(1-10/\lambda)A .                                     \tag{3}
 \end{aligned}
$$
In particular this gives a test on rational vector fields without adjoining $d$ or $r$.

To verify it, (1) gives
$$
 \begin{aligned}
 YP&=I^3 S(A,B)+P T,\qquad
 T=(6s+2C)J+3I qI-3I^2 A,\\
 YD&=D(T-2JC+3I^2 A-12I^2 b-S(A,B)/\lambda)\\
   &\qquad+\frac P{\lambda^2}
      \big\{J(p\lambda-2\lambda C+2B)
                  +I^2(q\lambda-3(4-\lambda)(A+\lambda b))\big\}.
 \end{aligned}
$$
A polynomial output forces $D\mid YD$ by the quotient rule and coprimality with $P$. The braces have degree at most eleven, so vanish. Coprimality of $I,J$ and degree at most three in the second parenthesis force the two separate equalities (2). Substitute them into the quotient rule. After multiplication by $D$ and division by $P$, the difference from the desired output is $-6$ times $J$ times the first residual of (3) plus $-6$ times $I^2$ times the second residual. The second residual has degree at most four. The same coprimality proves (3) and the converse.

### Comparing to the complete intersections

Use $v,\alpha,\beta,\chi,\epsilon$ and the normal forms of (4) of the [preceding note](cyclic-prym-wave-transport.md#one-pole-factor), with its normalization $[ru^5]v_x=0$. The vector there is
$$
      v_i=\lambda p_i+\frac{\lambda r}d q_i
                                  \qquad (i=u,x,z,a).
$$
Put $s=(v_r)_1/\lambda,\ b=\beta_0/\lambda,\ C=\epsilon_0/\lambda-3s,\ h=d\epsilon_1/\lambda$. Recall that the subscripts here pick the constant and linear coefficients in $r$. The $r$ coefficient in $vE$ modulo $E$ gives
$$
                    2(v_r)_0=\frac{\lambda}d qI+\beta_1 J-d I\beta_0.
$$
The left side has no $u^6$ and neither $qI$ nor $I\beta_0$ has that term. Indeed $I$ has degree one in $u$ and $q_x$ has no $u^5$. Hence $\beta_1=0$. The constant coefficient gives the first line in (1). Substitute the expression for $(v_r)_0$ in $vG$ modulo $E$, eliminating $v(d)$ by the two output formulas of that note. The constant and linear coefficients give the two remaining equations of (1). The denominator there is $\lambda D$, so the four-vector agrees. The condition $v(d)=v_z d_z+v_a d_a$ gives exactly (2), and the two divergences in (3) express closedness.

### The pencil of motion subspaces

At fixed $d,d_a$ and prescribed $v_z=f$ take the coefficient of $d_z$ in the output. For this difference, $p_z=q_z=0$ and (2) becomes
$$
                    \lambda(\lambda C-B)=-d f_0,\qquad
                    3\lambda(A+\lambda b)=-2f_1 .                    \tag{4}
$$
Here (4) takes $d_a=0$. For arbitrary $d_a$ the first expression has the additional term $-d\lambda p_a d_a$ on its right and the second has the additional term $-2\lambda q_a d_a/d$. In either case every difference satisfies
$$
                       B_{[5]}=\lambda C_{[5]},                       \tag{5}
$$
where square brackets mean homogeneous degree five. With $p_z=q_z=0$, write $L$ for the fixed map $(A,B)\mapsto C_{[5]}$ given by (1).

Over the generic field the six conditions (5) describe the **entire** 25-dimensional image for a general level and slope $d_a$. Indeed, on the first six $A$ columns the determinant for $L$ is $17$ at the test point modulo $1009$. The map to $(B_{[5]},L)$ is therefore onto. Conversely the differences have rank 25, verified for $d=3,4$ with $d_a=0$ at that point. This proves generic equality by ranks. In particular the intersection for two distinct generic values of $\lambda$ is the common kernel of $B_{[5]},L$ of dimension 19. The sum is all 31 directions. The replay also checks (4) on both sets of 25 differences using the previous tangent calculation.

## A linear recurrence in place of the separate levels

For every $n\ge1$ use a copy of (1), indexed by $n$. In particular $p_n,q_n$ are now vector fields and $A_0,B_0$ is the prescribed pair. Require
$$
 \boxed{\begin{aligned}
 \delta p_n={}&4s_n+(2n-2/3)C_n+(5/3-2n)B_{n-1},\\
 \delta q_n={}&h_n+(12n-6)b_n-3n b_{n+1}\\
               &\quad +(1-3n)A_n+(12n-10)A_{n-1}.
 \end{aligned}}                                                      \tag{6}
$$
These equations are linear, with only first derivatives in the two spatial variables $z,a$ on the coefficient functions. There are 56 entries per index to prescribe in (1), namely the coefficients of $(p_n)_z,(q_n)_z,A_n,B_n$.

The motivation is to sum (1)–(3) over several levels after multiplying by $\lambda^n$. For instance the extra term in $\delta(\lambda^n p)$ is $n\lambda^{n-1}(2\lambda C-2B)$, giving the first line. The second follows the same way. This produces (6) whenever the unweighted outputs sum to the prescribed pair. Only the sums enter. There is no requirement of a common underlying set of levels in the next criterion.

**Sufficient criterion.** Given (1), (6), if the 56 ordinary generating functions $\sum_{n\ge1} c_n T^n$ are algebraic over $\mathbb C(z,a)(T)$, then the protected certificate exists. The coefficient functions and identities may be in a differential extension of $\mathbb C(z,a)$ with $x,u$ independent transcendentals over it and the two commuting derivatives killing $T$.

Put $\rho=I^3/P,\ Y_n=Jp_n+I^2q_n,\ S_n=S(A_n,B_n)$. By (1), (6) we have
$$
 \begin{aligned}
 \mathcal T(-\rho^n Y_n/I^3)&=K_{n-1}-K_n,\\
 K_n&=(6n+1)\rho^n S_n+18n\rho^{n-1} I^2 b_{n+1},\qquad K_0=S_0 .       \tag{7}
 \end{aligned}
$$
For verification use $Y_n\log \rho=3Y_n\log I-Y_n\log P$. Divide the first line by $\rho^{n-1}$. The left side becomes
$$
      -(6n+1)Y_n\log P+18(n-1)Y_n\log I+6\delta Y_n.
$$
Substitute $Y_n I=Jp_n I+I^2q_n I$, the analogous expression for $J$, and
$\delta Y_n=J\delta p_n+p_n J+I^2\delta q_n+2I q_n I$.
The result is $(6n-5)S_{n-1}+18(n-1)I^2b_n/\rho-(6n+1)\rho S_n-18n I^2 b_{n+1}$, as checked symbolically for arbitrary $n$.

To use (7) introduce an indeterminate $w$ constant under all spatial derivatives. In series in $w$ we have
$$
 \mathcal T\left(-I^{-3}\sum_{n\ge1}(w\rho)^nY_n\right)
             =w S_0+(w-1)\sum_{n\ge1} w^n K_n .                       \tag{8}
$$
Both sides are algebraic under the hypothesis. The maps of (1) do not depend on $n$, and shifts and multiplication by $n$ use rational operations and the series derivative. Take normalized trace from one finite field containing these series to $\mathbb C(z,a,x,u,w)$. The trace commutes with each spatial derivation. There is no pole at $w=1$ in the traced vector or in the traced last sum. In fact every algebraic generating function involved satisfies a monic equation with rational coefficients in $T$ over $\mathbb C(z,a)$. After $T=w\rho$ these coefficients are regular at $w=1$ since $\rho$ is transcendental over $\mathbb C(z,a)$. The same holds after the field operations actually used in (8), by applying this argument also to their shifted or differentiated generating functions. Thus all branches are integral at this valuation, and so are their normalized traces. Evaluate at $w=1$ to get a rational vector with the desired output. This proves the criterion by the [fixed target comparison](cyclic-prym-wave-targets.md).

The [analytic solution](cyclic-prym-wave-transport.md#evolution-and-closure) gives series rational in $T$ over a spatial completion by summing geometric series. Control of the coefficient field is essential here.

## An algebraic model with a nonzero moment

Here we change the coefficients to exhibit a mechanism for algebraicity. Take polynomials $I_0(x,u)$ of degree two and $J_0(x,u)$ of degree six with top part $x^6+u^6$ for $J_0$. Take a constant $c\ne0$ and a squarefree polynomial $\Phi(a)$ of degree six. Use
$$
 \begin{gathered}
 I=z^2 I_0,\quad J=J_0+a,\quad Q=\Phi(a)/(4z^6-c^2),\qquad
 d=c/z^3,\quad F=(J_0+a)^2-c^2 I_0^3,\\
 r_0^2=I_0,\qquad J_0+a=c r_0^3,\qquad W=\xi r_0,\qquad \xi^6=\Phi(a).
 \end{gathered}                                                        \tag{9}
$$
The level in $u$ moves with $a$. Assume the quadric in $r_0,x,u$ is smooth, its quadratic part in $x,u$ is nonzero at the six slopes, and the finite branch values of the cover $\xi$ are regular values of $a=c r_0^3-J_0$ on the affine quadric. These hold for general choices by generic smoothness. The coordinate $r=z r_0$ makes the curve independent of $z$ after rescaling $r$ back. In these variables take
$$
             U=\frac{c I_0^2 u^3}{F}\partial_z,\qquad
             (A,B)=\left(\frac{2cz u^3}{4z^6-c^2},0\right).
$$
Then $\mathcal T(U)=S(A,B)$ directly, since the coefficient of $\partial_z$ is independent of $z$ and
$$
                P_z+P Q_z/Q=\frac{24 z^5 F}{4z^6-c^2}.
$$
This also comes from the single level with $v_z=r_0 u^3$, other components zero in coordinates $r_0,u,x,z,a$. The $z$ coefficient of $Y$ is $c I_0^2 u^3/(4-d^2)$, giving the displayed $U$.

For the geometric check use $L_0=2r_0(J_0)_u-3c r_0^2(I_0)_u$. The two-form is
$$
      \sigma=\frac{r_0 u^3\,dx\wedge da}{\xi L_0}
             =-\frac{u^3\,dx\wedge du}{2\xi}
$$
up to orientation. It is holomorphic on a smooth projective model. Indeed on the affine quadric the branch fibers are smooth, so the only possible denominator $\xi$ is harmless by the factor $da$ in a local volume. At infinity away from the twelve points of the pencil, $a$ has a pole of order six. The pole of $u^3dx\wedge du$ has order at most six there and $\xi$ has a pole of order six. At the twelve points take local coordinates $s=1/x,t=s^6 a$ on the quadric by simplicity of the slopes and the two different roots. The differential is a regular multiple of $s^{-6}ds\wedge dt/\xi=ds\wedge da/\xi$. The form $da/\xi$ is regular on the proper curve of $\xi$, including over infinity. Resolve the maps to that curve and to the quadric. The free $z$ direction gives no additional poles.

Use the same elliptic comparison up to constant normalization, with coordinates $I Q^{1/3}/W^2,J Q^{1/2}/W^3$. Their equation is $V^2=4U_E^3-1$. On a chosen sheet these coordinates depend only on $z$ up to choices of the roots. The resulting $\eta=dU_E/V$ is a nonzero differential in $z$. For the trace in $u$ use
$$
        \sum_{F=0}\frac{r_0 u^5}{L_0}
                  =\sum_{F=0}\frac{J u^5}{F_u}=1
$$
by interpolation in degree twelve. With $u^3,u^4$ in place of $u^5$ the sums vanish. Thus the trace of $u^2\eta\wedge\sigma$ is nonzero. Summing also over the $\xi$ sheets with the same reference roots preserves it since the characters cancel. This is a model calculation prior to any parity projection. The two-form is allowed to come from the whole surface of curves varying with $a$.

In the protected data the $z$ dependence of $I,J,Q$ does not have the form (9). A possible use of (6) is to deform the successful geometric series of this example while controlling the poles in the base. One can also search directly for an algebraic generating function without preserving the geometric form of its coefficients.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_series.py
~~~

Use Python 3.10 or later with SymPy, python-flint and the preceding transport replay in the same directory. At $z=8,a=1$ modulo $1009$ the two maps $\lambda L-\mathrm{id}$ on the last six columns have determinants $370,20$ for $d=3,4$. The order of the 31 motion rows is as in the transport calculation. The last two checks are identities over the rationals.
