# One polynomial for the full wave equation

**Construction for review at the protected coefficients.** A single monic polynomial $F=1+Qg$ can do all of the following.

* With $g$ unrestricted in degree, (4) below is equivalent to the [full certificate test](cyclic-prym-wave.md#the-moving-term), including all seven third-order adjoints and arbitrary moving poles. For $\deg F=n$ the unknown vector has degree at most $n+10$. There is no search for denominators in the curve variable outside $F$ and the given sixth root.
* With the **fixed** $g=u^6+x-1$ there is an exact solution of the divergence equation over a completion, with the three physical moments $0,0,1/9$ in the units below. This uses 18 positions. We can complete in **any** of $x,z,a$, leaving the other two rational. With no moment prescribed even $g=u^5+1$ and 17 positions suffice there.
* The same 18 positions give [rational approximations with globally closed weights](cyclic-prym-wave-one-trace.md). Those can have nonzero class modulo every adjoint after the full physical trace. The unweighted elliptic component in that result is accounted for separately.

The idea is to make $d\log F$ normal to the branch divisor along that divisor. This removes the entire set of branch poles in one step. It also gives a trace formula at infinity independent of the lower coefficients of $F$. The construction develops the [earlier transport](cyclic-prym-wave-transport.md), which uses 31 varying levels and completion in $z$. Here the positions are specified in advance and the transport is linear.

The completion is still in a spatial variable. We have no algebraicity theorem for its solution and no [protected certificate](../../data/cyclic-triple-residual/instance.rec). [Finite replay](cyclic_prym_wave_one_polynomial.py). Prepared with OpenAI Codex assistance.

## The equation

Use the [moment notation](cyclic-prym-wave-moment.md#the-field-and-the-moment) over $K_0=\mathbb C(x,z,a)$, with $k=5/7$. Set
$$
 \begin{gathered}
 w=z^2-4,\quad D=w-4ak^2,\quad G=27z^2,\quad h=a^4(1+4a)^5,\\
 m=kx+ak^2w/D,\quad b=k+2ak^2(w+2k)x/D,\quad
 c=k^2(1+a(w+4k))x^2/D,\qquad L=3zb,\\
 I=m^2+Lu,\qquad J=2m^3+3mLu+G(u^6+cu^2+x^6+1),\\
 Q=(J^2-4I^3)/G^2,\qquad T^6=-G hD^3,\qquad W^6=T^6 Q .
 \end{gathered}                                                         \tag{1}
$$
Thus $Q$ here is the **monic** discriminant polynomial, equal to $-\Delta/G$ with $\Delta$ the cubic discriminant. Only $T^6$ is needed. Write $\Omega=dx\wedge dz\wedge da$ and use the orientation $du\wedge\Omega$. The required exactness is that of
$$
          B\,du\wedge\Omega/W,\qquad B=\frac{400a^2+1739a+196}{a(1+4a)} .
$$
This follows from the [wave normalization](cyclic-prym-wave.md#normalization), including the change in the relative differential. Finite extensions of the coefficient field can be removed by normalized trace.

Use $d_B$ in the three base variables holding $u$ fixed, $d_*=d_B-d\log T\wedge$, and a prime for $u$ derivative. In vectors and matrices use the coordinate order $x,z,a$. Write $\partial$ for the base gradient and $\delta Y$ for the coefficient of $d_*(\iota_Y\Omega)$ against $\Omega$. View $A$ as a base one-form and write $\iota_K\Omega=d_* A$ when using a vector $K$ for this curl. Take $g$ monic in $u$ with coefficients in the base field and put
$$
 \begin{gathered}
      F=1+Qg,\quad n=\deg F,\quad \mathcal E t=Qt'+5Q't/6,\\
      \sigma=\frac{\iota_Y\Omega+du\wedge A}{W},\\
      \mathcal L_g(Y,A)=
      6F'\delta Y-6\partial F\cdot(Y'-K)
        +(Q'\partial g-g'\partial Q)\cdot Y
        +(\partial Q\times\partial g)\cdot A .
 \end{gathered}                                                         \tag{2}
$$
We use polynomial coefficients in $u$ for $Y,A$. Direct exterior multiplication gives
$$
 d\left(-d\log F\wedge\sigma+\frac{Qt}{W}\Omega\right)
      =\left(\frac{\mathcal L_g(Y,A)}{6F}+\mathcal E t\right)
                            \frac{du\wedge\Omega}{W}.                    \tag{3}
$$
Indeed $dF\wedge dQ=Q\,dg\wedge dQ$ cancels the $Q$ denominator from the sixth root. In particular if the right side is regular at $F=0$ and $F$ squarefree, the restriction of $\sigma$ to each moving position is closed by the residue formula.

## A bounded numerator for any successful set of poles

The precise unrestricted test is to find $g$ with $F$ squarefree, a polynomial base vector $Y$ of degree at most $n+10$ and a polynomial $t$ of degree at most $n-2$ such that
$$
                \boxed{\quad \mathcal L_g(Y,0)=6F(B-\mathcal E t).\quad}  \tag{4}
$$
One may require the first three coefficients below the leading one in $g$ to be zero. The choice of the base vector and $t$ for fixed $g$ requires only linear equations with at most first derivatives. Condition (4) suffices by (3).

For necessity, suppose the top form is exact. Project a primitive to the character of $1/W$. Write the part with a $du$ factor as $-du\wedge\iota_R\Omega/W$ with entries of $R$ in $K_0(u)$. By subtracting exact forms these entries can be changed by
$$
                       s'-Q's/(6Q),\qquad s\in K_0(u).
$$
Reduce each to a polynomial through degree ten and simple poles away from $Q$. Indeed principal parts above ordinary finite points reduce to simple poles by descending pole order. At a simple root of $Q$ the additional $-1/6$ makes every step invertible, including the simple pole step using the value of $s$. One can prescribe these values by interpolation after removing the higher poles. For the polynomial reduction take $s=Qt_0$, since $\mathcal E$ on degree $j$ has leading multiplier $j+10$ and raises the degree by eleven. The operations descend by trace.

Let $M$ be the squarefree product of the remaining pole factors, of degree $r$, allowing $M=1$. Take $g$ monic of sufficiently large degree with $M\mid F$. This imposes just $g=-1/Q\bmod M$. We can make $F$ squarefree. At the roots of $M$ vary the derivative by changing $g$ by $Mv$. Away from $MQ=0$ a double root at a given point imposes two independent conditions by varying the value and derivative of $v$. Thus the incidence of double roots has lower dimension. There are no roots over $Q=0$.

We can simultaneously require an isomorphism of eleven-dimensional spaces
$$
    K_0[u]_{\le10}\longrightarrow K_0[u]/\mathcal E(K_0[u]),\qquad
                          h_0\longmapsto [F'h_0].                       \tag{5}
$$
The target is a vector space by the leading multiplier above. Under the same variation $g\mapsto g+Mv$ the change of the image of any fixed nonzero $h_0$ is
$$
                [Mv(Q'h_0/6-Qh_0')] .
$$
The factor $R_0=M(Q'h_0/6-Qh_0')$ is nonzero since $Q$ is squarefree of degree twelve. Multiples of $R_0$ span the quotient. Indeed for any $b_0$ of degree at most ten solve $\mathcal E t_0=b_0\bmod R_0$. At a root of multiplicity $j$ away from $Q$, prescribe through Taylor order $j$ of $t_0$ by successive integration. At a root of $Q$ prescribe through order $j-1$ by the triangular multipliers $(i+5/6)Q'$ for $0\le i<j$. Interpolate. For $\deg R_0=m_0>0$ this uses $\deg t_0\le 2m_0-1$ and thus $\deg v\le m_0+10$ for $v=(b_0-\mathcal E t_0)/R_0$. The constant case is immediate. This argument works over the algebraic closure too.

Here $m_0\le r+21$, so for example $\deg g\ge 2r+35$ allows all these variations with the three specified coefficients fixed. For each $[h_0]\in\mathbb P^{10}$, vanishing in (5) has codimension eleven in the affine space of choices. This proves the general isomorphism and it holds for some choices over the infinite field $K_0$.

For each entry of $R$ first take $Y_0$ of degree below $n$ so $F'Y_0/F$ has its specified residues. The difference is polynomial. Adding $Fh_0$ to $Y_0$ changes the relative coefficient by $F'h_0$. Use (5) to match the polynomial modulo $\mathcal E$. This realizes the whole relative part of the primitive in the required degree after another exact change. The remaining horizontal part is $s\Omega/W$. Its derivative can have at most simple poles away from $Q$, by (3) with $t=0$, and no pole at $Q$ after factoring out $1/W$. The local orders in $s'-Q's/(6Q)$ force $s$ polynomial divisible by $Q$. Write $s=Qt$. Now $\mathcal L_g(Y,0)/F$ has degree at most $n+9$ at infinity. This gives the asserted bound on $t$ and proves necessity. Thus the adjoints have been retained even though their explicit coefficients are absent from (4).

## A solution with 18 moving positions in a completion

Take $g=u^6+x-1$, $n=18$, and the small degrees
$$
 Y=\sum_{j=0}^3 Y_j u^j,\qquad A=\sum_{j=0}^4 A_j u^j,\qquad
 C=\sum_{j=0}^3 C_j u^j,\qquad K=\sum_{j=0}^4 K_j u^j .
$$
Here $C,K$ temporarily stand for the divergence and curl as **independent inputs**. Require
$$
 \mathcal L_g(Y,A)=6BF,\qquad
       n\,\lambda(Y_3)=3z,\qquad
       \lambda=d_B L-\tfrac23 L\,d\log G .                            \tag{6}
$$
Use $C$ in place of $\delta Y$ in this algebraic step. The second equation fixes the trace. The polynomial equation has degrees zero through twenty because $\partial Q$ has degree at most eight and $\partial F$ at most fourteen. In particular $C_3=C_2=0$ by the two highest coefficients.

Choose any normal coordinate $s$ from $x,z,a$, with the other two tangential. Give $A$, the four normal entries $Y_j^s$ and the five normal entries $K_j^s$. The two tangential entries of each $Y_j,K_j$ and the four $C_j$ give 22 unknowns for 22 equations. At $(x,z,a)=(2,3,1)$ modulo $1009$ this system is invertible for each normal. The replay gives the following determinants, also for $g=u^5+1$ with $A,K$ only through degree three and the second equation of (6) dropped.

| Positions | $x$ normal | $z$ normal | $a$ normal |
|---|---:|---:|---:|
| 17 | 56 | 962 | 314 |
| 18 | 139 | 383 | 982 |

The columns use the tangential coordinates in base order, first for $Y$, then $K$, in increasing $u$ degree for each coordinate. The $C$ columns come last. Rows are in increasing degree followed by the trace row when present. These are open conditions on the family. For instance the second calculation works for a general $g=u^6+g_2 u^2+g_1u+g_0$ with varying coefficients and first derivatives at the center. The chosen polynomial $F$ is squarefree and coprime to $Q$. None of its positions is constant over the base. For fixed $u$ the degree twelve leading term in $x$ of $Q$ is one, so $F$ has degree thirteen in $x$.

Now impose
$$
                   \delta Y_j=C_j,\qquad \delta K_j=0,\qquad
                        d_*A_j=\iota_{K_j}\Omega .                     \tag{7}
$$
Take $A_j$ with zero $ds$ component. The first two equations determine the normal derivatives of the nine given vector entries. The components with $ds$ in the third determine the normal derivatives of the other ten unknown functions, the tangential entries of the $A_j$. The remaining component propagates by $d_*^2=0$ and $\delta K_j=0$. Use zero initial data for all 19 functions on $s=s_0$ at the indicated coordinate value. These data satisfy the remaining component. The tangential entries of the vectors are **outputs** of the square solve, so they need not vanish on the initial plane.

This is linear first-order evolution with rational coefficients, using only first tangential derivatives of the state. Recursion gives a solution over the rational field in the other two variables with formal power series in $s-s_0$, also a convergent germ near the indicated point by Cauchy–Kowalevski. In particular $K$ really is the curl and $C$ the divergence. Equations (3) and (6) give the exact prescribed scalar there with $t=0$. The 17-position construction works the same way. The replay also solves the algebraic step on a nonzero test state for each normal and checks the result directly before cancellation of $Q$.

The initial data can be changed. One may prescribe the initial $Y_j^s$ and tangential entries of the $A_j$ arbitrarily, taking the initial $K_j^s$ from their tangential curl. With the zero data, the closed two-form on each moving position restricts to zero on the initial plane. This feature will be useful for rational interpolation.

### Trace without expanding the roots

Use $Z^3=z$, $\theta^6=hD^3$ as common reference scales and $P=4I^3-J^2=-G^2Q$. Write
$$
        \eta=\frac{ZW}{\theta}\,\frac{2I\,dJ-3J\,dI}{3P}
$$
for the [absolute elliptic differential](cyclic-prym-wave-moment.md#the-field-and-the-moment). For the solution of (6) take all roots of $F$ and restrict $\sigma$ at each, including $du$ from the moving root. Sum over positions and average the six $W$ sheets. The three moments are
$$
 \boxed{\displaystyle
         \operatorname{Tr}(u^j\eta\wedge\sigma)=
       \begin{cases}
         0 &j=0,1,\\
         \Omega/(9Z^2\theta)&j=2 .
       \end{cases}}                                                    \tag{8}
$$
Indeed use the rational form $d\log F\wedge u^j\eta\wedge\sigma$. Its finite residues are the desired terms. There is no pole at $Q=0$ because $dF$ and $2I\,dJ-3J\,dI$ are both proportional to $dQ$ there. In the latter assertion use $4I^3=J^2$ and simplicity of $Q$. The two $W$ factors cancel. At infinity the base part of $u^2(2I\,dJ-3J\,dI)/(3P)$ starts with $u^{-3}\lambda/G$ and the $du$ coefficient is $O(u^{-4})$. The base part of $d\log F$ is $O(u^{-4})$. Thus the coefficient of $du/u$, with $du$ first, gives precisely $n Z\lambda(Y_3)\Omega/(\theta G)$ for $j=2$. This proves (8). The replay also checks (8) by direct trace on a test state.

The last coefficient relative to $Z\Omega/\theta$ is $1/(9z)$, giving invariance under the physical parity $(u,z)\mapsto(-u,-z)$ with common reference scales. Thus one may also average parity translates, using reflected germs in case of completion in $z$. The divergence equation is preserved by this averaging. The two conclusions here are exact **in the completion**. Extending them to the field requires further work.
