# A family of closed residues with exactly the required elliptic integral

**Construction for review at the protected coefficients.** The [log field on the six moving points](cyclic-prym-wave-log-lift.md#a-pencil-at-the-protected-member) has a closedness defect. We first solve the closedness problem on a general level, including the possible corrections. We then join the levels by an elliptic integral. The integral means an identity of rational de Rham classes on a constant elliptic curve after finite base change. It recovers **all 26 target coefficients**. For the three quadratic multipliers it is already an identity of forms with just one double pole on the elliptic curve.

There is an explicit remainder. It comes from a family of weighted sextic surfaces with an additional cubic equation. We identify it with forms on the quartic pair space. The integral itself does not make this remainder exact. Neither the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term) nor the protected certificate is solved here. [Exact replay](cyclic_prym_wave_integral.py). Prepared with OpenAI Codex assistance.

## Closing the field on one level

Use the [log field test and its notation](cyclic-prym-wave-log-lift.md#the-test). Write
$$
 \begin{gathered}
 k=5/7,\quad w=z^2-4,\quad h=1+2k/w,\quad
 U=R+hxt,\qquad L=yU,\qquad
 A=\frac{ak^2w}{w-4ak^2},\\
 q_0=x^6+t^6+y^6-zR^3+kR^2xy+ktRy^3+(k^2/w)x^2t^2y^2,\quad
 q=q_0+A L^2,\\
 \mu=g\,dz\wedge dA,\qquad g=(\partial_A a)/\theta,\quad
 \theta^6=a^4(1+4a)^5(w-4ak^2)^3 .
 \end{gathered}
$$
Use $x,t,y,U$ as spatial coordinates, carrying the derivatives along with the coordinate change. Take a level $c$ algebraic over $\mathbb C(z)$, $b=A-c$, $H=q_0+cL^2$. Here $b$ denotes a parameter, separate from the quadratic on a test line. Thus $q=H+bL^2$ and $\mu=g\,dz\wedge db$. Let $J_5$ be the degree-five part of the spatial Jacobian ring of $q$ as before.

With this $H$, the possible right sides of (1) and (2) of the log field test, **including closedness**, are exactly
$$
       \boxed{\quad b^{1/3}g[P]=[P_*]\quad\text{in }J_5,\qquad
                        P_*\text{ independent of }b .\quad}               \tag{1}
$$
Use arbitrary algebraic coefficients for this statement. The necessity is for general $(z,c,c_z)$, and also for $c=0,1,-k^2 w/(4(w+k^2))$. Sufficiency is universal. The statement about polynomial identities does not require the test line to be good on every exceptional level.

Indeed for $P=P_* b^{-1/3}/g$ take just $W_b=-bP$, $C=-P$. This field preserves $H$, and the closedness condition is
$$
               \big(\tfrac13+b(\partial_b+g_b/g)\big)P=0 .
$$
Adding a spatial gradient multiple $u q$ for a vector field $u$ of degree $-1$ is allowed. Add $Hu$ to $W$ and leave $C$ unchanged. The contribution to the divergence is $uH$, canceled by the change in $WH/H$, since $\operatorname{div}u=0$.

### Why the normalization is required

Subtract a multiple of the spatial Euler field $\mathcal E$ to arrange $WH=0$, adjusting $C$ accordingly. This changes neither the affine form nor its residues. Write $W'$ for the part in the spatial variables and $z$, with $b$ fixed. Coprimality of $H,L$ gives
$$
 \begin{aligned}
       W'H=0,\qquad & W'L=D_2 H+E_5 L,\\
            P+C=2bD_2L,\qquad & W_b=b(C-2E_5).                         \tag{2}
 \end{aligned}
$$
Subscripts on $D_2,E_5$ give spatial weights. The first row comes from comparing $Wq$ and $WH$ and dividing by $L$.

The first row has dimension 13. Four generators are
$$
         W'=H u-\tfrac16(uH)\mathcal E,\quad D_2=uL,\quad E_5=-uH/2
$$
with $u=\partial_y,x\partial_U,t\partial_U,y\partial_U$. Nine are of the form
$$
         V=(uH)v-(vH)u
$$
using $u=\partial_x,\partial_t$ with $v=y\partial_y,U\partial_U,\partial_z$, and using $u=\partial_x$ with $v=x\partial_t,t\partial_t,y\partial_t$. They have $D_2=0$, and $VL=eL$ with $e$ in the span of $H_x,H_t$. For completeness, take homogeneous coefficients in the two equations of degrees 11 and 8, on entries of degrees $6,6,6,7,5,2,5$. This gives a matrix with 295 inputs and 298 outputs. Its rank is at least 282 by reduction at the points below. The displayed 13 solutions have rank 13 there. They solve the equations identically, so the ranks prove the claim on the specified general loci in characteristic zero.

Decompose $W'$ into a lift using $u$ and a combination $V$ of the nine generators. In $V$ allow coefficients depending on $z,b$. Set $Q=P-u q+2e$, so $W_b=-bQ$. Since the spatial divergence of the lift is $-2uH/3$, closedness reduces to
$$
   \left(\tfrac13+b(\partial_b+g_b/g)\right)Q
        =\operatorname{div}_{x,t,y,U,z} V+(g_z/g)V_z-\tfrac43 e .
$$
The right side belongs to the span of $H_x,H_t$. Indeed in the divergence the mixed derivatives cancel, and a derivative of a scalar coefficient contributes only through $V_z$ in this span. The two generators $H_x=q_x$, $H_t=q_t$ are independent of $b$ in the adapted coordinates. Passing to their quotient and multiplying by the integrating factor proves (1), since the algebraic constants of $\partial_b$ are algebraic over $\mathbb C(z)$.

In particular a single such general level with closed residues cannot have a prescribed nonzero target. The targets and the Jacobian have rational coefficients in $A$ over $\overline{\mathbb C(z)}$. At $A=0$, $b^{1/3}g$ has order $-2/3$ or $-1/3$, whereas a nonzero coordinate of a rational class in a rational basis has integral order. This is why we combine levels.

## The elliptic integral

Write
$$
 C_T=1+k^2/w,\qquad \alpha=-k^2/(4C_T),\qquad
                         g^6=\frac{A^{-4}(1-A/\alpha)^{-5}}{k^4 w^3}.
$$
Take a new independent variable $d$ and set
$$
  c=\alpha d(2-d),\qquad v^3=Q=d(A-c),\qquad
  f_1=\frac{d+2}{(1-d)^2},\qquad f_0=f_1-\frac1d .
$$
The smooth projective model of this cubic in $d,v$ is elliptic. With $z,A$ fixed, use the differential in $d$ denoted by $d_{\rm rel}$. A direct identity gives
$$
    \left(f_1-\frac A\alpha f_0\right)\frac{dd}{v}
                 =d_{\rm rel} J,\qquad J=\frac{3Q}{\alpha d(d-1)v}.    \tag{3}
$$
Here $dd$ means the differential of $d$. To normalize the integral, take
$$
 \begin{aligned}
   r_1,r_2 &= 1\pm\sqrt{1-A/\alpha},\qquad
        \delta^3=\frac{r_1r_2}{\alpha(r_2-r_1)^2},\\
   X&=\frac{r_2(d-r_1)}{(r_2-r_1)d},\qquad Y=\frac{\delta v}{d},\qquad
            \nu=dX/Y .
 \end{aligned}
$$
These coordinates identify the cubic with the constant elliptic curve $Y^3=X(X-1)$. Its differential $\nu$ has a single double pole at infinity and no residue. Its class is nonzero, since there is no rational function with a single simple pole there. It represents the opposite character to the holomorphic differential $dX/Y^2$. This is the [elliptic factor of the line test](cyclic-prym-wave-lines.md#the-product-and-the-converse) up to a constant change of variables and scale. Indeed $(2X-1)^2=4Y^3+1$.

Define the normalization $\rho$ by
$$
       \rho g=\frac{\alpha^2(r_2-r_1)\delta}{A(A-\alpha)} .
$$
Its sixth power is $4\alpha^2 k^4 w^3$, independent of $A$. In particular
$$
           \frac{\alpha}{A-\alpha}\frac{dd}{d v}=\rho g\,\nu_{\rm rel},
$$
where the denominator on the left is the product of the variables $d,v$.

Every target of [the velocity table](cyclic-prym-wave-targets.md#the-26-right-sides) has the form $P(A)=P_0+A P_1$ in these coordinates, with $P_i$ independent of $A$. This follows from the affine dependence of $1/(w-4ak^2)$ and $a/(w-4ak^2)$ on $A$. Put
$$
 P_\alpha=P_0+\alpha P_1,\qquad
                         P_d=f_0 P_0+\alpha f_1 P_1 .
$$
Then
$$
 \boxed{\quad P_d\frac{dd}{\rho v}
       = g P(A)\,\nu_{\rm rel}
        -\frac{\alpha}{(A-\alpha)\rho}P_\alpha\,d_{\rm rel}J .\quad}  \tag{4}
$$
Thus two simple rational kernels on one cubic give every required coefficient.

## From the integral to moving intersections

Use the original test line with parameters $s,z,A$, writing $B(t)^3=q(x,t,1,R(t))$, $x=st+c_{\rm line}$. For a weight-five input $P$, denote by $S(P)$ the scalar $-\dot R_2/(3B_2^2)$ of [the line variation](cyclic-prym-wave-lines.md#the-seven-equations). It is linear over the coefficient field, using the same line independent of $d$. Let $\Lambda=ds\wedge dz\wedge dA$. Over the product with the elliptic curve, after the indicated finite extension, (4) proves an identity of **absolute** forms
$$
 \frac{S(P_d)}{\rho v}\Lambda\wedge dd
   =\Omega_P\wedge\nu+
     d_{\rm abs}\left(
       \frac{\alpha}{(A-\alpha)\rho}S(P_\alpha)J\,\Lambda\right).        \tag{5}
$$
All terms in the derivative with a repeated base differential vanish, including those coming from the motion of the line. Thus exactness of the left side in the function field is equivalent to the protected certificate, by normalized trace and the line test.

The left side of (5) is also a sum of evaluations of **closed residues**. At fixed $d$ use $H=q_0+cL^2$, input $P_d$ and volume factor $1/(\rho v)$ in place of $g$. Equation (1) holds since $v^3=d b$. Use the elementary $W_b=-bP_d$. The moving sum is over all six roots of $H$ on the line. Simplicity and avoidance of $BR=0$ hold generically since the level is general and level 1 works at both line seeds. With $y=1$ and $R$ again the original spatial coordinate, the residue with $dd$ appended on the right is
$$
          -\frac{(A-c)P_d}{3B^2\rho v}\,
                         \frac{dx\wedge dt\wedge dz\wedge dd}{H_R}.     \tag{6}
$$
One obtains this by taking $dH/H$ on the left before evaluating. The formula uses $H_R\ne0$ on a dense chart. At a point needing a different chart use the intrinsic residue. Summing (6) evaluated at the moving points gives (5) by [the evaluation formula](cyclic-prym-wave-log-lift.md#evaluation-by-moving-points).

There is a useful simplification of (6). Choose $\lambda=2\alpha/k$ and consistent roots with $\lambda^{1/3}/\rho=1/(k\sqrt w)$. This is possible by sixth powers and the choices of cube and square roots. On $H=0$ set $T=\lambda^{1/3}v L/B$. Then
$$
       T^3=\lambda d L,\qquad
       G=q_0+k L T^3+C_T T^6=0 .
$$
Indeed $B^3=(A-c)L^2$ there, and substituting the cubic relation into $G$ gives $H$. This is the [quartic pair equation](cyclic-prym-pairs.md#a-varying-pair) in the present chart, with $j+1/j=z$ obtained from $\sqrt w$. Equation (6) is the pullback of
$$
             -\frac{P_d}{3k\sqrt w\,T L}\,
                         \frac{dx\wedge dt\wedge dz\wedge dd}{H_R}.      \tag{7}
$$
In particular there is no dependence on $A$ in this residue. At fixed $d$ it comes from a top form in three variables, explaining closedness. For $d$ varying, one still has to account for its differential and its poles.

### Three targets with no correction

Take $M=R,tx,ty$ in weighted notation and the corresponding original [quadratic multipliers](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates). In record coordinates $u_0,v_0,T,x_0,y,w_0$ take $M_{\rm orig}=u_0w_0,v_0 x_0,v_0 y$, respectively. Use the protected negative combinations
$$
             N=T M_{\rm orig}\big(2T^3+k(u_0^3+u_0yw_0+v_0x_0y)\big).
$$
The velocity table gives
$$
                  P(A)=kML(1-A/\alpha).
$$
Hence $P_\alpha=0$ and $P_d=-kML/d$. The term at $d=1$ is absent and (5) is an equality with $\Omega_P\wedge\nu$ itself. The remaining form (7) is just
$$
               \boxed{\qquad \frac{M}{3d\sqrt w\,T}
                       \frac{dx\wedge dt\wedge dz\wedge dd}{H_R}.\qquad}   \tag{8}
$$
This also follows directly from the simple residue multiplier $M/T^2$ on $G=0$, since $\partial_d T=T/(3d)$ at fixed space and $z$.

At general fixed $z,d$ the surface is the weighted complete intersection $H=0$, $T^3=\lambda d L$. Up to base scalars the spatial two-form in (8) is a holomorphic adjunction form with numerator $M T$ of weight three. Here is a check of extension. The surface $H=0$ in weights $1,1,1,2$ is smooth generically and avoids the vertex by the diagonal specialization modulo five with $c$ independent. The parameter $c$ is transcendental over $\mathbb C(z)$ for variable $d$. Use $c=0,z=1$ for that reduction. The branch curves on the surface are $y=0$ and $U=0$. The first is smooth by $x^6+t^6-zR^3$, and the second is the smooth plane section of [the compact calculation](cyclic-prym-wave-compact.md#away-from-d0-and-zinfty). Their intersections are transverse by the binary form $x^6+t^6+zh^3 x^3t^3$ with distinct roots for general $z$. Thus only rational double points of local form $T^3=ab$ arise, and regular canonical sections extend. Adjunction gives degree $6+3-(1+1+1+2+1)=3$. The denominator on the chart is $3T^2 H_R$. Holomorphicity on the surface does not imply closedness in all four variables of an extension of this two-form.

## Verification and next step

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_log_lift wave_integral; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The rank computation uses $z=8,3$ modulo 1009 and the levels $1,0,\alpha$ with their derivatives, plus $(c,c_z)=(9,15)$ for the general case. The integral and scale identities are rational checks, as are the 26 coefficient tests and three identities $P_\alpha=0$. The residue and correspondence arguments need review.

The remaining step is to deal with the moving contributions in (7), for example for just one of (8). The family accomplishes the required elliptic projection with closed inputs, but the integral of closed inputs need not vanish. A question for a construction is whether the last two-form can be completed or combined with others into products of **absolutely** closed two-forms.
