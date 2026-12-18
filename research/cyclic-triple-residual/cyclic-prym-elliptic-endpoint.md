# An elliptic addition law for moving endpoints

**Update.** The [point and line calculation](cyclic-prym-flag.md) rules out a single algebraic solution of (7) with the polynomial branches and open conditions used here. It also explains why the [transverse condition](cyclic-prym-transverse.md) already precludes a protected geometric trace from (3) on its own marking. The analytic and finite-order constructions below remain valid.

**Construction at the protected coefficients, for review.** The leading coefficients of the [two interpolants](cyclic-prym-four-lifts.md#the-two-directions) give a point of a **fixed elliptic curve**. Its invariant differential is exactly the differential needed for the [potential construction](cyclic-prym-potential.md#an-arbitrary-endpoint). This gives the following results.

1. Two distinct moving positions with two sheets each give closed holomorphic weights. Elliptic inversion cancels the unwanted coefficient and the remaining scalar is nonzero at an explicit sample. This is a statement before reduction and trace.
2. A generating function on the elliptic curve times a plane allows much more general motion. An additional pair of **exact** weights suffices for cancellation. One algebraic solution of (7) below would suffice for the certificate.
3. The generating function equation is locally equivalent on an open chart to a linear equation. There is a local analytic solution for the **protected** scalar, and for every finite order we can construct algebraic moving positions and weights matching all eight raw coefficients to that order. The cancellation of the unwanted coefficient is exact at every cutoff.

The last construction uses different algebraic functions for different orders. Neither the local solution nor the finite approximations prove algebraicity at all orders, nonvanishing after the physical trace or a protected certificate. The method gives a sufficient construction in the [triangle test (9)](cyclic-prym-triangle.md#two-unrestricted-equations), which includes the full compact correction and moving terms of the [wave problem (8)](cyclic-prym-wave.md#the-moving-term) through their common certificate criterion. Prepared with OpenAI Codex assistance.

## The elliptic point

Use the triangle variables over characteristic zero, with $k=5/7$,
$$
 R=\partial_r,\quad S=\partial_s,\quad D=\partial_e,\quad
 N=R+\tfrac k2 S,\quad C=N+\tfrac r2D,\quad
 m=s-kr/2,\quad \Omega=dr\wedge ds\wedge de .
$$
At a position $t_i$ take
$$
  L_i=r+kt_i,\quad M_i=e+st_i+t_i^2+t_i^{-2},\quad
  p_i=4M_i,\quad q_i=p_i-L_i^2 .
$$
Temporarily omit the index and take $L,M$ as independent at fixed position. Let $G$ be a monic cubic in $u$, with coefficients allowed to depend on the position. Solve
$$
 \begin{aligned}
    B^2&=(u-p)G+(u-q)A^3,\\
    A&=x(u-p)+\eta^2,\qquad
    B=y(u-p)^2+l(u-p)+L\eta^3.                                         \tag{1}
 \end{aligned}
$$
This normalization at $p$ uses $\eta=B(p)/(L A(p))$. The top equation is $y^2=1+x^3$, defining an elliptic point $P=(x,y)$ with origin at infinity. Use the ordinary open where the interpolation and divisions are defined and the coefficients vary étale locally. Put $J=A/B$ and
$$
  U=2L J(q),\qquad V=4(J(p)-J(q)),\qquad Y=U+\tfrac L2 V=2/\eta .
$$
Then, at fixed position,
$$
               U\,dL+V\,dM=J(p)\,dp-J(q)\,dq
                    =3\,dx/y .                                        \tag{2}
$$
Indeed take the leading coefficient of [the interpolation derivative (6)](cyclic-prym-four-lifts.md#the-calculation-of-the-trace). At the roots of $B$ differentiation gives $3\,dA/A=-dp/(u-p)+dq/(u-q)$, which yields the asserted coefficient by linear interpolation. The period equations there give $U_M=V_L,\ U_L+L V_L/2+V/3=0$. In particular $Y_L=V/6$.

For each root $z$ of $z^2+Lz+M=0$ take the marked point with $h^3=z$ at this position, with weight
$$
              \left(-U\,dh+\frac{V}{6h^2}dM\right)\wedge dt_i .          \tag{3}
$$
The weights are closed by the two differential identities. They are holomorphic on smooth projective models if the roots of $G$ are polynomials of degree twelve in the position with the disjoint simple crossings and leading conditions of [the four-lift construction](cyclic-prym-four-lifts.md#a-compact-surface-and-polynomial-weights). Indeed (3) is a sum of pullbacks of the indicated holomorphic surface form up to a common scalar. A constant rescaling of $u$ uses the same assertion.

The sum of the two terms of [the moving-point polynomial (6)](cyclic-prym-triangle.md#a-polynomial-for-a-moving-point) with (3), divided by $aT\Omega$, is
$$
         \mathsf A_i+T^3\mathsf B_i,\qquad
         \mathsf A_i=-Y_i R t_i,\qquad
         \mathsf B_i=Y_i D t_i-V_i C t_i .                             \tag{4}
$$
This uses the weight on its own marked sheet in both cases. By (2),
$\mathsf B_i\Omega=-dm\wedge P_i^*(3\,dx/y)\wedge dt_i$.

## Two positions with opposite elliptic points

Take $t_1=t,t_2=t+1$, and $G_1(u)=G(t,u),\ G_2(u)=9^3G(t,u/9)$. Impose $P_2=-P_1$. The invariant differential is additive, so $\mathsf B_1+\mathsf B_2=0$.

Here is an ordinary solution at which both summands are nonzero and the scalar survives. Take
$$
     (r_0,s_0,e_0)=(-5/14,1,-83/32),\qquad t=1,\qquad
     G(1,u)=u^3-\frac{2311}{392}u^2+\frac{4413}{448}u-\frac{127125}{25088}.
$$
Take general degree-twelve roots $\lambda_j(t)$ of $G(t,u)$ with the three specified initial values and
$\lambda_j(t)=\lambda_j(1)+O((t-1)^7)$. The open crossing conditions are attainable. For example use $\lambda_j(1)+c_j(t-1)^{12}$ with general distinct nonzero $c_j$. The six required ratios for the zeros and differences can be made pairwise distinct. Use the two rows
$$
    (x_i,y_i,l_i,\eta_i)=(2,3,2,1),\quad (2,-3,-18,-3).
$$
The [replay](cyclic_prym_elliptic_endpoint.py) checks the polynomial equations, ordinary roots and interpolation conditions over $\mathbb Q$ and the two invertible four-variable linearizations by reduction.

Write $H$ locally for an additive elliptic coordinate of $P=P_1+P_2$, with differential $3\,dx/y$ and value zero at the origin. Throughout this calculation $H$ is a function of $(r,s,e,t)$ before imposing the relation $H=0$. At the sample its $t$ derivative is nonzero, by summing
$k U_i+(s+2t_i-2/t_i^3)V_i$. The branch given by the implicit function theorem is algebraic since the condition on $P$ is algebraic. We obtain
$$
 \begin{aligned}
      dt&=(4088\,dr-11564\,ds-13216\,de)/4101,\\
      (\mathsf B_1,\mathsf B_2)&=(-6608,6608)/4101,\qquad
      \mathsf A_1+\mathsf A_2=-16352/12303.                            \tag{5}
 \end{aligned}
$$
Both $(L_i,M_i,t)$ are systems of local coordinates by the displayed derivative. In particular the formulas use genuinely moving positions. The scalar in (5) is an example output. We next use a different choice of $t$ to fit the protected scalar.

## An algebraic generating function

Keep the two positions and the same choice of $G$, allowing $P$ to move. Take any algebraic function $W$ of $r,s,P$, allowing finite covers. A subscript $H$ on $W$ means the derivative by the invariant differential. When $N$ acts on $W$ it holds $P$ fixed. Impose
$$
                   t=W_H,\qquad w=NW,                                \tag{6}
$$
with evaluation at the point $P(r,s,e,t)$. Use any branch over the shape field on which the data are defined. At the third position $w$ use the two weights (3) with $U=1,V=0$ there. These are the exact forms $-dh\wedge dw$, with their own marked cube roots.

The total $\mathsf B$ vanishes identically. In fact let $H_*$ be the elliptic coordinate after substituting the moving $t$. By (2),
$$
 \sum_{i=1}^2 \mathsf B_i=(N H_*)D t-(D H_*) N t
              =-(D H_*)(N W_H)=-D w.
$$
The third position adds $D w$. The total scalar in (4) is therefore the left side of the single sufficient equation
$$
          \boxed{\displaystyle
            -(Y_1+Y_2)R t-R w=\rho,\qquad
           \rho=\frac{x_{\rm sp}^3}{k^2 v b\, e_v}.}                  \tag{7}
$$
Here $b=(r-s)/k,\ c=s/k,\ x_{\rm sp}=c/(vb)$ and $e_v$ differentiates
$$
             e=v^6+x_{\rm sp}^6+b^6+k(x_{\rm sp} b+v b^3)
$$
at fixed $b,c$. This is [the protected density](cyclic-prym-triangle.md#shape-variables). All equations through (7) for $W$ and the marked points can be used algebraically, with no choice of elliptic logarithm required.

## Linear equation and inverse

Now work locally analytically. Put
$$
      \mathcal Q^*=C R+D/3=R C-D/6,\qquad
      J_0(r,s,e,t)=\int_1^t H(r,s,e,\tau)\,d\tau .
$$
At fixed $t$ we have $CH=Y_1+Y_2$, $DH=V_1+V_2$ by (2). Thus
$\mathcal Q^* H=0$ by $Y_L=V/6$. Set
$$
                \Phi=W(r,s,P)-t H_*+J_0(r,s,e,t) .
$$
In differentiating $\Phi$, the variations of $H_*$ and the endpoint cancel by (6). In particular
$$
        D\Phi=(J_0)_e,\qquad C\Phi=w+(C J_0)_{\text{fixed }t},\qquad
        -\mathcal Q^*\Phi=-R w-(Y_1+Y_2)R t,                            \tag{8}
$$
where the derivatives of $J_0$ on the right hold the upper limit fixed. Consequently varying $W$ with the rest of the construction fixed changes the output infinitesimally by $-\mathcal Q^*$ applied to the variation of $W$ evaluated at the moving point. This is an identity about derivatives. The function $\Phi$ itself need not be algebraic even for algebraic $W$.

Conversely, given $\Phi$ solve
$$
                  D\Phi=(J_0)_e(r,s,e,t)
$$
for $t$, wherever $H_e\ne0$. Provided $D H_*\ne0$, use $r,s,H_*$ as coordinates and recover $W=\Phi+tH_*-J_0$. Differentiation gives $W_H=t$ and (8). At our sample $H_e=-26432/3477$. We can prescribe $t=1$, $dt=dr+ds$, $w=3$ there. In fact require
$$
        D\Phi=0,\quad d(D\Phi)=H_e(dr+ds),\quad C\Phi=3
$$
at the sample. These give the required values by (8) and inversion, with $D H_*=H_e$. They involve only the Cauchy data on $r=r_0$ for the noncharacteristic equation $-\mathcal Q^*\Phi=\rho$, whose coefficient of $\partial_r^2$ is $-1$. These data can be chosen polynomial. At the sample the cleared spatial equation has twelve distinct nonzero roots, as checked over $\mathbb Q$. Thus on every such branch an analytic solution exists by Cauchy–Kowalevski. The chosen first derivatives give $dL_i\wedge dM_i\wedge dt\ne0$ for both positions. The third position moves as well since $D w=(1+k/2)H_e\ne0$. The point quadratics and the triangle curve are ordinary at the sample.

## Every finite order

Use the algebraic coordinate $z=-6x/y$ at the elliptic origin. Then $dz/dH=1+O(z^6)$ by the elliptic equation. In the preceding construction $W_{HH}=0$ at the sample since $D t=0$ and $D H_*\ne0$. Hence the $t$ equation in (6) has invertible linearization. For any $n\ge0$ replace the analytic $W$ in $r-r_0,s-s_0,z$ by its Taylor polynomial through degree $n+2$. The resulting branches of (6) and (1) are algebraic. The first derivatives of $W$ agree through order $n+1$, so the implicit $t$ and $w$ agree to that order, and the output agrees through order $n$. The cancellation of $\mathsf B$ is algebraic and exact. With algebraic choices of the branch polynomials and the initial Cauchy data all Taylor coefficients here can be taken algebraic, by the formal recursions and the normalized elliptic differential.

There is also a direct recursion avoiding integration of periods. Write $R_0=r-r_0,S_0=s-s_0,E_0=e-e_0$. Start with
$$
                   W=z+(R_0+S_0)z+3R_0 .
$$
This fixes the desired first derivatives of $t$. Correct the constant error by a multiple of $R_0^2$. For an error starting in degree $d\ge1$ add a homogeneous polynomial of degree $d+2$ to $W$. By (8) the change in output at degree $d$ is
$$
              -\partial_{R_0}
                   (\partial_{R_0}+\tfrac k2\partial_{S_0}
                                      +\tfrac{r_0}2\partial_{E_0})
$$
on the added polynomial with $z$ replaced by its linear part on the moving branch. The linear substitution is invertible since $D H_*\ne0$. It stays fixed along the variation since the added term has order at least three. Thus this infinitesimal formula gives the whole change at that degree. Integrating the two constant directions on polynomials and inverting the substitution produces the correction.

## Verification and limitation

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_elliptic_endpoint.py"
~~~

Use Python 3.10 or later, SymPy and python-flint (tested with 0.9.0). The program first checks the raw polynomial rule, then (5). For $n=4$ it computes the implicit branches by lifting the four polynomial equations at each position and using the elliptic group law at their sum. The chosen branch coefficients of $G$ are constant through degree six. The use of $W_z$ for $W_H$ is valid through degree five. It tests (4) and (7) independently of the linear correction formula. Expect all 35 coefficients with constants 435 and 748 at primes 1009 and 1013, respectively. These modular tests illustrate the construction. The characteristic-zero argument is the local inversion and Taylor calculation above.

The main question is global. Local approximation gives no control over conjugates away from the chosen branch. The [point and line test](cyclic-prym-flag.md) gives an obstruction to algebraicity here and a rule for changing the branches. The full compact correction and other moving weights remain available.
