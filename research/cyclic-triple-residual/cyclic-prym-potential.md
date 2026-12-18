# Two moving sheets and the boundary of a quadratic adjoint

**Construction for review.** Use the [triangle calculation](cyclic-prym-triangle.md) at the protected coefficient. A two-variable linear equation supplies closed weights at **any** moving position. Out of the eight polynomial coefficients only two remain. A generating function couples different positions and can cancel one of these coefficients across the positions. Another way to proceed is to apply the full adjoints.

The two surviving terms together give the boundary term of a particular quadratic adjoint on an integral with moving endpoint. Only derivatives of the potential need be algebraic. The [period construction](cyclic-prym-compact-periods.md) uses this freedom to obtain holomorphic weights. The protected certificate remains open. This note and the [replay](cyclic_prym_potential.py) were prepared with OpenAI Codex assistance.

## An arbitrary endpoint

Use the notation of (1)–(2) of the triangle calculation, at $d=1$. In particular $R,S,D$ differentiate in $r,s,e$ and $\Omega=dr\wedge ds\wedge de$. Put
$$
 C=R+\tfrac k2 S+\tfrac r2 D,\qquad
 L=r+kt,\qquad M=e+st+t^2+t^{-2},\qquad m=s-kr/2 .
$$
Here $t$ is any nonzero algebraic position. Write $Z,W$ for the roots of $z^2+Lz+M=0$, distinct and nonzero, and use $h_i^3=z_i$ for $z_1=Z,z_2=W$.

Start with $L,M,t$ independent. Use algebraic functions $U,V$ satisfying
$$
     U_M=V_L,\qquad U_L+\tfrac L2 V_L+\tfrac13 V=0,
     \qquad Y=U+\tfrac L2 V .                                          \tag{1}
$$
Locally write $U=H_L,\ V=H_M$. This is the [Euler–Poisson–Darboux equation](cyclic-prym-ladder.md#the-raising-identity) with $\mu=1/3$. Allow arbitrary dependence on $t$. Pull the data back to the moving position where defined. Use the weights
$$
       \boxed{\qquad
        \sigma_i=\left(-U\,dh_i+\frac{V}{6h_i^2}\,dM\right)\wedge dt .
       \qquad}                                                          \tag{2}
$$
They are closed. Indeed in the first factor take the exterior derivative at fixed $t$ and multiply its $dL\wedge dM$ coefficient by $3h_i^2(2z_i+L)$. This gives $U_L-z_i U_M+(2z_i+L)V_L/2+V/3=0$.

Using the polynomial $\Theta$ from (6) there gives the identity
$$
 \boxed{
    \sum_i\Theta(t,h_i)\wedge\sigma_i
              =aT\big(A+T^3 B\big)\Omega,\qquad
      A=-Y R t,\qquad B=Y D t-V C t .
 }                                                                         \tag{3}
$$
In particular $B\Omega=-dm\wedge dH\wedge dt$.

Here is a check. Write $\iota_{\delta_i}\Omega=3h_i^2\sigma_i$. With $G_i=L+z_i$ put $P=\sum\delta_i,\ Q=\sum G_i\delta_i$. Then
$$
            \iota_P\Omega=dH\wedge dt,\qquad
            \iota_Q\Omega=Y\,dM\wedge dt .
$$
Every $\delta_i$ kills $t$. By closedness, $0=\operatorname{div}P=(2/3)\sum\delta_i(z_i)/z_i$. Also $Q(M)=0$ and $M=-z_i G_i$, so $2\sum\delta_i(z_i)=-P(r)$. Substitution into the triangle formula leaves precisely $-Q(s)$ and $kP(r)/2-P(s)$, giving (3). The cancellation includes all terms from differentiation of the roots.

## Keeping the adjoints

Use the simple-pole class $\psi=\operatorname{Res}(da\wedge dT/F)$, so $\phi=-D\psi$ and $T^3$ inserted in the numerator of $\phi$ gives $-R\psi$. In the quotient by compact connection derivatives (3) therefore gives $(D A+R B)\psi$. In particular a sufficient test for the [protected problem](../../data/cyclic-triple-residual/instance.rec) is
$$
             D\rho-\sum (D A+R B)\in\mathcal I_1 .                        \tag{4}
$$
Here $\mathcal I_1$ is the sum of the six adjoint images from (5) in the triangle note with just one change. In eliminating $Z=\partial_d$ use $2/3$ in place of $8/3$ in the Euler constant. This is because $\psi$ scales with weight $-2/3$. The other two Euler identities and monomial comparisons are unchanged, so the same symbol proof applies. The simple-pole jets from (4) there are independent already at pole three, checked by rank 36 in the replay. Thus $\mathcal I_1$ accounts for the **whole** compact correction. One may also add arbitrary other moving terms computed by (6) there and reduced in the simple-pole jets. With all such terms the test is equivalent. In particular no restriction of the [original wave problem](cyclic-prym-wave.md#the-moving-term) to quadratic operators is assumed.

One of the six annihilators, divided by two, and its adjoint are
$$
       \mathcal Q=C R+D/6,\qquad \mathcal Q^*=C R+D/3 ,
$$
using $[R,C]=D/2$. In the coordinates $x_0=r-2s/k,\ y_0=2s/k,\ z_0=2e-2s^2/k^2$ one has $R=\partial_{x_0},\ C=\partial_{y_0}+x_0\partial_{z_0},\ D=2\partial_{z_0}$.

Evaluate $V$ first with $t$ replaced everywhere by an independent $\tau$. This gives $\widehat V(r,s,e,\tau)$ with $\mathcal Q^*\widehat V=0$, by differentiating (1) in $M$. On an analytic chart integrate from a fixed regular value to the moving endpoint $t$. Then
$$
 D A+R B=-\mathcal Q^*\int^t \widehat V(r,s,e,\tau)\,d\tau .                  \tag{5}
$$
Indeed the boundary of the operator on the right before the minus sign is
$$
 V(C R t+D t/3)+V_L C t+
     (V_L+L V_M/2) R t+\widehat V_\tau(R t)(C t).
$$
Differentiating (3) gives its negative, since $Y_L=V/6$. Only the displayed algebraic boundary is used in (4). **No algebraic primitive in $\tau$ is required.** For example $H=M-L^2/6$ gives $V=1$ and recovers the entire first adjoint image.

## Coupling different positions

In (3) take several independent choices of $H_i,t_i$, now indexing positions. To kill $\sum B_i$, it is enough to have
$$
       H_i=\partial_{t_i}\mathcal W(t_1,\ldots,t_N,m) .
$$
Impose these equations after taking the indicated derivatives. Indeed the mixed second derivatives of $\mathcal W$ are symmetric. More generally any relation with $\sum dH_i\wedge dt_i=0$ at fixed $m$ works. One would then like $\sum A_i=\rho$, or the weaker (4).

For example $H=Z^{2/3}$ solves (1) with $Y=-1/(3h_1)$. Use $H/t$ at both positions and $\mathcal W=t_1t_2$. Thus the two selected cube roots can be taken equal to $h$, with $t_1 t_2=h^2$. The two positions come from the same quartic, as in the [quartic incidence](cyclic-quartic-pairs.md#the-six-pairs). Explicitly take
$$
 P=-\frac{s+k h^3}{1-h^{-4}},\qquad
 e=-r h^3-h^6+h^2+h^{-2}-P^2/h^4,\qquad
 t_i^2-P t_i+h^2=0 .
$$
This is a finite extension of the shape field, since the expression for $e$ is nonconstant in $h$. These equations give $F(t_i,h)=0$ by factoring the quartic in $a$. Each $B_i$ is nonzero since $dm,dh,dt_i$ are independent, by solving for $s$ and then $r$. The sum has
$$
      \sum B_i=0,\qquad
      \sum A_i=\frac{R\log(t_1t_2)}{3h}
                =\frac{2 h}{3e_h}=\tfrac13 D(h^2).
$$
Here $e_h$ holds $r,s$ fixed. Compare $\rho=D(-c^3/(3 k^2 b^4 v^3))$ in the actual problem. This example has a different scalar.

The two-sheet weights at one position for $H=Z^{2/3}/t$ are
$$
 \tfrac19 d\log(Z(Z-W))\wedge d\log t,\qquad
               \frac{d\xi}{3(1-\xi^3)}\wedge d\log t,\quad \xi=h_2/h_1.
$$
In the example the first weight is non-exact. In the coordinates $h,t_i,r$ take the residue at $2h^3+r+k t_i=0$, giving a nonzero multiple of $d\log t_i$. Further finite extensions preserve non-exactness by trace. Both formulas are logarithmic so the [weight obstruction](cyclic-prym-wave-trace.md) applies to using just these forms for a compact contribution. This motivates using [varying holomorphic weights](cyclic-prym-compact-periods.md).

## Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_potential.py
~~~

Use Python 3.10 or later with SymPy. The replay imports the triangle replay. It checks the polynomial identity, boundary calculation, jet rank and quartic example. The equivalences and use of cohomology are for review.
