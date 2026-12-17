# Two-point cancellation and its first integrals

Use the [nine derivatives](cyclic-prym-wave.md) of the normalized pair equation. Consider two moving poles whose second-order terms cancel before integration by parts. There is exactly **one common line** in the second-order coefficients at two distinct ordinary nonzero positions, if the velocities are initially free. We give first-order equations for using it, two first integrals and an obstruction to a direct match to the source. The calculation suggests using the adjoints as well, or keeping second derivatives. These are results for review. No protected primitive is claimed. Prepared with OpenAI Codex assistance.

## A system for two points

Write $A,B,C$ for $\alpha,\beta,\gamma$ in the wave calculation, and keep $K,p,\phi,Y_t,M,\Omega,\mathcal I$ from there. In particular $M$ is the **coefficient** in (2) of that note. All divergences below use $\Omega=dA\wedge dB\wedge dC$. For $t\in K$ with $t p(t)\ne0$ put
$$
 \begin{aligned}
 X_0&=-\tfrac{2A}{3}\partial_B-\tfrac B3\partial_C,
 &E&=3B\partial_B+4C\partial_C,\\
 \ell&=4A^2/3+3Bt,&m&=2AB/3+4Ct,\\
 X_t&=t\partial_A+X_0,& Z_t&=t\ell\,\partial_B+(6+tm)\partial_C
                  =6\partial_C-2AtX_0+t^2 E.
 \end{aligned}
$$
Choose a pair of functions $\lambda,\mu$ for each point. Require
$$
      V=\lambda Z_t+\mu X_t,\qquad
      V(t)=\lambda t^3,\qquad \operatorname{div}V=2\lambda t^2 .          \tag{1}
$$
For two distinct points take $\lambda_1=\lambda$, $\lambda_2=-\lambda$. Their sum of moving terms in (8) of the wave calculation is
$$
                 S=\partial_A(\mu_1+\mu_2)
                             +(E+6)\big(\lambda(t_1-t_2)\big).           \tag{2}
$$
Thus $M-S\in\mathcal I$ would suffice for a certificate. We show below that $M=S$ alone is impossible. This last obstruction works for any number of points satisfying (1) with $\sum\lambda_i=0$, even allowing the scalar wave operator.

Here is how to produce solutions of (1). Regard $t$ temporarily as independent, and use the cubic covariants $I,J$ of (1) in the wave calculation. Set
$$
             U=I(t)/t^4,\qquad W=J(t)/t^6 .
$$
Both $X_t$ and $Z_t+t^3\partial_t$ annihilate $U,W$. Their bracket in this order is $-t^2X_t$. In particular $p(t)/t^{12}=(4U^3-W^2)/27$ is preserved. Once $t$ is a function of the parameters, (1) gives $V(Y_t)=2\lambda t^2Y_t$ and $\operatorname{div}(V/Y_t)=0$. Thus $b=V/Y_t$ is admissible in the earlier formula (7).

For an arbitrary such position $t$, take
$$
 \lambda=f\,\frac{X_t(t)}{t^9},\qquad
 \mu=f\,\frac{t^3-Z_t(t)}{t^9},                                       \tag{3}
$$
where $f$ is any algebraic function of $U,W$. Indeed
$$
         \iota_{V/Y_t}\Omega=\frac{f}{81(Y_t/t^2)}\,dU\wedge dW
$$
by the chain rule. This is closed and the velocity equation is immediate. Where $dU,dW$ are independent this also parametrizes every solution. The field $V$ kills $U,W$, so the left side is proportional to the displayed wedge. Closedness makes the coefficient algebraic over the two independent functions by the differential criterion in characteristic zero.

For example with $f=1$ and both points depending on $B$ alone, take $t_1^{-8}+t_2^{-8}$ constant. This cancels the two values of $\lambda$. Taking $t_1=B$, $t_2=(1-B^{-8})^{-1/8}$ realizes nonzero opposite values. These particular residues are exact on the point fields. Indeed on the surface with coordinates $U,W$ the two-form $dU\wedge dW/(4U^3-W^2)^{1/6}$ is exact by contraction with the Euler field of weights two and three, since its weight is four. Exact residue forms do not yield a new class in (8). One can see this by wedging a primitive of the residue with the logarithmic lift $Y_t\,d(v-t)/((v-t)Y)$ and taking the exterior derivative to remove that residue from the input. Nonconstant algebraic $f$ remain available.

## The common direction

Write $p_i=\partial_i p$ and $p'=dp/dv$. Work with numerator polynomials of degree at most twelve, representing $g\phi/p$. Put
$$
 E_i=6(v^i)'p-v^i p'\quad(0\le i\le 2),\qquad
 \mathcal B=\langle p,p_A,p_B,p_C,E_0,E_1,E_2,H\rangle_K ,
$$
where $H=I(2IJ'-3I'J)$. Modulo $\mathcal B$ we keep just the five second derivatives in the nine-dimensional basis. Indeed the $E_i$ are the exact columns, $H$ gives the elliptic line, and the first four give the constant and first derivatives. These eight columns are independent by the wave calculation and the pole orders.

For an isolated pole initially treat $V=(V_A,V_B,V_C)=Y_t b$ and $\dot t$ as four independent scalars. Formula (7) of the wave calculation gives its numerator $g$ by
$$
 6(v-t)g=c p-V_Ap_A-V_Bp_B-V_Cp_C-\dot t\,p',\qquad
 c=\frac{V_Ap_A(t)+V_Bp_B(t)+V_Cp_C(t)+\dot t\,p'(t)}{p(t)}.
$$
Thus $[g]$ in the five-dimensional quotient can occur precisely when
$$
      (v-t)g\in\mathcal W_t=
                    \langle p,p_A,p_B,p_C,p'\rangle+(v-t)\mathcal B.
$$

In fact $\mathcal W_t$ is the same twelve-dimensional space $\mathcal W$ for every nonzero $t$. A basis in degree at most thirteen is
$$
     p,\ p_A,\ p_B,\ p_C,\ p',\ vE_0,\ vE_1,\ vE_2,\
                          vp_B,\ vp_C,\ vp,\ H .                          \tag{4}
$$
Use $3vp_A=2A p_B+B p_C$, $vE_0=E_1-6p$, $vE_1=E_2-6vp$. These give the first eleven basis elements before adjoining $(v-t)H$. The polynomial $4AvH$ is the combination of the first eleven with coefficients
$$
 (648A^2,-54(4A^3+27),-540AB,-216B^2,0,54A^2,81B,0,
                 -81(8AC+3B^2),-324BC,486B).
$$
Thus $(v-t)H$ supplies $H$. The first twelve rows in ascending powers of $v$ in (4) have determinant $689$ modulo 1009 at $(A,B,C)=(1,2,3)$. These identities and minors are checked in the [replay](cyclic_prym_wave_poles.py).

For distinct positions a common class is therefore a polynomial $g$ with $g,vg\in\mathcal W$, modulo $\mathcal B$. Modulo $\mathcal B$, an element of $\mathcal W$ of degree at most twelve is spanned by $vE_2,vp_B,vp_C$. Indeed $vp$ is the only term of degree thirteen in (4). Multiplication by $v$ imposes two independent conditions on this triple since adjoining $v^2E_2,v^2p_B$ to (4) gives determinant $180$ at the same specialization. A generator of the resulting line is
$$
        R=v(3B p_B+4C p_C),\qquad
        vR=-6p_C+vE_2-(4A^2/3)vp_B-(2AB/3)vp_C .
$$

## Returning to actual velocities

At a single nonzero point the kernel of the map from the four free scalars to the five-dimensional quotient has dimension one. Indeed there are thirteen columns in the definition of $\mathcal W_t$ and their rank is twelve. The position evaluation determines $c$ and the eight columns of $\mathcal B$ are independent. The kernel is the choice $(X_t,0)$, giving $g=-p_A/6$.

To lift the common line put $L=E_2-\ell p_B-m p_C$. Direct expansion gives
$$
  (v-t)\left(R-L-t(E_1+6p)-t^2E_0\right)
                   =12t^2p-t\ell p_B-(6+tm)p_C-t^3p' .                 \tag{5}
$$
Thus the other lift is $(Z_t,t^3)$ with numerator equal to the parenthesis divided by six. All possibilities with two opposite second-order contributions now have the form used in (1). Restoring $\dot t=V(t)$ and closedness gives exactly the two displayed conditions there. The elliptic component does not need a correction in (5). After cancellation the combined relative class is
$$
            -\sum_i
              \big(\mu_i\partial_A+\lambda_i\ell_i\partial_B+
                   \lambda_i m_i\partial_C+\lambda_i t_i\big)[\phi] .
$$
Integration by parts gives (2), or the same expression with sums on $\mu_i$ and $\lambda_i t_i$. This derivation concerns cancellation **before** taking adjoints. It imposes no restriction on poles of the adjoint inputs.

## Why the third-order operators matter

For each (1) take the divergence of $V/t$. The result is $\lambda t$. Hence the scalar of (2) also equals
$$
             S=-X_0\left(\sum_i\mu_i/t_i\right)
                       -6\partial_C\left(\sum_i\lambda_i/t_i\right),
$$
using $\sum_i\lambda_i=0$. Both operators on the right have zero divergence and annihilate $A$. Thus if $M=S+(\partial_A\partial_C-\partial_B^2)G$, the three-form $AM\Omega$ would be exact.

It is not. In the original $x,z,a$ of the wave calculation the coefficient of $AM\Omega$ in $dx\wedge dz\wedge da$ is
$$
        \frac{(kx+ak^2w/D) B(a)}{(1+x^6)^{1/2}\,z D^{1/2} h^{1/6}} ,
$$
where $B(a)$ denotes the right side of (2) of that calculation before the other factors. Take the residue on $z=0$ and the part invariant under $x\mapsto-x$ (including the differential). Up to nonzero scale the resulting two-form is
$$
   \frac{x\,dx}{(1+x^6)^{1/2}}\wedge
                      \frac{B(a)\,da}{(1+ak^2)^{1/2}h^{1/6}} .
$$
Indeed $w/D=1/(1+ak^2)$ there. All operations may be performed over the indicated radical field, by first tracing any alleged primitive down to it. The residue of an exact form is exact, by Laurent expansion at the generic point. Put $D_0=1+ak^2$. The second differential equals
$$
     -150\, d\left(\frac{a+1/k^2}{D_0^{1/2}h^{1/6}}\right)
                     -50\,\frac{da}{D_0^{1/2}h^{1/6}} .
$$
The last form and the $x$ differential are regular and nonzero on the respective smooth proper curves. Their product survives at the generic point. This contradicts exactness, proving the stated obstruction. It does not test general third-order terms in $\mathcal I$, three or more poles with more general second-order contributions, or a single pole retaining second derivatives.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave.py"
python3 -B "$d/cyclic_prym_wave_poles.py"
~~~

Use Python 3.10 or later with SymPy. The second replay checks the common subspaces, the lifted polynomial identity, the two first integrals and the scalar residue coefficient. The use of exactness, adjoints and integration by parts is a mathematical argument for review.
