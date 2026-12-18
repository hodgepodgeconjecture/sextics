# A square plus a constant and the 24 moving positions

**Construction for review at the protected coefficient.** We replace third-order contact by a quadratic whose value in the cubic is a square plus a constant. There are again 24 moving positions. Their second moment is a single logarithmic differential. The first two moments vanish identically. The [outer trace calculation](cyclic-prym-wave-square-trace.md) constructs weights, regular over every place of a complete generic curve, prescribing the full constant moment after trace and parity. The three choices of cube root together allow closed weights on a small analytic open. **Update.** Testing [both generic curve directions](cyclic-prym-wave-square-weights.md) rules out a common holomorphic weight with nonzero traced moment on this center cover. Algebraicity of the local solutions is a separate question. No certificate is asserted.

The calculation uses the [elliptic primitive](cyclic-prym-wave-osculation.md#an-elliptic-primitive) and the [coefficient test](cyclic-prym-wave-contact-trace.md). In particular the moment used here tests the compact contribution to the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term), including all seven third-order adjoints, when applied to holomorphic weights on proper models. [Exact replay](cyclic_prym_wave_square.py). Prepared with OpenAI Codex assistance.

## The identity

Work in characteristic zero over $\mathbb C$. First take independent $\rho,d,j,\ell,E$ with $z=\rho^{-3}$ and set
$$
 \begin{aligned}
  m&=j+3zd,& b&=2j\ell,& c&=j\ell^2-3\rho z d^2,& n&=E-2zd^3,\\
  q&=-zR^3+mR^2+buR+u^6+cu^2+n,\\
  g&=\rho u^2+d,& A&=g+\ell u .
 \end{aligned}
$$
The choice of $\rho$ cancels the sixth-degree term. We have
$$
 \begin{aligned}
  q(g+R,u)&=S+LR+MR^2+NR^3,\qquad S=j A^2+E,\\
  L&=-3zg^2+2mg+bu,\qquad M=m-3zg,\qquad N=-z .
 \end{aligned}                                                       \tag{1}
$$
Conversely, in the coordinates of the [wave moment](cyclic-prym-wave-moment.md#the-field-and-the-moment), solve
$$
             4(m-3zd)(c+3\rho z d^2)=b^2,\qquad j=m-3zd,\qquad
                  \ell=b/(2j),\qquad E=n+2zd^3 .
$$
The cubic equation for $d$ becomes linear in the pencil parameter as explained in the [outer calculation](cyclic-prym-wave-square-trace.md#the-rational-curve).

Use the following polynomials in $u$.
$$
 \begin{aligned}
  p&=\operatorname{disc}_R q,\qquad I=L^2-3MS,\qquad J=2L^3-9LMS+27NS^2,\\
  H&=j(jA^2-3E),\qquad K=2j^2 A(jA^2+9E),\qquad \delta=-4j^3 E,\\
  F&=\delta I^3-pH^3,\qquad \kappa=\frac{JH}{IK}.
 \end{aligned}
$$
Indeed
$$
  4I^3-J^2=27p S^2,\quad 4H^3-K^2=27\delta S^2,\quad
                27 S^2 F=J^2 H^3-I^3 K^2 .
$$
Use the open where $zjE\ne0$, $S,p,F$ are squarefree of degrees $4,12,24$, $S$ is prime to $Lp$ and $F$ is prime to $IJHKSp$. The replay checks this open also on the protected family. Fix $Y_*^6=\delta$. Take one point of $Y^6=p(u)$ for each of the 24 roots of $F$ by setting $Y=\kappa Y_*$. This works since $\kappa^2=I/H,\ \kappa^3=J/K$ there.

Use the absolute differential $\eta_e$ of (3) of the [moment calculation](cyclic-prym-wave-moment.md#the-field-and-the-moment), with reference scale $Z^3=z$. The sums include the motion of all roots over the coefficients. We claim
$$
 \boxed{\quad
 \sum\eta_e=\sum u\eta_e=0,\qquad
 \sum u^2\eta_e=-\frac{2Y_*}{3 Z^2}\rho^2 z\,
                  \mathrm d\log\frac{z^2 E}{j^3} .\quad}              \tag{2}
$$
All identities here are identities over the coefficient field on the indicated open.

## Elliptic calculation

Take the points $P,T_0$ and primitive $\Psi$ of [equation (5) of the osculation calculation](cyclic-prym-wave-osculation.md#an-elliptic-primitive) using $I,J,H,K,S,Y,Y_*$ just defined. Use the same cube root of $S$ for the points. The relation $4H^3-K^2=27\delta S^2$ gives the second elliptic point in precisely the form used there. The change comes from its differential. Direct differentiation gives
$$
 \chi=\mathrm dA+\tfrac12 A\,\mathrm d\log(j/E),\qquad
 \eta_{T_0}=\frac{Y_*\chi}{3S^{2/3}},\qquad
   \mathrm d(Y_*\chi)=\tfrac23\,\mathrm d\log E\wedge Y_*\chi .
$$
Indeed $3S\,\mathrm dH-2H\,\mathrm dS-SH\,\mathrm d\log\delta=K\chi$.

For a coefficient derivative $X$ holding $u$ fixed let a prime denote $\partial_u$, set $a_1=A'$ and use
$$
  V=-a_1 X+\chi(X)\partial_u,\qquad
       D f=Vf+a_1(X\log E)f\quad(f=S,L,M,N).
$$
Thus $DS=0$. On polynomials of the four coefficients use $D$ by the chain rule. Put
$$
       G=DL+(R-g)DM+(R-g)^2DN,\qquad
                   \Lambda=\Psi+\frac{Y_* L\chi}{3Y S}.
$$
In the plane of $X,\partial_u$ the calculation of (6) in the osculation note now gives
$$
 \frac{3Y}{Y_*}\mathrm d\Lambda(X,\partial_u)
    =\frac{I}{SJ}\left(DI-\frac{I}{3}\frac{Dp}{p}\right)
                   -\frac1S\left(DL-\frac{L}{6}\frac{Dp}{p}\right)
    =-\frac{\dot p}{2p},                                               \tag{3}
$$
where $\dot p$ is the variation of the discriminant for $q+\epsilon G$. To see the first equality, the coefficient of $\mathrm df\wedge(-\chi)$ is $Vf$ and $V\log S=-a_1 X\log E$. In $\mathrm d\Psi=-\nu_P\wedge\eta_{T_0}$ replace $VI,Vp$ by $DI-2a_1(X\log E)I,Dp-4a_1(X\log E)p$. The scalar terms cancel against the logarithmic derivative of $S^{2/3}$. The correction uses the displayed identity for $\mathrm d(Y_*\chi)$, so its scalar terms cancel too. The second equality is the same polynomial identity in $S,L,M,N$ as before. In particular the three velocities are used in the slots for the constant, linear and quadratic coefficients of the variation in the shifted variable.

### Relative poles

For clarity, the degrees in the following computation differ from the third-order contact case. The relative differential is
$$
 \Lambda_{\rm rel}=\frac{Y_*}{Y}\frac{U}{F}\,\mathrm du,\quad
 162S^2 U=IHK(2IJ'-3I'J)+S A'(54LF-27I^2 J\delta).
$$
This follows by substitution in the primitive. The following alternative expression suffices to show $U$ is polynomial of degree at most 24,
$$
  6 S U=\frac{IHK}{J}(3I'pS-Ip'S-2IpS')+A'(2LF-I^2J\delta).             \tag{4}
$$
At $S=0$ we have $I=L^2,J=2L^3,K^2=4H^3$ and $2H S'=-K A'$. The right side vanishes there, and the first expression permits no poles away from these roots.

At infinity $I,J$ have the leading terms of $L^2,2L^3$, of degrees eight and twelve. The factor $3I'/I-p'/p-2S'/S$ has leading term $4/u$. In the last summand of (4) the part $\delta I^2(2LI-J)A'$ has degree at most $16+10+1=27$. The two degree-29 terms cancel. Indeed their leading expressions are
$$
                  2LHKpS/u,\qquad -2LpH^3 A',
$$
and $KS/H^2$ has leading term $2A$, while $A'$ has leading term $2A/u$. Thus $\deg(SU)\le28$.

There are simple poles only over $F=0$. In the primitive the residue is $1/6$ where the elliptic points agree, exactly the chosen value $Y=\kappa Y_*$. For example at a coincidence of the elliptic coordinates $(X_1,Y_1),(X_2,Y_2)$, the numerator of the primitive reduces to $X_2^2\,\mathrm d(X_1-X_2)$, and the denominator is $2(X_1^3-X_2^3)$. The other residues are obtained by the character. By partial fractions, up to a multiple of $\mathrm du/Y$, the relative primitive is
$$
                \frac16\sum_{F(\lambda)=0}
                         \frac{\kappa(\lambda)Y_*\,\mathrm du}{(u-\lambda)Y}.
$$

### Moment extraction

In (3), $G$ has weight at most five in $(R,u)$ of weights two and one. Taking the connection of the last sum thus gives six times $Y_*$ times the variation of $\mathrm du/Y$ in direction $G$, modulo the regular line and its first derivatives. As in [the absolute trace calculation](cyclic-prym-wave-contact-trace.md#computing-the-absolute-trace), these omitted classes pair to zero against $u^i\eta_e$ for $i=1,2$. The argument uses regularity of these **absolute** differentials over the coefficient open. At infinity the elliptic coordinate with numerator $m^2+3zbu$ has order at least three, so the same regularity holds with the independent parameters of (1). On a moving term the functional is minus its absolute evaluation, and on the variation it is $[u^{5-i}] (DM-2gDN)/(9 Z^2)$ by the [coefficient formula](cyclic-prym-wave-moment.md#two-coefficient-extractions). We have
$$
 \begin{aligned}
 DM-2gDN={}&A'\big(-Xm+m X\log E+(Xz-z X\log E)g+3z Xg\big)
                         -3z g'\chi(X),\\
 [u^3] (DM-2gDN)={}&\rho^2 z\,X\log(z^2 E/j^3).
 \end{aligned}
$$
There is no degree-four term. This proves both positive-power claims. For power zero, the relative elliptic differential is regular absolutely. Its pairing on the variation vanishes by elliptic trace, as in the [slot calculation](cyclic-prym-wave-system.md#slots-and-rules). Equivalently the interpolation formula for the functional uses a numerator $2I_e\dot J_e-3J_e\dot I_e$ of degree at most nine for weight five, with $I_e,J_e$ the unshifted elliptic invariants. Thus the zeroth sum vanishes too.

## Verification

Run the [replay](cyclic_prym_wave_square.py) as in the [trace calculation](cyclic-prym-wave-square-trace.md#verification). Over the rationals the input $(\rho,d,j,\ell,E)=(1,2,3,5,7)$ gives the five coefficients of the last sum in (2) after multiplication by $Z^2/Y_*$,
$$
                         4,\quad 0,\quad 2/3,\quad 0,\quad -2/21 .
$$
The computation uses the algebra modulo $F$, with $\mathrm du=-\mathrm d_{\rm coeff}F/F'$ there. It also checks the open conditions and (2) on the two protected specializations. The general argument above is for mathematical review.
