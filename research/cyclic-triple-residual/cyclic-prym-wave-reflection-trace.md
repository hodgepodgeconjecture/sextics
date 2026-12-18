# Tracing a wave form through 24 moving positions

**Identity over the protected pencil.** For the [reflection](cyclic-prym-wave-reflection.md), the two routes to the cubic discriminant agree on the volume up to a constant. One uses the reflection first and the finite Prym trace second. Here we go directly from one discriminant to the other. The sum on the 24 positions is **six times** the polarized Hessian of the smaller cubic with its reflected density. We prove this on differential forms, before passing to any connection quotient. The identity includes the dependence on $\xi$, so differentiation keeps the moving-position terms.

This builds on the [two-cube formula](cyclic-prym-wave-affine.md) and the [pair calculation](cyclic-prym-pairs.md). The new point is the simultaneous motion in both plane coordinates, with the **fifth power** of the sheet ratio. The residue calculation includes a cancellation that removes an apparent extra denominator. Prepared with OpenAI Codex assistance. A primitive in the [resulting equation](cyclic-prym-wave-reflection.md#two-equivalent-tests) is still required.

## The sum

Use (1)–(3) of the reflection and its notation $\mathcal K$. All calculations can take $t,z,\xi$ fixed, then wedge with $dz\wedge dt$ at fixed $\xi$. For $q$ as a cubic in $R$ put
$$
 q(g+b)=S+L b+M b^2+N b^3,\qquad
 I=L^2-3MS,\quad R_1=ML-9NS,\quad J=2LI-3S R_1,\quad
 \Delta=\operatorname{disc}_R q.
$$
Here $S=\mathcal A(V)$, $V=U^2$. Use
$$
 Y=\mathcal A'^2-\tfrac32\mathcal A\,\mathcal A'',\quad
 Z=3\mathcal A Y'-2\mathcal A'Y,\qquad
                   F_*=\delta_* I^3-\Delta Y^3 .
$$
Primes on the cubic and its covariants denote $V$ derivatives followed by evaluation at $U^2$. Thus
$$
 4I^3-J^2=27\Delta S^2,\quad 4Y^3-Z^2=27\delta_* S^2,\qquad
                27 F_* S^2=J^2Y^3-I^3 Z^2 .
$$
At the 24 roots in $U$ of $F_*=0$ put $\kappa=JY/(IZ)$. Then $\kappa^2=I/Y$, $\kappa^3=J/Z$ and $\kappa^6=\Delta/\delta_*$. The generic nonvanishings in the proof are checked at both [seeds](cyclic-prym-wave-reflection.md#the-reflection). Define
$$
 \begin{aligned}
 K_{\rm in}&=\mathcal K(q,B,1),&
 K_*&=\mathcal K(\mathcal A,E+D V,V+j_1).
 \end{aligned}
$$
The first expression is evaluated using $R$ as variable and the linear factor $B=R+Hxu+\xi$. Then
$$
  \boxed{\qquad
   \sum_{F_*=0} \frac{K_{\rm in}}{\kappa^5}\,du\wedge dx
                         =6K_*\,ds\wedge dh .\qquad}                   \tag{1}
$$
On the left use $u=U+d,\ x=sU+c$ with each root $U$ **differentiated**.

Indeed the wave denominator in this character has sixth power
$w^3t^2(1+4At/k^2)\Delta^5$. On the 24 positions use $\kappa^5 Z_*^{1/6}$, with $Z_*$ as in (5) of the reflection. This gives the direct transfer. The input is the [first form of the pair calculation](cyclic-prym-pairs.md#normalizing-the-curve-and-canceling-the-square-root) in $y=1$ coordinates, with $t=k^2\lambda$ and the fixed scalar from $k$ suppressed. For the other sheet convention, of the [original wave equation](cyclic-prym-wave.md#normalization), the ratio of sixth roots uses $\kappa$ itself. Here we exploit the complementary character for the volume test, as in the proof of [faithfulness](cyclic-prym-wave-reflection.md#why-the-derivative-is-faithful).

## A polynomial lift of the residues

For a function $b$ on $U,s,h$ define
$$
              X b=\frac{db\wedge du\wedge dx}{dU\wedge ds\wedge dh},
              \qquad P=Xg=\mathcal J(U).
$$
This is a derivation that fixes $u,x$, so $X\Delta=0$, $XI=R_1P$, $XS=LP$. At a root of $F_*$ the coefficient of $du\wedge dx$ in the $ds\wedge dh$ frame is $XF_*/(\partial_U F_*)$. This follows by taking $F_*$ as the first local coordinate instead of $U$.

There is a convenient way to differentiate the smaller cubic. In homogeneous coordinates write $\mathcal A$ as a binary cubic on a column $(v_1,v_2)^t$. Express its coefficient variations in $s,h$ by infinitesimal linear changes of the column, as in the [reciprocal calculation](cyclic-prym-wave-reciprocal.md#the-two-transfers). This is possible since the discriminant is nonzero. For $X$ take the corresponding matrix $M_X$ and put
$$
         (w_1,w_2)^t=(XV,0)^t+M_X(V,1)^t,\qquad Q=w_1-Vw_2 .
$$
Each entry of $M_X$ is affine in $U$, since $Xs,Xh$ are. Thus $\deg_U Q\le5$. In the affine chart,
$$
 \begin{aligned}
       LP&=\mathcal A' Q+3w_2 S,\\
       XY&=Y'Q+(2w_2+2\operatorname{tr}M_X)Y,\\
       XZ&=Z'Q+(3w_2+3\operatorname{tr}M_X)Z .
 \end{aligned}
$$
Indeed $Y$ is the binary Hessian up to normalization and $Z$ the Jacobian of the cubic and that Hessian up to normalization. Their degrees and determinant exponents are both two for $Y$ and both three for $Z$.

As a result
$$
              3Z\,XY-2Y\,XZ=-27\delta_* S Q
$$
by the binary cubic identity $3ZY'-2YZ'=-27\delta_*\mathcal A$. Compute $XF_*$ at a root and use $\Delta/\kappa^5=\delta_*\kappa$ to get
$$
 \begin{aligned}
 \frac{XF_*}{\kappa^5}
    &=\kappa Y^3\left(X\delta_*-3\delta_*\,XY/Y
                                    +3\delta_* R_1 P/I\right)\\
    &= -\frac{\delta_*}{S}\left(\frac{JY^3}{I}Q+ I Z Y P\right).
 \end{aligned}                                                         \tag{2}
$$
For the second line differentiate $27\delta_* S^2=4Y^3-Z^2$. The first two terms inside parentheses in the first line give
$$
           \frac{Z(3Z\,XY-2Y\,XZ)}{27 S^2 Y}
                                    -2\delta_* LP/S.
$$
Combining the $P$ terms uses $J=2LI-3S R_1$.

Write $b_*=E+DV$ and $b_1=1$ for the original slope of $B$ in $R$. Translation by $g$ gives
$$
 \begin{aligned}
 K_{\rm in}&=2(M^2-3NL)b_*-R_1 b_1= I P_0+J P_1,\\
 9S^2 P_0&=2\big((L^2+I)b_*-3SL b_1\big),&
 9S^2 P_1&=-2L b_*+3S b_1 .
 \end{aligned}                                                         \tag{3}
$$
The last equality on the first line follows by expansion. In the product of (2) with (3), replace $J^2Y^3$ by $I^3 Z^2$ at the roots. Thus (1) on the left, divided by $ds\wedge dh$, is the sum at $F_*=0$ of the residues of
$$
     -\frac{\delta_*}{S F_*}
       \big((P_0 J Y^3+P_1 I^2 Z^2)Q + I Z Y K_{\rm in} P\big)\,dU .      \tag{4}
$$
This removes all poles at $I=0$. There is no residue at infinity. Indeed $I,J,Y,Z,P,Q,K_{\rm in}$ have degrees at most $8,12,4,6,3,5,6$ in $U$, $P_0,P_1$ grow at most as $U^{-2},U^{-6}$, and $S F_*$ has degree 30.

## The six remaining residues

At a root of $S$ it is simpler to undo the replacement in (4). The differential is
$$
   -\frac{\delta_* K_{\rm in}}{S F_*}
           \left(\frac{JY^3}{I}Q+I Z Y P\right)dU
              +\frac{27\delta_* S P_1 Q}{I}\,dU .                     \tag{5}
$$
In the first term the bracket vanishes there. Indeed
$$
            I=L^2,\quad J=2L^3,\quad
            Y=\mathcal A'^2,\quad Z=-2\mathcal A'^3,\quad
            Q=LP/\mathcal A'.
$$
All the denominators other than $S$ are units at those points. The second term has principal part given by
$$
                  -\frac{6\delta_* b_* P}{S\mathcal A'}\,dU .
$$
Group the roots in the pairs above $\mathcal A(V)=0$. The derivative of $S$ in $U$ is $2U\mathcal A'$. The two values of $P/(2U)$ sum to $V+j_1$. Hence the residue theorem gives the answer
$$
         6\delta_*\sum_{\mathcal A(v)=0}
                   \frac{(E+Dv)(v+j_1)}{\mathcal A'(v)^2}=6K_* .
$$
This last interpolation follows because $\delta_*/\mathcal A'(v)^2$ is the leading coefficient squared times the squared difference of the other two roots. Expansion gives exactly the polarized Hessian. This proves (1).

### What is checked

The [replay](cyclic_prym_wave_reflection.py) verifies the cubic identities and interpolation symbolically. At the two seeds it differentiates the 24-root equation directly in $s,h,t$ using the implicit derivatives of (2) of the reflection, and computes (1) by a trace in the root algebra. For a squarefree polynomial $F_*$ of degree 24 the trace of $v$ is the coefficient of degree 23 of $v\,\partial_U F_*\bmod F_*$ divided by the leading coefficient. None of the root calculations require an ordering. The [replay instructions](cyclic-prym-wave-reflection.md#replay-and-next-step) give the outputs. The results make no claim of a compact weight giving a nonzero support pairing.
