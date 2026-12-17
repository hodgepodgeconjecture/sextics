# A rational vector field with simple poles

**Equivalent test for review.** There is a projection for which the entire [fixed problem](../../data/cyclic-triple-residual/instance.rec) reduces to one rational vector field. In the fiber variable all its poles can be **simple**, off the branch points. Three entries vanish at infinity and the fourth is bounded there. For a proposed pole divisor we give two algebraic congruences and one first-order congruence. The algebraic part can always be solved after adding eight specified positions. The first-order part remains open.

This uses the change of pencil in the [rank-seven calculation](cyclic-prym-wave-seven.md) and the method for [absorbing all the adjoints](cyclic-prym-wave-wedge.md) in the original [equation (8)](cyclic-prym-wave.md#the-moving-term). The new projection retains the full proper group of a different curve. The [replay](cyclic_prym_wave_nonic.py) checks the change of variables and the two interpolation calculations. Prepared with OpenAI Codex assistance.

## The polynomials and the test

Use independent $x,A,t,w$, let $k=5/7$, and put
$$
\begin{aligned}
 n&=1+x^6,\qquad W=1+[w+A+kx+(k-2)xt]R,\qquad V=tR,\\
 F&=w\left[(W+2xV)^2-4(t^6+nR^3)-A W^2\right]-(kV-AW)^2,\\
 D&=\operatorname{disc}_R(F)/w,\qquad L=16(1-A)^3t^6,\qquad p=D/L,\\
 g&=A^4[1+(4/k^2-1)A]^5,\qquad g_0=gL,\qquad B=gD=g_0p .
\end{aligned}                                                         \tag{1}
$$
Use $\partial_n$ **before** substituting $1+x^6$. All other derivatives, including $\partial_x$, act **after** substitution. The polynomial $p$ is monic squarefree of degree nine in $w$. The polynomial $\partial_n p$ has degree six. Indeed at $w=0$ the cubic is a negative square, so the indicated division is exact. The leading coefficients and degrees follow from the cubic discriminant. Squarefreeness follows already at $(x,A,t)=(2,4,3)$ modulo $1009$.

Write $K_0=\mathbb C(x,A,t)$, and use the ordinary divergence in the four independent coordinates. For any one $i=1,2,3,4$ the test for existence of the protected certificate is
$$
   \boxed{\displaystyle
       U(B)-6 B\,\operatorname{div} U=g_0\,m,\qquad
               m=x^i\partial_n p .}                                    \tag{2}
$$
Here $U$ is a vector field over $K_0(w)$ satisfying the following conditions in $w$.

* Its finite poles are at most simple and away from $p=0$.
* Its first three entries vanish at infinity. Its $\partial_w$ coefficient is bounded there.

There is no bound on the number of poles, or on denominators in $K_0$. One can also use any nonzero constant linear combination of the four right sides. For a rational right side, existence over $\mathbb C$ in this rational identity implies existence over a number field by specializing the finitely many coefficients with denominators, leading coefficients and the required discriminants and resultants kept nonzero. Normalized trace in that field then gives rational coefficients, preserving the pole conditions.

## Proof of the change of variables

Return to [$Q_0$ before shape normalization](cyclic-prym-wave-seven.md#pairing-over-a-different-base), using $R$ for the former $\rho$, and retain its $d,f,t,\chi$. By the trace argument there and the [fixed-member theorem](cyclic-prym-fixed.md), it suffices and is necessary that the variation $n\mapsto n+\epsilon x^i$ of
$$
 \frac{dx\wedge dd\wedge df\wedge dt}{
      [d^3(f-1)^4\chi^5\operatorname{disc}_R Q_0]^{1/6}}
$$
be exact in the field, allowing arbitrary poles. The four labels are $T x^i y^{5-i}$. Set
$$
       A=-\frac{(f-1)d}{d-(f-1)},\qquad w=d-A,\qquad
       d=w+A,\qquad f-1=-\frac{d A}{w}.
$$
Then $\chi=d[1+(4/k^2-1)A]/w$, and $dd\wedge df=-(d/w)^2dw\wedge dA$. To see $F=w Q_0$, write
$$
 Q_0=(W+2xV)^2-k^2 V^2/d-4(t^6+nR^3)+(f-1)(W-kV/d)^2 .
$$
As the discriminant of a cubic scales with the fourth power, we get
$$
   d^3(f-1)^4\chi^5\operatorname{disc}_R Q_0=(d/w)^{12}gD .
$$
Thus up to a nonzero constant the simple form is $\Omega\wedge dw/B^{1/6}$, where $\Omega=dx\wedge dA\wedge dt$. The required variation multiplies this by $-g_0m/(6B)$. Equation (2) immediately gives exactness by contracting the simple form with $U$ and taking the exterior differential. We prove necessity with the stated normalizations below.

## Proper classes and moving poles

Work first over $K=\overline{K_0}$, with $Y^6=p(w)$, $\phi=dw/Y$. Use the character of $\phi$ for the action on $Y$. There is no possible residue in this character at a finite branch point or at infinity. Indeed the inertia has order six or two respectively, and the character restricts nontrivially. At infinity $w,Y,dw$ have orders $-2,-3,-3$ respectively. At a finite branch point $\phi$ has order four. Thus the holomorphic part has basis $\phi$, and the opposite character has holomorphic basis $w^j dw/Y^5$, $0\le j\le6$, by the same order computation. The proper de Rham group $T$ in our character has rank eight.

Use the polynomial coordinates
$$
                  T(h)=\left[-\frac{h}{6p}\phi\right],\qquad
                         h\in K[w],\quad\deg h\le7 .
$$
In fact up to degree nine the only relations are generated by $p'$ and $wp'-6p$, where a prime differentiates $w$. A primitive must have this character by projection, have at most simple poles above the finite branch points, and be regular elsewhere. Thus it is a polynomial times $1/Y$, of degree at most one in the numerator. Differentiating gives the two relations, whose leading degrees are eight and nine. This proves the coordinate assertion by dimension. In particular the target with the base volume suppressed is $g_0^{-1/6}T(m)$.

For $s\in K$ with $p(s)\ne0$ choose $Y_s^6=p(s)$. Set $\nu_s=Y_s\phi/(w-s)$. It has poles only over $s$, with constant residues, including residue one on the chosen sheet. Modulo relative exact forms,
$$
   \Theta(s)=\nabla[\nu_s]\in\Omega^1_K\otimes T,\qquad
   \Theta_j(s)=Y_s T(E_{sj}),\qquad j=x,A,t ,
$$
where
$$
\begin{aligned}
 \lambda_{sj}&=\frac{p_j(s)+s_j p'(s)}{p(s)},\\
 E_{sj}&=\frac{p_j+s_j p'-\lambda_{sj}p}{w-s}
                       +\frac{\lambda_{sj}}{9}p',\qquad s_j=\partial_j s .
\end{aligned}                                                         \tag{3}
$$
Here $p_j$ acts on coefficients. Differentiate at fixed $w$, add the relative differential of $s_jY_s/((w-s)Y)$ to remove the double pole, and use the relation $T(p')=0$ to cancel degree eight. The connection is flat, so $\nabla\Theta(s)=0$.

Take the eight positions
$$
           s_i=i+x+(i+1)A+(i+1)^2t,\qquad 0\le i<8.                    \tag{4}
$$
The map $(\xi_i)\mapsto\sum_i\Theta(s_i)\wedge\xi_i$ from eight one-forms to $\Omega_K^2\otimes T$ is invertible. At the specialization of (1), the marks are distinct and unbranched. After dividing out $Y_{s_i}$, let $C_j$ have columns $E_{s_i j}$ in increasing powers of $w$. The replay obtains
$$
  (\det C_x,\det C_A,\det C_t)=(331,518,470),\qquad
  \det\begin{pmatrix}
    0&-C_t&C_A\\ C_t&0&-C_x\\-C_A&C_x&0
  \end{pmatrix}=557\pmod {1009}.
$$
Thus the map is invertible in characteristic zero. By the [product rule argument](cyclic-prym-wave-wedge.md#replacing-connection-derivatives-by-moving-terms), every element of $\nabla(\Omega^2_K\otimes T)$ is a sum of $\Theta(s_i)\wedge d\xi_i$.

For clarity, passing to the field quotient first divides by relative exact forms, then by connection derivatives of base two-forms with relative class coefficients. This follows by splitting the exterior differential using the commuting lifts fixing $w$, and projecting to the character. Every relative class with arbitrary poles is a proper class plus a sum of $b_s[\nu_s]$, by removing all its residues. For a primitive of the target the coefficients of $[\nu_s]$ in base degree two must be closed, since the target has zero residues and the residue at each chosen sheet commutes with the connection. Conversely such a closed two-form $\sigma_s$ gives the proper contribution $\Theta(s)\wedge\sigma_s$. This description uses only finitely many positions in any identity. Normalized trace through finite extensions commutes with the derivations.

Consequently, absorbing the proper connection derivatives by (4), exactness is equivalent to the literal equality
$$
     m=\sum_{s,j} h_{sj} E_{sj},\qquad
       h_{sj}=g_0^{1/6}Y_s b_{sj},\qquad \sum_j\partial_j b_{sj}=0       \tag{5}
$$
with arbitrary additional positions allowed. Here $\sigma_s=\iota_{b_s}\Omega$. Polynomial equality follows from the proper basis. The last condition is equivalently
$$
            6\sum_j\partial_j h_{sj}
               =\sum_j h_{sj}\left((\partial_j g_0)/g_0+\lambda_{sj}\right).
                                                                         \tag{6}
$$

## A rational normal form

From (5) take
$$
 U=\sum_{s,j}\frac{h_{sj}}{w-s}(\partial_j+s_j\partial_w)
                   +c\,\partial_w,\qquad c=\frac19\sum_{s,j} h_{sj}\lambda_{sj}.
                                                                         \tag{7}
$$
In the divergence the double poles cancel. Using (6) gives exactly (2), with the last summand of (3) supplied by $c$. Trace over $K_0$ from a finite extension containing the data and divide by its degree. Conjugation preserves the pole restrictions, proving necessity over $K_0(w)$.

One can also recover (5) directly from any solution of (2) with the pole conditions. At $w=s$ the double pole forces the $\partial_w$ residue to be $\sum_j h_{sj}s_j$, and the simple pole forces (6). The part regular in the affine line can only be $c\partial_w$. Comparing the coefficient of $w^8$ gives the value in (7). This checks the role of the velocity separately from the degree normalization.

## Two algebraic congruences and one differential congruence

Choose a monic squarefree $H\in K_0[w]$ of degree $N$ prime to $p$. Write $\Xi=HU$ with polynomial entries $(L_x,L_A,L_t,C)$ of degrees $<N,<N,<N,\le N$ respectively. The conditions are
$$
 \begin{aligned}
       \Xi(H)&=0\pmod H,\qquad J=\Xi(H)/H,\\
       \Xi(p)&=H m\pmod p,\\
       \Xi(B)-6B(\operatorname{div}\Xi-J)&=0\pmod H .
 \end{aligned}                                                         \tag{8}
$$
Indeed the first follows from the double poles. After imposing it, the polynomial
$$
          \Xi(B)-6B(\operatorname{div}\Xi-J)-H g_0 m
$$
has degree at most $N+8$. The other two congruences say it is divisible by $pH$, of degree $N+9$. This proves sufficiency.

The first equation determines $C$ modulo $H$ since $H'$ is invertible there. When $H$ contains all eight factors from (4), the first two equations can always be solved over $K_0$. For example take only $x$ residues at these marks and apply $C_x^{-1}$ to $m$. The corresponding (7) gives exactly the two congruences, since at $p=0$ the terms proportional to $p$ drop out. This construction is algebraic and does not use closedness. Equivalently one can specify all the other residues arbitrarily, then correct the branch values by these eight $x$ residues and the constant in $C/H$. Indeed the same eight columns span the polynomials through degree seven, and the free constant adds $p'$ of degree eight. For precisely the eight factors the direct seventeen-by-seventeen system on $L_x,C$ has determinant $951$ in the replay.

The unsolved part is to choose $H$ and the remaining entries so the last congruence holds over the rational function field. Solving just the first two equations, or solving at a point, does not supply a protected certificate.
