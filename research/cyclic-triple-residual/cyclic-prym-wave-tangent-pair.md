# A pair of positions with the same elliptic point and opposite weights

**Equivalence for review at the protected coefficient.** Change the lines used for the [elliptic moment](cyclic-prym-wave-moment.md). Through a general point of the plane use the two tangents to the conic $I=0$. Over this incidence the elliptic coordinate comes from a Laurent polynomial with powers $-3,\ldots,3$. Two positions with the same value can be chosen by **one point of a genus-three curve**. Use opposite two-forms at the positions.

The [protected certificate](../../data/cyclic-triple-residual/instance.rec) exists if and only if the [scalar trace (5)](#the-test) is nonzero for such a pair with holomorphic weight. Only **one** pair is needed, allowing an arbitrary finite field of definition with its full trace. This applies to the whole [equation (8)](cyclic-prym-wave.md#the-moving-term), with all seven third-order adjoints and unrestricted moving terms. We give a [closed logarithmic construction](cyclic-prym-wave-tangent-weight.md) matching the six required local residues. Extending a weight holomorphically while keeping a nonzero value remains open. [Replay](cyclic_prym_wave_tangent_pair.py). Prepared with OpenAI Codex assistance.

## Tangent coordinates

Use the [plane and slope notation](cyclic-prym-wave-slopes.md#the-construction-problem). Over the constants $\mathbb C$ take $z,a$ independent and write
$$
 \begin{aligned}
 k&=5/7,\quad w=z^2-4,\quad D=w-4ak^2,\quad Z^3=z,\quad
                       \theta^6=a^4(1+4a)^5D^3,\\
 A&=ak^2 w/D,\quad B=2ak^2(w+2k)/D,\quad C=k^2(1+a(w+4k))/D,\\
 m&=kx+A,\quad b=k+Bx,\quad o=x^6+u^6+1+Cx^2u^2,\\
 I&=m^2+3zbu,\quad J=2m^3+9zmbu+27z^2o,\qquad
 W^6=\frac{\theta^6}{27z^2}(4I^3-J^2).
 \end{aligned}
$$
Let $\lambda$ be independent of $z,a$. Use
$$
 \begin{aligned}
 s&=\frac{2k\lambda+B\lambda^2}{3z},&
 c&=\frac{2A\lambda+k\lambda^2}{3z},& u&=sx+c,\\
 p&=k+B\lambda,& q&=A+k\lambda,&
 t&=m+\lambda b=px+q,\qquad I=t^2 .
 \end{aligned}                                                         \tag{1}
$$
The conic is smooth since $m,b$ are independent linear forms in $x,1$. These lines are tangent by (1). The two choices of tangent through a general point come from the two square roots. Also $s_\lambda=2p/(3z)$. On each line put
$$
 H(t)=\frac{J}{t^3}
    =3\frac{m}{t}-\frac{m^3}{t^3}+\frac{27z^2 o}{t^3}
    =\sum_{i=-3}^3 a_i t^i,\qquad a_3=\frac{27z^2(1+s^6)}{p^6}.
$$
Thus $H$ has degree six by nonvanishing of both outer coefficients. Set
$$
                     b_0=W/t,\qquad r=Z b_0/\theta,\qquad
                        r^6=(4-H^2)/27 .
$$
The elliptic coordinates and the **absolute** differential from the moment are
$$
      U=1/r^2,\qquad V_E=H/r^3,\qquad
                 \eta_e=dU/V_E=\frac{2Z b_0}{3\theta}
                                         \frac{dH}{4-H^2}.             \tag{2}
$$
The last expression applies also at $H=0$. In particular the same $H,b_0$ give the same elliptic point. The direct field problem also simplifies in these coordinates. Up to sign the [wave form](cyclic-prym-wave-contact.md#four-independent-rational-variables) becomes
$$
        \frac{2(400a^2+1739a+196)}{3zp\,a(1+4a)}
               \frac{dt\wedge d\lambda\wedge dz\wedge da}{b_0},
$$
since $u_\lambda=2t/(3z)$ at fixed $x$ and $x_t=1/p$ at fixed $\lambda$. Normalized trace gives descent from this quadratic extension of the plane.

## The curve of pairs

Write $K=\mathbb C(\lambda,z,a)$. For a pair write $P=t_1t_2$, $E=t_1+t_2$. Put
$$
 \begin{aligned}
 A_1&=a_3P^3-a_{-3},&
 B_1&=a_2P^3-a_{-2}P,& C_1&=a_1P^3-a_{-1}P^2 .
 \end{aligned}
$$
Choose a closed point over $K$ of
$$
                  A_1(E^2-P)+B_1 E+C_1=0.                            \tag{3}
$$
Use $L=K(P,E)$, require $P(E^2-4P)\ne0$ and take $t_1,t_2$ the roots of $t^2-Et+P$. Equation (3) is $P^3(H(t_1)-H(t_2))/(t_1-t_2)=0$. Thus $H=H(t_i)$ belongs to $L$, even if the roots do not. Require $4-H^2\ne0$.

The discriminant $B_1^2-4A_1(C_1-P A_1)$ has degree seven and is squarefree. At $z=8,a=1,\lambda=2$ modulo $1009$ its coefficients in ascending order are
$$
                 (0,881,184,329,57,383,931,540).
$$
The replay checks the gcd is one, proving the generic assertion in characteristic zero. In particular the coefficients in (3) have no common factor, and the smooth proper model is geometrically integral of genus three. For example at this specialization $P=7,E=778$ give $t_1,t_2=602,176$ and $H=163$ in the prime field.

## The test

Choose an $L$-vector field $V$ in $\lambda,z,a$, extending the derivatives uniquely by separability. Put $\mu=d\lambda\wedge dz\wedge da$ and
$$
 \delta=t_1-t_2,\qquad b_0^6=\theta^6(4-H^2)/(27z^2),\qquad
              \sigma=\frac{\iota_V\mu}{\delta b_0}.                   \tag{4}
$$
The requirement is that $\sigma$ be holomorphic on smooth projective models of the fields obtained by adjoining these roots. One choice suffices, since other choices differ by constants in (4). Use $\sigma$ at $t_1$ and $-\sigma$ at $t_2$, with $W_i=t_i b_0$. Define
$$
 \begin{aligned}
 R(s,z,a)&=z^2\operatorname{Tr}_{L/\mathbb C(s,z,a)}
                               \frac{V(H)}{p^2(4-H^2)},\\
           \boxed{\qquad R(s,z,a)-R(-s,-z,a)\ne0 .\qquad}              \tag{5}
 \end{aligned}
$$
The test includes both values of $\lambda$ above the slope. For any input satisfying holomorphicity, the difference belongs to
$$
                     \mathbb C\,\frac{s^3}{1+s^6}+
                     \mathbb C\,\frac{s}{1+s^6}.                       \tag{6}
$$
In particular an ordinary nonzero specialization in (5), including the trace, suffices.

### Reading all slope residues as a form on a line

First allow general points over $\mathbb C(s,z,a)$ with (1), $W\ne0$ and holomorphic weights $\sigma_i$. Allow finite sums and take full traces. Include the parity translates of the data by $\beta$, which negates $z,s,u$ and fixes $\lambda,x,W$. Use the **same** $Z,\theta$ for all evaluations. Consider
$$
        -\frac{Z^2\theta}{6}\sum_i
                 \operatorname{Tr}\big(x_i\,\eta_{e_i}\wedge\sigma_i\big)
                  =f(s,z,a)\,ds\wedge dz\wedge da.                    \tag{7}
$$
The parity sum may throughout be divided by two. For a single pair we also average over the twelve ordered root and sheet choices in (4), counting split choices as well.

The only possible poles of the resulting one-form $f\,ds$ on the slope line over the algebraic closure of $\mathbb C(z,a)$ are simple poles over $\xi^6=-1$. Their residues are precisely the six numbers $m_\xi$ of the [slope test (1)](cyclic-prym-wave-slopes.md#the-construction-problem), using the same normalization. To see this work on complete curves at fixed generic $z,a$, retaining the coefficients of the two base differentials. At a place with $x$ finite the elliptic differential and the weight are regular. If $x$ has pole order $m_*>0$, $x\eta_e\wedge\sigma$ has pole order at most $m_*$. The [local calculation there](cyclic-prym-wave-slopes.md#compactness-and-the-single-test) shows regularity except possibly at $u/x\to\xi$ with
$$
                     \operatorname{ord}(u/x-\xi)\ge m_* .
$$
Indeed the normalized $J/x^6$ has leading part $27z^2((u/x)^6+1)$ up to terms of order at least $2m_*$ for bounded ratio. If its order is $j<m_*$ at a slope, $U$ has order $2m_*-2j/3$ and $V_E$ is a unit, so multiplication of $dU/V_E$ by $x$ leaves it regular. For unbounded ratio use the $1/u$ chart. At a possible pole $\lambda$ is finite, since $s$ and $c$ have the same pole order at $\lambda=\infty$ and $u/x=s+c/x$. Hence $\operatorname{ord}(s-\xi)\ge m_*$. In a local parameter with $s-\xi=v^e$, trace of a differential of pole order at most $e$ has at most a simple pole, with residue the sum of the residues upstairs. This proves the assertion including multiple places. Components where $x$ is algebraic over $\mathbb C(z,a)$ have no poles, hence zero trace.

For the other components the projection to $x,z,a$ is generically finite. Apply the compact slope theorem. The residues have the form $(C_3/\xi^2+C_1/\xi^4)/54$ with constants $C_3,C_1$. Since the projective line has no nonzero holomorphic differentials, partial fractions give
$$
                    f=\frac{C_3 s^3+C_1s}{9(1+s^6)} .               \tag{8}
$$
Thus nonzero (7) gives a certificate.

For the pair, before the trace the sum in (7) without its prefactor is
$$
 (x_1-x_2)\eta_e\wedge\sigma
      =\frac{2Z}{3\theta}\frac{V(H)}{p(4-H^2)}\,\mu .
$$
After taking the trace this is $R\,ds\wedge dz\wedge da/(Z^2\theta)$. For the translated data, $H,p$ are unchanged after the variable substitution, and $\mu$ changes sign. In (2) the reference scales are evaluated after translation. This gives $-R(-s,-z,a)$ in the same normalization. Consequently (8) proves (6) and sufficiency of (5).

### Constructing one pair from an arbitrary success

Suppose the certificate exists. Start with a point and weight giving a nonzero ordinary weighted elliptic moment. We may use a finite signed sum avoiding any prescribed finite set over $\mathbb C(x,z,a)$ by the [divisor moving argument](cyclic-prym-wave-contact-trace.md#why-one-such-group-suffices) applied to $u^2\eta_e$. In particular avoid branch and undefined positions in the tangent construction and require that $H(T)=H(t)$ have six distinct nonzero roots, where $T$ is the variable. These exclusions hold on a dense plane open since (1) is generically finite and the rational function $H$ is separable of degree six over $K$.

Adjoin both tangents and pull back the data. The slope residues of the marks are multiplied altogether by two, and at least one is nonzero by the [ordinary moment comparison](cyclic-prym-wave-slopes.md#compactness-and-the-single-test). A component on which $s$ is constant over the algebraic closure of $\mathbb C(z,a)$ contributes zero. Indeed all possible poles on it occur at a single limiting slope, so the residue theorem gives zero sum there. Thus (7) is nonzero on the remaining data.

For each remaining mark $t$ use the five other roots $t_j$ with the same $b_0$. Pair the weight at $t$ with its negative at $t_j$. Equations (2) and
$$
              \sum_{j\ne i}(x_i-x_j)=6x_i-\sum_{j=1}^6 x_j
$$
recover six times (7). Indeed the last sum on the right is in $K$, since the coefficient of $T^5$ in $J(T)-H T^3$ is independent of $H$. The trace of the **unweighted** $\eta_e\wedge\sigma$ to $\lambda,z,a$ vanishes. After adjoining the reference scales this is the proper trace of a holomorphic three-form to the product of the $\lambda$-line and a surface, which has no such forms. Summing the embeddings works also if the fields split after this extension.

Now for each ordered pair over a finite extension $L'/L$ carrying a weight $\sigma'$ set
$$
                     \iota_V\mu=\operatorname{Tr}_{L'/L}
                                               (\delta b_0\sigma').
$$
Dividing by $\delta b_0$ gives a holomorphic two-form after adjoining the roots. Indeed after a common finite extension it is a sum of conjugate holomorphic forms with constant root-of-unity factors. Descent follows by proper trace. The evaluation by (2) is precisely the original traced difference. Taking the remaining traces and parity, at least one pair must give (5), proving necessity.

The two positions here are in a **changed projection**, and become whole sets of positions in the original wave pencil. We impose no cancellation condition on their proper first variations. In particular this construction does not require the [two-point identity in the original projection](cyclic-prym-wave-poles.md).
