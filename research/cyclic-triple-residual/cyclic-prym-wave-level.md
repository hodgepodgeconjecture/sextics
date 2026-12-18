# Thirty moving positions from one exceptional curve

**Construction and equivalence for review, on the protected family.** Allow a free level $E$ in a square identity for the wave cubic. The exceptional curves of 240 choices over each general level give a correspondence with the wave curve. A group of 30 moving poles transfers its generator to an elliptic differential divided by a sixth root. This gives an equivalent field equation for the [full wave problem (8)](cyclic-prym-wave.md#the-moving-term). The compact test now needs **one elliptic velocity** at infinity and its differential. The [geometric calculation](cyclic-prym-wave-roots.md) shows that on a natural eight-dimensional representation of the 240 choices, the correspondence gives exactly the rank-nine system. It also reduces the number of choices to ten over an elliptic parameter.

This uses the [square construction](cyclic-prym-wave-square.md), the [propagation method](cyclic-prym-wave-contact.md#propagation) inspired by the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`, and the [absolute moment](cyclic-prym-wave-moment.md). **We still need a primitive or a compact weight with nonzero traced value.** [Replay](cyclic_prym_wave_level.py). Prepared with OpenAI Codex assistance.

## A section moving with the level

Work over $K_0=\mathbb C(x,z,a)$ with the [raw coefficients](cyclic-prym-wave-moment.md#the-field-and-the-moment)
$$
 \begin{gathered}
 k=5/7,\quad w=z^2-4,\quad D=w-4ak^2,\quad n=1+x^6,\quad
 \theta^6=a^4(1+4a)^5D^3,\quad Z^3=z,\\
 m=kx+ak^2w/D,\quad b=k+2ak^2(w+2k)x/D,\quad
 c=k^2(1+a(w+4k))x^2/D,\\
 q(R,u)=-zR^3+mR^2+buR+u^6+cu^2+n,\quad p=\operatorname{disc}_R q,\quad
 \mathcal C\colon W^6=\theta^6p .
 \end{gathered}
$$
For $E$ variable consider the curve $\mathcal B$ given by
$$
 \begin{gathered}
        q(g,u)=S=A^2+E,\qquad \tau^6=-4\theta^6 E,\\
        g=h u^2+l u+r,\qquad A=s u^3+a_2u^2+a_1u+a_0 .
 \end{gathered}                                                        \tag{1}
$$
This is an identity of polynomials in $u$. Use smooth proper models. The [section count and monodromy](cyclic-prym-wave-roots.md#the-240-sections) give geometric connectedness. We use $Z,\theta$ only as reference scales. The two curves, correspondence and final tests are defined without adjoining them.

Set
$$
 \begin{aligned}
 q(g+R,u)&=S+LR+MR^2-zR^3,
      &L&=-3zg^2+2mg+bu,\quad M=m-3zg,\\
 I&=L^2-3MS,& J&=2L^3-9LMS-27zS^2,\\
 H&=A^2-3E,& K&=2A(A^2+9E),\\
 \delta&=-4E,\quad F=\delta I^3-pH^3,&
                   \kappa&=\frac{JH}{IK}.
 \end{aligned}
$$
Then $4I^3-J^2=27pS^2,\ 4H^3-K^2=27\delta S^2$ and
$$
                        27 S^2F=J^2H^3-I^3K^2 .
$$
Use the open where $zEhs(1+zh^3)\ne0$, $S,p,F$ are squarefree of degrees $6,12,30$, $S$ is prime to $Lp$, $F$ prime to $I J H K S p$, and $L,A$ are coprime. Let $T$ take a differential on $\mathcal C$ to the sum on $\mathcal B$ over
$$
              F(\lambda)=0,\qquad (u,W)=(\lambda,\kappa(\lambda)\tau).
                                                                         \tag{2}
$$
Indeed at a root $\kappa^2=I/H,\ \kappa^3=J/K$. Use the closure of (2) and its normalization for the correspondence. The open conditions and motion of **all** 30 positions with $E$ hold generically by the [checks below](#verification). Thus every component dominates both curves.

## Transferring the generator

For relative forms over $K_0$ we have
$$
                 \boxed{\quad T(du/W)=-6\,\frac{dh}{s\tau} .\quad}       \tag{3}
$$
Write $X=\partial_E$ at fixed $u$, with the section moving. Take residues on the $u$-line of
$$
              \frac{I K}{J H}\,X\log\frac{F S^2}{I^3 K^2}\,du .
$$
At a root of $F$ the residue is $-X\lambda/\kappa(\lambda)$. At a root of $S$ we have $X S=L Xg$, $I/J=1/(2L)$, $K/H=-4A$, so the residue is $-2 Xg/A'$. Sum separately over the roots of $A=\pm\sqrt{-E}$ by interpolation. Together these give $-4 Xh/s$. At zeros of $JH$ use the identity for $27 S^2F$ to see cancellation. At zeros of $I K$ the numerator cancels any logarithmic pole. There are no common zeros of $JH,I K$, since they would have to be over $S F=0$.

There is an additional residue at infinity. With $t=zh^3=1-s^2$ we have
$$
      [u^8]I=9zh,\quad [u^{12}]J=-27z(1+t),\quad [u^{30}]F=27z^2s^6 .
$$
Thus $IK/(JH)$ starts with $-2hs/(3(1+t)u)$ and $FS^2/(I^3K^2)$ starts with a nonzero constant times $s^4/t$. Since $X\log(s^4/t)=-(1+t)(Xt)/(s^2t)$, the residue is $-2 Xh/s$. The residue theorem proves (3).

Write $T^\dagger$ for the transpose. Simultaneous sixth-root scaling of $W,\tau$ preserves (2). Hence $T^\dagger T$ acts on the unique holomorphic line in the character of $\phi=du/W$. Its scalar $c_0$ is positive by (3), the replay and the adjoint property for the Hodge metrics. It is constant by flatness over a connected parameter open. As in the [propagation calculation](cyclic-prym-wave-contact.md#propagation), commuting with the Gauss–Manin derivatives gives
$$
               T^\dagger T=c_0\,\mathrm{id}
$$
on the whole [rank-nine kernel](cyclic-prym-wave.md#the-ten-relative-classes) and its conjugate.

Consequently the [protected certificate](../../data/cyclic-triple-residual/instance.rec) is equivalent to exactness in the field of (1) of the single form
$$
 \boxed{\qquad
 \frac{400a^2+1739a+196}{a(1+4a)}\,
                  dx\wedge dz\wedge da\wedge\frac{dh}{s\tau} .\qquad}     \tag{4}
$$
In fact the wave test before (3) uses the same base form times $du/W$. The equality for $T^\dagger T$ is already an equality of relative holomorphic forms by their injection into cohomology. Wedging with the base volume removes the choice of absolute lift. Finite trace and pullback preserve exactness in the field, in both directions of the transfer. This includes the seven third-order adjoints and arbitrary moving poles.

## Two absolute moments

Use $Y=W/\theta,\ Y_*=\tau/\theta$, and the elliptic differential $\eta_e$ of [equation (3) of the moment calculation](cyclic-prym-wave-moment.md#the-field-and-the-moment). Put
$$
           P=Zh,\qquad Q=Zl,\qquad s^2=1-P^3,\qquad
                   a_2=-3P^2 Q/(2s).
$$
We claim the following identities for **absolute** differentials, allowing all coefficients and $E$ to vary.
$$
 \boxed{\begin{aligned}
 T(\eta_e)&=0,\\
 T(u\eta_e)&=-6Y_*\,dP/s,\\
 T(u^2\eta_e)&=-6Y_*\left(d(Q/s)-\frac{Q}{6s}\,d\log E\right).
 \end{aligned}}                                                        \tag{5}
$$
Thus the two outputs use the elliptic point at infinity and the velocity there. The form in the last line is proportional to $Y_*^2\,d(Q/(sY_*))$.

Here are details applying the [elliptic primitive for a square](cyclic-prym-wave-square.md#elliptic-calculation), now with the multiplier $j=1$ and $A$ cubic. Write $\chi=dA-\tfrac12 A\,d\log E$, prime for $\partial_u$, and for a coefficient derivative $X$ holding $u$ fixed put
$$
 \begin{aligned}
        e_0&=X\log E,\quad
        D_0 f=-A' Xf+\chi(X) f'+A'e_0 f\qquad(f=S,L,M,N),\quad N=-z,\\
        G&=D_0L+(R-g)D_0M+(R-g)^2D_0N .
 \end{aligned}
$$
We have $D_0 S=0$ and $3S\,dH-2H\,dS-SH\,d\log E=K\chi$. Thus (3) of that calculation applies unchanged, being a differential identity independent of the degrees. The numerator $U$ of its relative primitive $(Y_*/Y)(U/F)\,du$ satisfies
$$
        162S^2 U=IHK(2IJ'-3I'J)+SA'(54LF-27I^2J\delta).
$$
There is no pole in $U$ at $S=0$ by (4) there, using $2HS'=-K A'$ at these roots. The numerator on the right has degree at most 42, so $\deg U\le30$. The same simple residue $1/6$ on the chosen sheet, and the character on its orbit, give the sum of the 30 simple-pole forms divided by six up to a multiple of $du/Y$.

Now $G$ has weight at most **six** for weights $(2,1)$ of $(R,u)$. The [coefficient formula](cyclic-prym-wave-moment.md#two-coefficient-extractions) still applies. Namely for $i=1,2$ the functional has value $[R u^{5-i}]G/(9 Z^2)$ on this first variation and $-\lambda^i\eta_e(X)$ on a moving term. The derivative of the regular correction pairs to zero by regularity of $u^i\eta_e$ as an absolute form. This holds with all five raw coefficients independent, since the unshifted elliptic coordinate with numerator $m^2+3zbu$ has order at least three at infinity. Differentiating the primitive therefore gives
$$
         T(u^i\eta_e)(X)=-\frac{2Y_*}{3Z^2}[R u^{5-i}]G .
$$
For power zero the functional vanishes on this variation too. In the interpolation for (9) there the unshifted numerator $2I_e\dot J_e-3J_e\dot I_e$ has degree at most ten and the requested coefficient has degree eleven. Finally
$$
 \begin{aligned}
 [R]G&=A'\big(-Xm+me_0+(Xz-ze_0)g+3zXg\big)-3zg'\chi(X),\\
 [R u^4]G&=9Z^2\, XP/s,\\
 [R u^3]G&=9Z^2\big(X(Q/s)-(Q/s)e_0/6\big).
 \end{aligned}
$$
The last two equalities follow by substituting $s^2=1-P^3$ and $a_2$ above. This proves (5).

## The compact test

Consider a closed point of $\mathcal B$ in the open of (2), over a finite extension $L_0/K_0$. Let $\sigma$ be a holomorphic two-form on a smooth projective model of $L_0$ over $\mathbb C$. Set
$$
 \begin{aligned}
   \xi &= d(l/s)+\frac{l}{s}
                       \left(\frac13\,d\log z-\frac16\,d\log E\right),\\
   T_0&=\operatorname{Tr}_{L_0/K_0}\left(z\tau\,\xi\wedge\sigma\right).
 \end{aligned}
$$
Let $\beta$ send $z$ to $-z$ fixing $x,a$. The existence of a point and weight with
$$
                       \boxed{\quad T_0-\beta^* T_0\ne0 \quad}            \tag{6}
$$
is **equivalent** to the protected certificate. The difference must be a constant multiple of $dx\wedge dz\wedge da$.

Indeed $\beta$ acts by $u\mapsto-u,\ R\mapsto-R$, with $W$ fixed. Lift to $g\mapsto-g(-u),\ A\mapsto A(-u),\ \tau\mapsto-\tau$ with $E$ fixed. Then $J,\kappa$ change sign after the substitution of $-u$, and (2) is equivariant. Thus $l$ stays fixed, $s$ changes sign and the form $z\tau\,\xi$ changes sign. The parity sum of the last line of (5) wedged and traced is $-6(T_0-\beta^*T_0)/(Z^2\theta)$ using common reference scales. The [moment theorem](cyclic-prym-wave-moment.md) proves sufficiency and the assertion about the output line.

For necessity use $T^\dagger T$ on $u^2\eta_e$. Its relative class belongs to the conjugate trace kernel and the equality with $c_0 u^2\eta_e$ holds on absolute forms. Indeed the difference is regular and horizontal on the proper curve and has nontrivial character. A horizontal regular differential has constant coefficients along each fiber and is invariant. As in the [single-group argument](cyclic-prym-wave-contact-trace.md#why-one-such-group-suffices), move the point divisor supplied by the moment theorem away from the finite exceptional images of the correspondence by linear equivalence. Evaluation of a regular absolute differential with trace is unchanged by this operation. Applying $T^\dagger T$ recovers $c_0$ times the original nonzero traced moment. Some closed point of $\mathcal B$ occurring after this transfer works with the pulled-back weight, taking proper trace to its defining field if necessary.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_level.py"
~~~

Use Python 3.10 or later with python-flint 0.9. The [replay](cyclic_prym_wave_level.py) differentiates (1) by solving
$$
            L\,Xg-2A\,XA=XE-(Xq)(g,u)
$$
first modulo $A$. It differentiates all 30 roots by $X\lambda=-XF/F'$ in the finite algebra, and checks (5) in all six directions $z,m,b,c,n,E$ via the unshifted elliptic map. For (3) it computes $\sum X\lambda/\kappa$ with $X=\partial_E$ directly. The rational test gives $-572764122941716992/11515894330137860095$.

In addition use eight sections each at $(x,z,a)=(2,3,1)$ modulo 1009 and $(1,4,2)$ modulo 1013. In each case take the eight rows given by $\tau^5 T(u^j du/W^5)$ evaluated at $\partial_E$, $1\le j\le8$. The determinants are $263,321$ respectively. This tests rank independently of propagation. The data lift over the parameter open since the section solve is invertible and the roots are simple. The two critical level checks are explained in the [root calculation](cyclic-prym-wave-roots.md). These finite checks do not replace review of the geometric arguments.
