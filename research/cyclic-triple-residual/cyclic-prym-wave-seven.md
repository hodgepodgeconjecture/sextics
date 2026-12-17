# A different quartic pencil reduces the wave calculation to seven derivatives

**Equivalent test for review.** The [first pair construction](cyclic-prym-pairs.md) groups the values of $u^3$ at fixed $uw$. Here we group the values of $uw$ at fixed $w^2/u$. This gives a different genus-four family. Its discriminant curve has **three independent elliptic maps** of the required character. We can remove all three. The resulting system for the protected problem has rank seven, with a basis consisting of a form, its three first derivatives and the three derivatives of just **one** of these.

Four of the fixed targets become derivatives in this one direction. We give the full moving-point test below, including the third-order operators. The new sections used to remove the two extra elliptic directions are explicit. We have no relation producing a protected target yet. The [replay](cyclic_prym_wave_seven.py) checks the coordinate identities, sections and ranks. Prepared with OpenAI Codex assistance.

## The smaller system

Let $k=5/7$. Start with three independent coordinates $x,d,f$, and set
$$
\begin{aligned}
 n&=1+x^6,\qquad P=kx+d,\qquad g=(k-2)x-k/d,\qquad z^6=f/4,\\
 h&=kx+(f-1)g,\qquad j=k^2(x^2-1/d)+(f-1)g^2,\qquad
 \chi=f-(4/k^2+1/d)(f-1),\\
 a&=\frac{4n}{P^3f},\qquad b=\frac{z h}{P f},\qquad c=\frac{z^2 j}{P^2 f},\\
 \Psi\,da\wedge db\wedge dc
  &=\frac{dx\wedge dd\wedge df}{P\sqrt{d f}\,(f-1)^{2/3}\chi^{5/6}} .
\end{aligned}                                                        \tag{1}
$$
Here $dd$ denotes the differential of $d$. These shape coordinates are independent. At $(x,d,f,z)=(1,1,4,1)$ the Jacobian determinant of $(a,b,c)$ in $(x,d,f)$ is $-2642815/84934656$. Use $K=\overline{\mathbb C(a,b,c)}$ with the three shape derivatives. Take
$$
 \begin{aligned}
 Q(R)&=-aR^3+(1+R)^2+2bvR(1+R)+cv^2R^2-v^6,\\
 p(v)&=\operatorname{disc}_R Q,\qquad Y^6=p(v),\qquad \phi=dv/Y .
 \end{aligned}                                                        \tag{2}
$$
An equivalent test for the [fixed certificate](../../data/cyclic-triple-residual/instance.rec) is exactness in $K(v,Y)$ of
$$
            \Psi\frac{a\,x^i}{n}\,da\wedge db\wedge dc
                        \wedge\partial_a\phi,\qquad 1\le i\le4.         \tag{3}
$$
One $i$ suffices. Any nonzero constant combination works. Derivatives here fix $v$. In the scalar test at the end the four right sides are $-\partial_a(\Psi a x^i/n)$.

## Pairing over a different base

Use record coordinates $u,v_0,T,x,y,w$, with $y=1$. Write $r=uw$, $Z=w^2/u$, so $u^3=r^2/Z$, $w^3=rZ$. The Jacobian in $u,w$ is $3Z$. Our four labels are $N_i=T x^i y^{5-i}$, belonging to the [26 negative labels](cyclic-prym-wave-targets.md). Vary the homogeneous equation by $\epsilon yN_i/T$, which here changes only $n$ to $n+\epsilon x^i$. Differentiating the simple-pole residue with numerator $T/y$ gives the negative of the desired double-pole residue, modulo exact forms on the function field. This use of the four labels follows the [fixed-member argument](cyclic-prym-fixed.md). We allow arbitrary poles throughout.

Keep $n$ variable in the calculation. For an auxiliary coordinate $s$ write
$$
 \begin{aligned}
 C_0&=v_0^6+T^6+k v_0 xT^3+n,\qquad
 m=-k(v_0+T^3)/(2s),\\
 q&=(Z^3+(kx+s^2)Z+k(T^3+v_0 x))/2,\qquad H=q^2-m^2-C_0,\\
 F&=(r^2/Z+q)^2-(sr+m)^2-H,\qquad L=r^2/Z+q-sr-m .
 \end{aligned}
$$
This $F$ is independent of $s$. Its quartic in $r$ has no cubic term. Every pair over $v_0,T,x,Z$ has nonzero sum, since an opposite pair would force vanishing of the linear term. Write its sum as $sZ$. In a factorization with leading coefficients $1/Z$, comparing the quadratic and linear terms forces the factors $L$ and $r^2/Z+q+sr+m$. Thus $H=0$ gives the six pairs, with $L=0$ selecting the indicated two roots. Everything is taken at separable generic points. For example the quartic at the center comes from the integral sextic by the degree-three monomial quotient.

At those two roots $F_r=2(sr+m)L_r$, so
$$
               \sum_{L=0}\frac1{ZF_r}
             =-\frac1{2sZ L(-m/s)}
             =-\frac1{H_s}.                                           \tag{4}
$$
The first identity is partial fractions for $1/L$. Summing the pair trace back over pairs containing a given root yields twice the original form, since the sum over all four roots vanishes. The finite monomial quotient also has a reverse transfer by normalized trace. This proves both directions on the simple form with numerator $T$.

Put $d=s^2,\ \rho=Z^{-2},\ t=v_0/Z,\ S=T/Z$. Then
$$
 \begin{aligned}
 G&=4H/Z^6=A S^6+B S^3+C,\qquad A=k^2(1-1/d)-4,\\
 B&=2k(1+(P+g t)\rho),\\
 C&=(1+(P+kx t)\rho)^2-(k^2/d)t^2\rho^2-4(t^6+n\rho^3).
 \end{aligned}                                                        \tag{5}
$$
Changing the normal in (4) to $T$ gives the density $T\,dv_0\wedge dZ/H_T$ times $dx\wedge ds$ up to a common nonzero scalar. Since $H_T=Z^5 G_S/4$, the change to $S,t$ leaves $Z^{-3}dZ=-d\rho/2$. Thus the curve form is $S\,d\rho/G_S$ with base volume $dx\wedge ds\wedge dt$. One may pass up and down the square-root extensions by trace.

Apply the [two Prym traces](cyclic-prym-traces.md#the-remaining-prym-line) with the [general normalization](cyclic-prym-pairs.md#normalizing-the-curve-and-canceling-the-square-root). The three normalized parameters $\ell^2,m_{\rm norm},n_{\rm norm}$ there have Jacobian determinant $927$ modulo $1009$ in $x,d,t$ at $(1,1,1)$. In particular the generic formulas apply at our center. With $Q_0=C+\lambda B^2$ the result up to a constant is
$$
      \frac{d\lambda}{
          [\lambda^4(1+4A\lambda)^5\operatorname{disc}_\rho Q_0]^{1/6}} .
$$
The reverse composition on the simple form has multiplier six with the original trace constants. Now $f=1+4k^2\lambda$, $1+4A\lambda=\chi$, $t=zv$ and $R=P\rho$. We have
$$
 Q_0=f(1+P\rho)^2+2h t\rho(1+P\rho)+j t^2\rho^2-4(n\rho^3+t^6)
    =f Q(R).
$$
The discriminant is $f^4 P^6p$. In the volume $dx\wedge ds\wedge dt\wedge d\lambda$, $ds=dd/(2s)$ and $dt$ gives $z\,dv$. Hence $z/f^{2/3}$ gives the inverse square root of $f$ in (1), up to a constant.

The simple form has now become $\Psi\,da\wedge db\wedge dc\wedge\phi$. Its prefactor as a three-form in $x,d,f$ is independent of $n$. Only $a$ in (2) varies, by $a x^i/n$. This gives (3). Finite traces commute with differentiation using the unique extensions of derivations. Changing a lift on a top form adds an exact differential by Cartan's formula. The trace identities hold in families with the same constant multipliers, so their first variations still give both implications. Only finite extensions occur in any proposed identity. In particular the use of $K$ loses no obstruction by normalized trace.

## Two new sections

The shape of the cubic matters. Homogenize (2) using weights $1,1,2$ on variables $w_1,v,R$ respectively. On $R=1$ the polynomial is
$$
     (w_1^3+w_1+bv)^2+(c-b^2)v^2-v^6-a .
$$
This suggests taking $w_1^3+w_1=C_1v+D_1v^3$ to make the polynomial a cube $(A_1+B_1v^2)^3$. Use constants in $K$ satisfying
$$
 \begin{gathered}
 A_1^3=-a,\qquad
 3 A_1^2 B_1(B_1^3+4)=4(c-b^2)(B_1^3+1),\\
 D_1^2=B_1^3+1,\qquad C_1=3 A_1 B_1^2/(2D_1)-b .
 \end{gathered}
$$
Equality follows by comparing coefficients. Back in (2), put
$$
          X=1-D_1v^3,\qquad L=C_1v-1,\qquad Z=A_1X+B_1v^2L .
$$
Then $L^3 Q(X/L)=Z^3$. Also take the point at infinity $(X,L,Z)=(1,0,A_1)$ using the homogeneous evaluation. These are sections on the cubic cover with equation $Z^3=Q$ in affine coordinates.

Use the [elliptic map formula](cyclic-prym-wave-lines.md#the-extra-elliptic-map). For clarity, form
$$
 H_2=Q_R^2-3Q Q_{RR}/2,\qquad J_3=2Q_R H_2-3Q(H_2)_R .
$$
Evaluate their homogenizations of degrees two and three in $R$ at $(X,L)$ and denote the results by $H,J$. Then $J^2=4H^3-27p Z^6$. Each point gives a map from the smooth complete curve of (2) to $E$,
$$
    U=\frac H{Z^2Y^2},\qquad V=\frac J{Z^3 Y^3},\qquad V^2=4U^3-27 .
$$
In terms of total $v$ derivatives, put
$$
 G_e=\frac{(ZH'-2Z'H)p-ZHp'/3}{J},\qquad
 e^*(dU/V)=G_e\,dv/Y^5 .
$$
The last differential is holomorphic, so $G_e$ is a polynomial of degree at most eight. At $(a,b,c)=(8,5,3)$ modulo $1009$ take $A_1=261$ and, after the infinity point, $(B_1,D_1)=(186,257),(307,37)$. The defining roots are simple. The determinant of the first three coefficients of the three $G_e$ is $143$. These choices therefore lift to generic points with independent maps, for instance by étale lifting over the local parameter ring at the test point.

The proper de Rham group in character $\zeta^{-1}$ for $Y\mapsto\zeta Y$, $\zeta$ primitive of order six, has dimension ten by the [same pole count](cyclic-prym-wave.md#the-ten-relative-classes) as before. Here $p$ is degree twelve and squarefree by the replay. The three maps pull the elliptic holomorphic differential into the opposite character. Thus $\phi$ traces to zero for all three by character and holomorphy. The three traces together have rank three there on the full $\zeta^{-1}$ group, by the perfect pairing with the three independent pullbacks of $dU/V$. The pullbacks of the opposite elliptic classes $U\,dU/V$ supply a complementary three-space, by polarization, or by the matrix check below. Both summands are preserved by connection and the latter has a horizontal basis. In particular all derivatives of $[\phi]$ lie in the common seven-dimensional kernel.

## Operators, elliptic projection and moving points

Use the seven words
$$
             \mathcal S=\{\varnothing,a,b,c,aa,ab,ac\}
$$
for shape derivatives of $\phi$. To calculate in the character above, work at order $m=2,3$ in polynomials of degree $\le12m$ times $\phi/p^m$. Use the columns
$$
 \begin{aligned}
 &6(v^i)'p-(6m-5)v^i p', &&0\le i\le 12m-10,\\
 &6^{|s|}p^m\,\partial^s(\phi)/\phi, &&s\in\mathcal S,\\
 &P_e\,p^{m-1}, &&e\text{ one of the three maps}.
 \end{aligned}                                                         \tag{6}
$$
The first row of the display accounts for all exact forms in this range by the same pole count. To obtain the last row, subtract $d(u/(ZY))$ from $e^*(U\,dU/V)$. Choose $u=0$ for the infinity point, and otherwise the polynomial of degree $<3$ with $-p Z'u=G_eH\bmod Z$. Then
$$
 P_e=\frac{G_e H-p(u' Z-uZ')+u Zp'/6}{Z^2}.
$$
The three roots of $Z$ in the nonconstant cases are simple and avoid $p=0$ by specialization. Only double poles are possible there. The subtraction cancels their leading terms and residues are zero, proving divisibility. The degree is at most twelve since $\deg H\le10$ for these two sections and $\le4$ at infinity. The determinants of (6) in the indicated order at the test point are $456,248$ respectively. Thus the seven derivatives indeed give a basis of the kernel.

Reduce the words
$$
                        bb,\ bc,\ cc,\ aaa,\ aab,\ aac
$$
by (6) at their own order, writing $[\partial^t\phi]=\sum_s C_{ts}[\partial^s\phi]$ with the factors of six undone. The elliptic coefficients vanish by trace. Take
$$
      \mathcal L_t=\partial^t-\sum_s C_{ts}\partial^s,\qquad
      \mathcal I_7=\sum_t\mathcal L_t^* K,\qquad
      (h\partial^s)^*g=(-1)^{|s|}\partial^s(hg).
$$
These six relations generate the annihilator as a left ideal. At a given order replace any pair of letters in $b,c$ using a second-order relation. Terms of the same order now have fewer such letters. With at most one of them, every word of length at least three reduces by a third-order relation to strictly smaller orders. Independence finishes the argument.

Use **all** moving terms of [formula (7) and the infinity rule](cyclic-prym-wave.md#the-moving-term), with the coordinates, polynomial and cover of (1)–(2). Thus a finite unbranched position $t\in K$, $Y_t^6=p(t)$, and a divergence-free triple $B_i\in K$ give
$$
 r_t(v)=\frac{Y_t}{6(v-t)}\sum_{i=a,b,c}B_i
 \left( \frac{\partial_i(p(t))}{p(t)}p(v)-p_i(v)-p'(v)\partial_i t\right).
$$
At infinity the leading coefficient varies. With $Y_\infty^6=4c^3-27a^2$ use
$$
        r_\infty=\frac{Y_\infty v}{6}\sum_i B_i
              \left(p_i-p\frac{\partial_i(4c^3-27a^2)}{4c^3-27a^2}\right).
$$
The degree-thirteen terms cancel. Reduce $p\,r_t$ at $m=2$, discarding the exact and all three elliptic columns. With $c_s$ the resulting coefficients of $[\partial^s\phi]$, put $\mathcal R_7(t,B)=\sum_s(-1)^{|s|}\partial^s c_s$.

The test is
$$
   \boxed{\displaystyle
     -\partial_a\!\left(\Psi\frac{a x^i}{n}\right)
          \ \in\ \mathcal I_7+\sum_{t,B}\mathbb C\,\mathcal R_7(t,B) .}     \tag{7}
$$
Indeed the [connection quotient and residue proof](cyclic-prym-wave.md#the-moving-term) applies directly. At infinity $-Y_\infty v\phi$ has residue one on the chosen sheet. The corrected derivative above is the full contribution from that position. One detail is needed for several elliptic maps. On **all** relative classes, including classes with residues, use the operator
$$
                          L=\sum_e e^*e_* .
$$
It commutes with the three connections by finite pullback and trace. It also preserves character, since $Y\mapsto\zeta Y$ acts on each $E$ by $(U,V)\mapsto(\zeta^{-2}U,-V)$. On proper cohomology $L$ is positive semidefinite for the Hodge metric, since pushforward and pullback are adjoints. Its kernel is the common trace kernel and its image is the sum of elliptic pullbacks. Its eigenvalues there are constant by horizontality, as can also be seen on a smooth complex fiber after spreading the finitely many data. Take the polynomial $\prod_{\mu\ne0}(1-L/\mu)$ for the distinct nonzero eigenvalues on proper cohomology. It acts on the unrestricted field group and commutes with differentiation there. On second-kind outputs it projects exactly as in (6). In particular the projected moving contribution is still a sum of connection images on the field, since one applies the polynomial also to the inputs with poles. This proves sufficiency of discarding the three columns. Necessity follows by the same operation on an arbitrary solution since it fixes all the target classes.

This reduces the number of independent derivatives in the full calculation. A useful next step is to exploit the fact that all four targets in (3) vary only the constant term on the $R=1$ chart. The extra sections alone persist under that variation, so their constant elliptic pullbacks cannot supply the relation.
