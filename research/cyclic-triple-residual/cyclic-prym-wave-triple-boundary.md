# Lifting the six residues and five absolute tests together

**Construction for review, over $\mathbb C$ at $k=5/7$.** Use the [43 equal-$W$ triples](cyclic-prym-wave-triples.md#forty-three-triples-with-a-common-sheet-value). We construct a common closed meromorphic two-form on each unordered triple, the same for its three positions, with the following properties after the physical trace.

1. It realizes the five [absolute tests](cyclic-prym-wave-moment.md#five-tests-on-the-proper-curves) of the compact variation $\dot q_{\rm cubic}=Ru^3$ in the cubic coordinate of the [velocity table](cyclic-prym-wave-targets.md#the-26-right-sides). Below we reserve $R$ for the elliptic scale.
2. It is regular at **all** places over $x=\infty$ for general $z,a$. Its six individual [slope residues](cyclic-prym-wave-slopes.md#the-construction-problem) are $1/(54\xi^2)$.
3. We may prescribe arbitrarily many finite orders there by the formal construction below. Alternatively we can also keep the nonzero class of a logarithmic input after all the adjoints. That input is outside the compact image.

One feature of the formal construction is regularity along a **complete** auxiliary curve of genus 13 for general $q$, after the indicated rescaling in the normal direction. It uses an absolute lift at three moving branch points. We do not obtain an extension over all $q$ or a global holomorphic two-form. The field identities therefore leave the [protected problem](../../data/cyclic-triple-residual/instance.rec) open. Even a simultaneous meromorphic match of these tests and residues does not ensure the last scalar in [equation (8)](cyclic-prym-wave.md#the-moving-term).

[Exact and modular checks](cyclic_prym_wave_triple_boundary.py). Prepared with OpenAI Codex assistance.

## The branches at infinity

Use $Z,\theta,G,m,L,c,I,J,\Delta,W,R,H,g,b$ of the [triple calculation](cyclic-prym-wave-triples.md#moving-the-triples). In particular $G=27z^2$, $R=ZW/\theta$, $H=R^6=z^2\Delta$, $w=z^2-4$. Put
$$
\begin{aligned}
 s&=1/x,\quad v=su,\quad t=s^3/G,\quad
  T_z=6z(w+2k),\quad q=\frac{a T_z}{w-4ak^2},\\
 \mu&=sm=k+s k^2 q w/T_z,\qquad l=sL=k^2 q+3zk s,\\
 c_0&=s^2c=\frac{k^2}w\left(1+\frac{q(w+2k)}{6z}\right),\\
 i&=s^2I=\mu^2+l v,\qquad
 j=s^6J/G=v^6+1+s^6+s^2 c_0 v^2+t(2\mu^3+3\mu l v),\\
 \delta&=4t^2 i^3-j^2=27t^2(sR)^6.
\end{aligned}                                                         \tag{1}
$$
The last identity is on the wave cover. With $\bar g=sg$, $\bar b=s^3 b$, the three positions satisfy
$$
        j=t(\bar g l v+\bar b),\qquad
        4i^3-(\bar g l v+\bar b)^2-27s^6 H=0.                           \tag{2}
$$
Work first with $q,z$ independent and general.

For a three-element subset $S$ of the six roots of $\xi^6=-1$, let $T,P,V$ be its elementary symmetric functions, and put
$$
 D_S=3+qT,\qquad C_S=4(1+q^3 V)D_S-(3-q^2P)^2 .
$$
There are 40 branches with these limiting sets. For each take both signs of $g_0$ and all six sheets of $r$, with
$$
 \begin{aligned}
    g_0&=\bar g(0)/k,\quad b_0=\bar b(0)/k^3,\quad r=(sR)(0)/k,\\
    g_0^2&=4D_S,\qquad g_0 b_0=6-2q^2P,\qquad r^6=C_S/(27D_S).
 \end{aligned}                                                        \tag{3}
$$
Indeed the three first equations of (2) start with simple roots independent of $\bar g,\bar b$. The sum, pair sum and product from the second equation determine $\bar g,\bar b,s^6H$ successively with invertible diagonal at the limit. This gives simple formal branches.

The other three have $\bar g=s^3g_*$ and $\bar b=b_*/s^3$. The limiting sets are $\lambda S$, where
$$
               \lambda T=-3/q,\qquad b_*(0)=G(1-\lambda^6).
$$
Exclude the two equilateral triples, and divide the other 18 by simultaneous sixth-root rotation. Indeed the first equations now start with $v^6+1=b_*(0)/G$. The sum varies with nonzero derivative in $b_*$, the pair sum determines $g_*b_*$, and $s^{12}H$ has limit $-b_*(0)^2/27$. Thus these branches also lift simply. They have no prescribed slope. This accounts for all 43 choices before the six sheet values. In particular $W$ has pole order one on the 40 and two on the other three.

## The leading elliptic differential

For $S=\{\xi,y,h\}$ put
$$
 P_{S,\xi}=(\xi-y)(1+qh)^2+(\xi-h)(1+qy)^2,\qquad
 \ell_S=\partial_q\log r=\frac{C_S'D_S-C_S T}{6C_S D_S}.
$$
On the ordinary 40 branches the elliptic coordinates $I/R^2,J/R^3$ limit to $(1+q\xi)/r^2,(b_0+g_0 q\xi)/r^3$. The **restriction** of $\eta$ to $s=0$ is
$$
       \eta_\xi=\frac{r(\xi-2(1+q\xi)\ell_S)}{b_0+g_0 q\xi}\,dq
                    =\frac{2rP_{S,\xi}}{g_0 C_S}\,dq .                \tag{4}
$$
The second equality follows by expansion using (3).

For any $C_3,C_1$ set
$$
            c_S=-\frac{C_3T(T^2-4P)}{1620}
                       +\frac{C_1T(1+2V^2)}{324}.
$$
Then
$$
 \sum_{S\ni\xi}c_S P_{S,\xi}
                  =\frac1{54}\left(\frac{C_3}{\xi^2}+
                                           \frac{C_1}{\xi^4}\right).  \tag{5}
$$
For a direct check put $y=\xi Y,h=\xi H'$ and sum the first summand of $P_{S,\xi}$ over ordered distinct sixth roots of unity $Y,H'$ different from 1. The sum of $Y^a H'^b$ is $m(a)m(b)-m(a+b)$ for $m(a)=6[6\mid a]-1$. Reduction by $\xi^6=-1$ gives (5).

In fact the 20 columns $(P_{S,\xi})_\xi$, zero off $S$, have rank 15 in the three powers of $q$ at the six positions. Each power sums to zero over the positions by (4). The replay takes a rank over $\mathbb F_{1009}$ where the sixth roots split, proving the lower bound by reduction from the cyclotomic integers. Thus at generic $q$ these columns span all vectors with zero sum.

## A frame for the five tests

Use the log basis $ds/s,dq,dz$ on the base. Write
$$
 \mathcal A=2i\,dj-3j\,di-2ij\,d\log t,\qquad
 \omega_f=\frac{[f\mathcal A]_{\delta}}{81t(sR)^5},
 \qquad f=P_f+jB_f,\quad \deg P_f,\deg B_f\le5 .                       \tag{6}
$$
The brackets mean coefficientwise remainder in $v$. Without reduction the form is $f\eta$. Reduction gives the required congruences at the branch, and the vertical coefficient of $\mathcal A$ is a unit modulo $\delta$ generically. Indeed at a root the derivative of $\delta$ is proportional to that coefficient with nonzero factor, since $i,j$ are units there. Thus this parametrizes the [regular absolute differentials](cyclic-prym-wave-moment.md#five-tests-on-the-proper-curves) upon imposing degrees at most eight on the $dv$ coefficient and ten on each horizontal coefficient. There are six forms including $\eta$. In our sums $\eta$ itself gives zero by collinearity.

For the three horizontal conditions one can use $\mu,l,s^2c_0$ as independent directions holding $t,s^6$ fixed. In fact scale $v$ by $(1+s^6)^{1/6}$ and divide $j$ by $1+s^6$. Absorb $t/(1+s^6)$ into $\mu,l$ by weights $1/3,2/3$, also scaling $l$ and $s^2c_0$ by the relevant powers of the $v$ factor. The resulting three coordinates give the [wave shapes](cyclic-prym-wave.md#the-ten-relative-classes) up to constants, with independent actual derivatives. The change from scaling $v$ adds at most $v$ times the reduced vertical coefficient of degree eight. Consequently we can use the rows
$$
        2ti(6\mu^2+3lv)-6\mu j,\quad
        6ti\mu v-3vj,\quad 2iv^2 .
$$

At $s=0$, $j=p=v^6+1$, $\delta=-p^2$. The first two horizontal equations give $P_{f,5}=P_{f,4}=0$. For $P_f=0$ put $\widetilde B=[(1+qv)B_f]_p$. The third horizontal equation kills coefficient three of $\widetilde B$. The vertical equations kill coefficients three through five of $[v^5\widetilde B]_p$. This leaves precisely $\widetilde B$ in the span of $v,v^2$. We may therefore use the four low coefficients of $P_f$ and coefficients one and two of $\widetilde B$ as parameters in a regular system near the limit. For the first four basis elements prescribe $P_f$ in low degrees to be $v^m$, $0\le m\le3$, with the last two parameters zero. The first three are unchanged. For the other two elements prescribe only the $\widetilde B$ slot $h=1,2$, then **divide the resulting $f$ by $t$**. Call them $f_h^*$.

Before this division $P_f$ for the last two is divisible by $t$ with $P_f/t$ vanishing at $s=0$. Indeed $j^2=O(t^2)$ modulo $\delta$, so the first two horizontal rows force divisibility, treating $\mu,l,t,s^2c_0,s^6$ as independent. In first order in $t$ at the limiting parameters the possible terms from $B_f$ use $[i B_f]_p=k^2v^h$ times a polynomial of degree at most one and then $p$, giving no degree eleven. Thus the coefficient of $t$ there vanishes.

In (6) on an ordinary branch the limits in the log basis are
$$
 \begin{array}{ll}
       \xi^m\eta_\xi & (0\le m\le3),\\[2mm]
       -2k^3 r\xi^h\left(ds/s+d\log r-\tfrac13 d\log G\right)
                                                  &(f_h^*,\ h=1,2).
 \end{array}                                                          \tag{7}
$$
For the first four, subtracting the polynomial quotient times $t(sR)/3$ costs order $t$. For the last two the unreduced expression limits to $k^3(b_0+g_0 q\xi) B_f(0,\xi)\eta_\xi$ using $B_f$ before division. The quotient of $j B_f\mathcal A$ by $\delta$ in the horizontal directions limits to $B_f(3\,di+2i\,d\log t)$ at fixed $v$. Subtract this times $kr/3$. The $di$ term cancels and $dv$ restricts to zero in the log basis at the limit. This proves (7).

Use units $ds\wedge dz\wedge da/(Z^2\theta)$ for the answers and **sum** the triples and their three positions, divide by six for the $W$ sheets and average parity with the common reference scales. For the specified variation the desired functional in these units is
$$
          \frac19 [v^{11}]\left[f v^3(2t\mu i-j)\right]_\delta .      \tag{8}
$$
Indeed $\dot I=3zu^3,\ \dot J=3m\dot I$. Apply the [coefficient extraction](cyclic-prym-wave-moment.md#two-coefficient-extractions) with the extra multiplier $f$ at the roots, using $dx=-ds/s^2$. This fixes the normalization to $-1/9$ for $v^2$ and gives zero for $1,v$. The limits for $m=3$ and $f_h^*$ are $0$ and $2k^3[h=2]/9$. For these use $j^2=4t^2i^3$ modulo $\delta$ and the preceding limit of $P_f/t$ for the last two.

## The mixed coefficients

Use
$$
 \begin{aligned}
  a&=\frac{qw}{T_z+4k^2 q},\qquad F=T_z+4q(w+k^2),\\
  \psi&=\frac{\partial_q a}{Z^2\theta},\qquad
       \psi^6=\frac{6^3(w+2k)^3}{q^4 z w F^5},
       \qquad \psi\,dq\wedge dz=-\frac{dz\wedge da}{Z^2\theta}.
 \end{aligned}                                                        \tag{9}
$$
At each order $n\ge0$ add
$$
      d(s^{n+1}\beta),\qquad
       \beta=\frac{\psi}{r}\left(H_S\,dz+B_S\,dq\right)                 \tag{10}
$$
on the ordinary 40 with their sheet choices. The coefficients may depend on $g_0$ and we set the other three branches to zero. Use the same $H_S,B_S$ for all sheets. Indeed $\psi/r=k(\partial_q a)/(z(sW)(0))$ uses only actual data. Choose $B_S$ by the **same linear rule** for all $H_S$, given below.

Split $H_S$ into odd and even parts in $g_0$. At order zero take
$$
 \begin{aligned}
 H_S^{\rm odd}&=-c_S g_0 C_S/4,\qquad C_3=1,\quad C_1=0,\\
 H_S^{\rm even}&=-D_SC_S\,
        \frac{45TP-249V+q(-42T^4+340TV)}{198288}.
 \end{aligned}                                                        \tag{11}
$$
For the first four forms (7) only the odd part contributes. At $\xi$ summing both signs and dividing the sheet sum by six gives $-c_S P_{S,\xi}$ at order zero. The sign is reversed for the slope residue, since $x=1/s$ and its definition has a minus. This gives all six values by (5), and gives (8) at order zero for $m=0,1,2,3$. At order $n$ the same matrix applies to the odd correction with factor $n+1$. It surjects onto the last three of these four entries by the rank 15 calculation and polynomial interpolation.

Write $U_h=\sum_{\xi\in S}\xi^h$ and impose $\sum_S U_h H_S^{\rm even}=0$ for $h=1,2$. By (7) only the even part contributes to the last two forms in order $s^n$. Before taking the coefficient, the leading term for a single sign and set is
$$
     -2 k^3 r U_h s^n ds\wedge
        \left(d\beta-(n+1)(d\log r-\tfrac13 d\log G)\wedge\beta\right).
$$
After summation all derivatives of $H_S,B_S$ drop out by the two imposed zero sums and the common linear rule. The same holds for the derivatives of $\psi,G$. In the units of (8) this leaves
$$
                 -4 k^3(n+2)\sum_S U_h H_S^{\rm even}\ell_S.           \tag{12}
$$
In (11) the zero sums hold and the sum in (12) is $-[h=2]/36$. These polynomial identities after cancellation follow by summing over distinct roots. Explicitly, for a monomial of degrees $a,b,c$ in three ordered roots use $b_j=6(-1)^{j/6}$ for $6\mid j$ and zero otherwise. The sum is
$$
 b_a b_b b_c-b_{a+b}b_c-b_{b+c}b_a-b_{c+a}b_b+2b_{a+b+c}.
$$
Divide by six on symmetric polynomials. The replay checks the identities exactly. Thus (12) gives both required remaining limits. At every higher order the columns $(U_1,U_2,\ell_SU_1,\ell_SU_2)$ have rank four over the function field, checked at $q=1$ modulo 1009 with all denominators units. This proves the needed nonvanishing in characteristic zero. We can solve for the even corrections too. These are algebraic linear systems at each step, without integration in $z,q$.

## Regularity over a complete curve

For generic $q$, take the complete smooth curve in $z,\psi$ of (9). It has genus 13. There are three simple poles of $\psi^6$ at $zw=0$, two triple zeros at $w+2k=0$ and three poles of order five at $F=0$, with infinity unramified. This gives $2g-2=-12+6\cdot5+2\cdot3$. In particular $\psi\,dz$ is relatively regular. To handle absolute forms choose $B_S$ of degree at most two in $z$ by
$$
                  B_S\equiv H_S F_q/F_z \pmod{F}.                     \tag{13}
$$
Here $F_z$ denotes the partial derivative, a unit modulo $F$ for general $q$. The resulting one-form in (10) has no pole along $F$. Indeed $dz+(F_q/F_z)dq=dF/F_z$. Equivalently in $d\beta$ the apparent denominator $F$ cancels since $F_q H_S-F_z B_S$ vanishes there.

For a precise regularity statement take the rational divisor on the $z$ line
$$
        \mathcal B=[0]+[\infty]+[w+2k=0]+\tfrac12[w=0].
$$
Pull back to the curve, making the coefficients integral. At each point write $s=\lambda\tau$ with $\lambda$ a local equation of this pullback. We claim that the formal primitives and their differentials are regular in this normal coordinate, including $dq$ components over a base open. One may use local powers of the fixed factors, taking square roots at $w=0$.

Here are the pole bounds. Write $E_0$ for the reduced support of $\mathcal B$. At step $n$ we can take the pole divisor of $H_S$ in $z$ bounded by $n\mathcal B+E_0$. This includes $n=0$. In fact the coefficients of (8) and those of the evaluated forms (6) in $ds/s,dq$ have poles bounded by $j'\mathcal B$ in order $s^{j'}$. For the $dz$ coefficient allow one extra pole at each finite point of $E_0$ and require the bound at infinity reduced by one. To see this, the variables $\mu,l,s^2c_0,t,s^6$ have the first bounds by (1). The implicit solutions of (2), frame solves and divisions by units have them too, since the initial systems depend only on $q$ and constants. The apparent division by $t$ in the last two tests is removable in those variables, by the argument proving (7) and by $j=t(\bar g l v+\bar b)$ on each position. In evaluating $\eta$ one can use the regular elliptic coordinates on those branches. Differentiating in $z$ costs at most the stated extra simple poles and improves the order at infinity. This also holds for the $dz$ part of $d\log t$.

Wedge a test with (10) and divide by the units in (8). The terms involving derivatives use
$$
 \partial_q H_S+(\partial_q\log\psi-\ell_S)H_S
             -\partial_z B_S-(\partial_z\log\psi)B_S .
$$
There is no new pole at $F=0$ by (13). At finite points $B_S$ is polynomial and at infinity its degree at most two costs at most one extra pole after a $z$ derivative or multiplication by the $dz$ coefficient just bounded. Thus the error at each following step $n$ has bound $n\mathcal B+E_0$. The linear solves (5), (12) use matrices depending only on $q$, proving the induction.

Finally $\lambda^{n+1}\psi H_S dz$ is regular. At finite points of $E_0$ count the order of $dz$ on the cover as well, with ramification six at $zw=0$ and two at $w+2k=0$. At infinity $\psi$ has order two. The term $\lambda^{n+1}\psi B_S dq$ is regular there and at the finite points too. The assertion at $F$ has already been proved. This establishes the claim for the formal primitives, hence for their differentials. The estimates concern the rescaled neighborhood of these branches. They make no assertion of convergence or of extension through the excluded parameters.

## Back to algebraic weights

The formal interpolation gives an actual closed meromorphic solution of all five **field identities** (8), with any prescribed finite initial segment of the constructed weights. Here are the descent and approximation details.

Take the finite étale algebra of triples and $W$ over $\mathbb C(x,z,a)$. Its completion at $s=0$ splits as above after a finite extension of the residue field. The construction is compatible with permutations of the positions and changes of $W$ sheet. Average the solves over the finite residue field extension after taking a normal closure, and over parity, so the prescribed jets descend. In parity $z,q,v$ change sign, $g_0$ stays fixed, and $T,V$ change sign. Both entries of (11) change sign as do $dz,dq$. The ratio $\psi/r$ is unchanged in the actual data. The prescribed tests and residues thus survive these averages. Linear solves at later steps can always be averaged, as the entire system is equivariant. Reference radicals pose no problem since (6) and its target have the same character under a change of scales.

By weak approximation in the finite algebra, choose one algebraic one-form approximating the formal primitives at all places to sufficiently high order. For example expand the element of the completed algebra in a fixed field basis and truncate the Laurent coefficients on the base. Take its differential. The error in the five tests now has arbitrarily high order. The [exact correction of five tests](cyclic-prym-wave-triple-rank.md#matching-the-five-tests) on these very triples is a linear differential operator of finite order on that error after choosing the field minors. Indeed it uses only linear solves, the connection and exterior differentiation. Thus it loses at most a fixed number of orders at each of the finitely many places. This remains true after changing frames and normalizations. Descend any splitting field used for the correction by the normalized trace and take the same sheet and parity projections. Choosing the approximation close enough gives (8) exactly while preserving any fixed finite jet on every branch. This proves the assertions on the meromorphic exact form. Weak approximation alone gives no control near the special $z$ values of the preceding formal result.

For a nonzero class one can first insert the difference of the [logarithmic seeds](cyclic-prym-wave-triples.md#a-nonzero-class-after-the-full-trace) with thresholds 66 and 67. It vanishes to positive order at all the above places, since $W$ has a pole. It retains the genuine coefficient pole of the first seed. At $(2,3,1)$ modulo 1009 there is no sheet with $W^6=67$ by the gcd check, so the same smooth lifting argument applies. For arbitrary jet precision, use instead the first seed minus a linear combination at sufficiently many other thresholds with no such sheet at the characteristic-zero lift. There are only finitely many forbidden values at the lift. Vandermonde interpolation makes the expansion in $1/W^6$ vanish to any fixed order. This preserves the pole and the global logarithmic property before exact correction. Now include this seed in the error calculation and correct as above. The final input retains its nonzero class modulo the wave and seven adjoints. The pole of the logarithmic representative excludes compact origin even though all five tests on the adjusted input agree with the specified compact values.

A natural next question concerns the critical values of $F=0$ over $q$. The mixed lift (13) uses $F_z^{-1}$. A two-form with a **nonzero restriction** to the surface $s=0$ could also use the $ds$ component of $\eta$ there. This gives another way to obtain the same residues where (13) degenerates.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_triple_boundary.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. The replay checks (4), (5) and the four even sums exactly, the ranks and the gcd by finite reduction, and the regularity equations, reductions and leading signs independently at a finite test. The formal lifting, descent and compactness arguments are for mathematical review.
