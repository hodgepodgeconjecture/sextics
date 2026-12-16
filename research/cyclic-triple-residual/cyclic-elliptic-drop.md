# A rank-three degeneration with six moving parameters

**Result.** For the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) the first divided equation at a maximal isotropic three-space has a six-dimensional component. The images move and are birational to the smooth elliptic source. On an open part the coefficient equations lift through modulus **625**, with zero variation of the ambient polynomial. At the next digit a local coefficient rules out **every** lift through these reductions, including ramified lifts. The [replay](cyclic_elliptic_drop.py) reads the fixed instance, checks the polynomial identities, and gives a point and two successive corrections.

The construction uses four common zeros of two of the projected sections. We will also show that, for this plane, four distinct common zeros over unramified values of the pencil cannot yield a birational lift, for **any** choice of the four points. The exceptional case with a branch value calls for a separate test. These are mathematical arguments for review. No trace or certificate in characteristic zero follows from a solution at finite precision.

## 1. The rank-three equation

Use the [elliptic normal chart](cyclic-elliptic-normal.md) with smooth reduction, and write $\mathcal L$ for the degree-six bundle. Work over a valuation ring at five, with $v(5)=1$, allowing arbitrary finite ramification and residue extensions. Use an integral frame of global sections. A reduced matrix of rank three has maximal totally isotropic column space $N$ for the form $(x,y)\mapsto x^{[5]t} y$ by the invertible relation of the previous note. Such a space is defined over $\mathbb F_{25}$ since $N^{[5]}=N^\perp$, whence $N^{[25]}=N$.

For any integral lift of a basis of $N$, the transverse coefficients of the ambient coordinates have valuation at least one. Indeed, otherwise divide by the smallest positive order of the transverse coefficients and reduce. The error on the lifted plane has order at least one. The linear term gives a nonzero relation
$$
                    p_1^5 Q_1+p_2^5 Q_2+p_3^5 Q_3=0
$$
where the $p_i$ are independent sections of $\mathcal L$. The transverse pairing with the three fifth-power rows is invertible. The relation matrix would have rank at most three, contradicting [uniqueness and invertibility](cyclic-elliptic-normal.md#2-one-universal-relation-at-five). This also proves uniqueness of the transverse correction in the first divided equation. The space available for this correction has dimension 18 in the 36-dimensional target.

Here take the plane
$$
                         x=j u,\quad y=jT,\quad w=-jv,\qquad
                         j^2=-1,\quad j\equiv2\pmod5 .
$$
Write $e=5$ and use the following local coordinates, in which $q$ denotes a **section**. The protected pole parameter stays one. The capital letters $A,B,C$ below are correction sections.
$$
  p=u+eA,\qquad T=q-eB,\qquad r=v+eC,\qquad
       (u,v,T,x,y,w)=(u,v,T,jp,jq,-jr) .
$$
The exact equation $\Phi=7F_*/e=0$ becomes
$$
\begin{aligned}
 \Phi={}& u^3T^3-u^3vpq+uq r(up r-vq^2)+T^3q(ur-vp)\\
 &-\frac7e\big(p^6-u^6+q^6-T^6+r^6-v^6\big).
\end{aligned}                                                       \tag{1}
$$
After division the expression is integral. Its reduction is
$$
 G=u^3q^3-u^4vq+u q(u^2-q^2)v^2
       =2(u^5 A+q^5 B+v^5 C) .                                      \tag{2}
$$
The four distinct linear factors of the coefficient of $v^2$ are the reason for this choice of plane.

## 2. The six parameters

Suppose the common divisor $\Delta$ of the reduced $u,q$ has length four and $v$ has no zeros on it. Write $u=Ds,\ q=Dt$ where $D$ cuts out $\Delta$. The residual sections $s,t$ give the complete degree-two pencil $\mathcal K=\mathcal L(-\Delta)$ on the elliptic curve. Equation (2) forces $C$ to vanish on $4\Delta$, hence $C=0$. It also requires
$$
       D\mid R=st(s^2-t^2),\qquad
       2(s^5 A+t^5 B)=(R/D)v^2-s^4t v+D s^3t^3 .                     \tag{3}
$$
Here divisibility is on the elliptic curve. In general one can choose four individual points of the eight zeros of $R$.

Take $D=st$, so $\mathcal L=3\mathcal K$ in additive notation. Use the double cover $Y^2=H(s,t)$ with $H$ a smooth binary quartic. In the coordinate $x=s/t$ of the pencil write $H=\sum_{i=0}^4 h_i x^i$ and
$$
             v=a(x)+Y b(x),\qquad b=1+\beta x .
$$
We have used the scale of $Y$ and require $1+\beta^2\ne0$. In the chart $t=1$ the section $A$ has form cubic plus $Y$ times linear, and likewise $B$. Thus the right side of (3) must have zero coefficients at $x^4$ in the even part and $x^2,x^3,x^4$ in the odd part. The odd conditions are solved by
$$
 a=d\beta+\tfrac12+\frac{d}{1+\beta^2}x+
       \left(\tfrac12+\frac{d\beta^3}{1+\beta^2}\right)x^2+d x^3 .
$$
The even condition determines $h_4$ with coefficient $-1$. This gives freely varying $d,\beta,h_0,h_1,h_2,h_3$ on the open with smooth cover, unramified fibers at zero and infinity, and $v$ nonzero there. The remaining coefficients determine $A,B$ uniquely.

These are six image parameters. The ratio $u/q$ recovers the pencil coordinate on the curve. The function $v/q$ recovers $Y$ over that coordinate, so the map is birational. The trace and discriminant of the two values of $v$ recover $a$ and $b^2H$ after fixing $u=x^2,q=x$. Factoring the latter gives only finitely many choices with the normalization above. The numerator $u^3 x_{\rm ambient}^3$ restricts to a nonzero multiple of $u^6$ at this reduction.

### A regular point of the divided system

Use $d=0,\ \beta=1,\ H=1+x^2+x^3+x^4$ in characteristic five. With columns $1,x,x^2,x^3,Y,xY$ in that order the six rows are
~~~text
u    0 0 1 0 0 0
q    0 1 0 0 0 0
v    3 0 3 0 1 1
A    0 2 4 3 0 0
B    0 4 0 2 2 2
C    0 0 0 0 0 0
~~~
The three projected sections are independent and the six rows have rank five. The Jacobian of (2) in the 36 row entries and five quartic coefficients has rank 30. These 41 variables have five redundant dimensions, from the base projectivities, the scale of $Y$ and the overall frame scale. The double cover presentation is locally complete. The bundle of degree two whose cube is $\mathcal L$ can be chosen étale locally by division by three, and its sections realize this presentation. On the indicated birational locus the presentation choices have finite stabilizers. Hence the tangent dimension modulo these choices is six, exactly the dimension already constructed.

With $C$ fixed at zero the derivative has rank 24 even with $H$ fixed. It fills $H^0(\mathcal L^6(-3\Delta))$, since every derivative vanishes on $3\Delta$ and this space has dimension $36-12=24$.

### Two more digits

On the open with these ranks, lift the sections and quartic arbitrarily, initially taking $C=0$. The first error $\Phi/e$ modulo five vanishes on $3\Delta$. Indeed the first variation of the quartic in $u,q$ has order at least three there, and the binomial corrections to the pure terms have order at least four. Equivalently one can start with the displayed polynomial formulas for $u,q$ over the lift. Use the rank-24 derivative to kill the error.

The next error $\Phi/e^2$ modulo five also vanishes on $3\Delta$. In the local coordinates below, the intercept at a root of either type is already $O(e^2)$ from the cubic coefficient modulo $e^2$. Its slope is $O(e)$. Substitution in (1) gives coefficients of degrees zero through two divisible by $e^3$. The rank-24 derivative supplies another correction, still with $C=0$. This proves existence through $e^3$ for $\Phi$, hence $e^4=625$ for $7F_*$. These assertions can be read over the unramified integers with the desired perfect residue field. They concern the coefficient equations. The original coordinate frame is singular in reduction.

## 3. Local constraints for any four distinct shared zeros

We work with integral arcs, keeping all six rows and the source free. The pencil is only required on the reduction. Assume the four points of $\Delta$ are distinct. Write $O(e^n)$ for valuation at least $n$, using the minimum valuation on coefficients for a section. All estimates through the obstruction at infinity need only $\Phi=0\bmod e^4$. For the later compatibility use $\Phi=0\bmod e^5$.

Use a frame near each point and move the center to the nearby simple root of $q$ when $t\ne0$, or of $u$ when $t=0$. Take that section itself as local coordinate $z$. Write the other section as
$$
          c+a z+b z^2+\cdots,\qquad
          c\equiv0,\quad a\equiv\sigma
$$
in the residue field. Here $\sigma=0$ when $s$ or $t$ vanishes, and $\sigma=\pm1$ otherwise. The value of $v$ is a unit. On setting $C=0$ in the mixed part of (1) the result is
$$
        u^3(q-eB)^3-u^3v(u+eA)q+
        v^2u q\big(u(u+eA)-q^2\big)-e v A q(q-eB)^3.                 \tag{4}
$$

Here are details of the order bounds. They avoid any assumption of unramified *coefficient* lifts.

* Let $\epsilon=|e|$, $N=\|C\|$ and $m$ the largest size of the four intercepts. Values and first derivatives at the four centers detect $C$ by a unit minor, since $8>6$. The terms involving $C$ start with $-42 v^5 C$, with the other coefficients $O(\epsilon N)$ in absolute size. Hence $N=O((m+\epsilon)^3)$ by the constant and linear terms of (4) and the pure powers. The cubic coefficient gives $m=O(\epsilon+N)$ by the simple slope roots of the quartic. Indeed its term linear in the intercept is the derivative of the quartic at the slope times $v(0)^2$, a unit. All other terms have bounds $O(m^2+\epsilon+N)$. Thus $m=O(\epsilon)$ and $N=O(\epsilon^3)$. Degree four then gives $a-\sigma=O(e)$.
* At the two zero slopes the cubic coefficient now gives $c=O(e^2)$, since the first quartic perturbation is $e v^2 u^2 q A$. At $\sigma=\pm1$, with $q=z$, the cubic and quadratic coefficients give $2c+eA(0)=O(e^2)$ and $\sigma(3c^2+2eA(0)c)=O(e^3)$. Hence $c^2=O(e^3)$ there and the reduction of $A$ vanishes. In these comparisons factors of $v(0)^2$ are units.
* It follows that $C=O(e^4)$. In the first-jet test the constant terms independent of $C$ are now $O(e^5)$ or smaller. The first derivatives are $O(e^4)$, since the quartic contributes at worst $c^3$ and $e A(0)c^2$, and the remaining terms in (4) and the pure powers have the asserted bound. The earlier unit minor works again.

### A point over infinity

Here $u=z,\ q=c+a z+b z^2+\cdots$. Use the leading terms $a=eL,\ c=e^2 N_0$ and substitute $z=eZ$. In total order five the coefficients of $Z^4,Z^3,Z^2$, after division by $v(0)^2$, are
$$
             L+A_0 b,\qquad N_0+A_0 L,\qquad A_0 N_0,
              \qquad A_0=\overline{A(0)} .
$$
Indeed the pure sixth powers contribute in degrees $0,1,5$ only in this order. A correction $C=O(e^4)$ does not enter these three coefficients. This proves
$$
                               b A_0^3=0.                            \tag{5}
$$
Only coefficients of $z^4,z^3,z^2$ through orders $e,e^2,e^3$ were used. For a point unramified over infinity, $b$ is a unit since $q/u=t/s$ has a simple zero there. Also (3) gives $2s^5 A_0=(R/D)v^2$ with unit right side. This is impossible. In particular the six-dimensional family of Section 2 cannot lift even through modulus $3125$ for the original polynomial. The obstruction applies to all choices of earlier corrections.

### Other points

At $s=0$ use $q=z$. The quadratic coefficient in order $e^3$ gives $-3v(0) A_0 B_0^2=0$, from the last term of (4). Here $B_0=\overline{B(0)}$. To see this, $c=O(e^2)$ and $a=O(e)$ make the quartic contribution to this coefficient $O(e^4)$, and the pure quadratic term has the additional factor five from $\binom62$. If unramified, $B_0$ is a unit by (3), so $A_0=0$.

For the remaining argument suppose no point of $\Delta$ lies over infinity and all four are unramified. At all four centers $A_0=0$ and $c=O(e^{3/2})$ or smaller in absolute size. Put $C_4=\overline{C/e^4}$. Its values vanish by the constant term. The derivative of (1) in order $e^4$ gives
$$
                    v(0)^5 C_4'(0)+B_0^5=0                          \tag{6}
$$
in residue coordinates. Indeed $c^3$ and $e A(0)c^2$ now have valuation strictly greater than four, the last term of (4) has zero leading derivative since $A_0=0$, and the two surviving binomial terms both have coefficient $-42$. Write $C_4=D(\gamma s+\delta t)$. Since $z=q=Dt$ on the reduction, $C_4'(0)=\gamma s/t+\delta$. At $s/t=0,\pm1$ taking fifth roots in (6) and using (3) shows that for some constants $\lambda,\mu$
$$
       U=(R/D)v \quad\text{satisfies}\quad
       U=s^4t+\lambda s^5+\mu t^5\quad\text{on }\Delta .              \tag{7}
$$

## 4. Mixed choices of the four zeros

Here $U$ is a section of $5\mathcal K$. It vanishes on the complementary divisor cut out by $R/D$. The same is true of $V=(R/D)A$ and $W=(R/D)B$. By (3)
$$
             2(s^5 V+t^5 W)= U^2-s^4 t U+R s^3t^3 .                 \tag{8}
$$
Suppose the projection is birational. Over $x=s/t$ express
$$
                   2U=x^4+g(x)+Y b(x),\qquad Y^2=H(x) ,
$$
with $H$ a squarefree binary quartic in affine notation. Here $U$ vanishes on the whole fiber at infinity, so $\deg g\le4,\ \deg b\le2$. Birationality requires $b\ne0$ since $v/u=U/(sR)$. At least one of $0,1,-1$ has a full selected fiber. At each such fiber (7) forces $b$ to vanish. There cannot be two full fibers among the three, because the empty fiber would give a third zero as well. Hence there is one full and two single choices, and $\deg b\ge1$.

The section $V$ vanishes on all four fibers, since $A_0=0$ at the selected points and $V$ vanishes on their complement. Thus $V$ is divisible by $R$ with residual section of $\mathcal K$, and has no odd part. Since $W$ vanishes on the entire fiber at infinity, its odd coefficient has degree at most two. Taking the odd part in (8) gives $\deg(g b)\le2$, hence $\deg g\le1$. At each single fiber the two values of $U$ are zero and $x^4+\lambda x+\mu$. Consequently $g=\lambda x+\mu$ at both values of $x$, so identically. On the full fiber both values must instead be $x^4+\lambda x+\mu$. This forces that value to be zero, impossible since $v$ and $R/D$ are units there.

Thus the four-point chart at this plane has no birational lift over unramified selected fibers. The calculation leaves branch values, nonreduced common divisors, smaller common divisors, other planes and singular source reductions open.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_drop.py
~~~
