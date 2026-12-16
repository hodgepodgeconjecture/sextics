# Three common zeros at one point and one at the other

**Result for review.** Work on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec), on the [triple-root plane at five](cyclic-elliptic-triple.md#1-a-different-pairing). Suppose the elliptic source has smooth reduction, the common divisor of the reduced $u,q$ is $3P+P'$ with $P,P'$ the two distinct points of the fiber over zero of the residual pencil $x=u/q$, and $v$ is a unit there.

* Six parameters of birational images solve the first divided equation. On a three-parameter subfamily the images lift through $5^5=3125$ in the original equation $7F_*$.
* **No lift with this divisor reaches $5^6=15625$**, even allowing arbitrary coefficient ramification and projections factoring through the pencil. In particular there is no exact curve with this reduction.

The [balanced case](cyclic-elliptic-triple-projection.md) had two double zeros. Here the two different orders impose conflicting conditions on the same correction section. The [replay](cyclic_elliptic_triple_split.py) checks the construction, ranks, local equations and an explicit lift.

## 1. An open family on the fixed member

Use $e=5$, $\nu(e)=1$, $\Psi=7F_* /(2e)$ and the integral coordinates
$$
              (u,v,K(u+eA),j(v+eC),q,j(q+eB))
$$
of the triple-root calculation. Integrality of the transverse rows follows from the [rank-three argument](cyclic-elliptic-drop.md#1-the-rank-three-equation), also for a lift to the stated precision. The reduced equation is
$$
       3u^3q v^2+(3u^2 q^3+2u q^4)v+u^4q^2=2(u^5 A+q^5 B+v^5 C).
$$
It gives $C=0$ since $C$ vanishes on four times the common divisor. Write $I$ for the fiber at infinity. The degree-six bundle is $\mathcal L=\mathcal O(I+3P+P')$. In its meromorphic presentation set $u=x,q=1$, so
$$
             2(x^5A+B)=3x^3 v^2+(3x^2+2x)v+x^4 .                  \tag{1}
$$

Use $Y^2=H(x)$ with $H_0=y^2\ne0$ and $Y(P)=y$, $Y(P')=-y$. Represent sections by numerators after multiplication by $x^3$. These are polynomials of degree at most four plus $Y$ times a polynomial of degree at most two, vanishing to order at least two at $P'$. Indeed the pole bound after multiplication is $4I$, with the specified two zeros. Denote numerators by hats. Use
$$
 \begin{aligned}
 R&=1+b x+c x^2,\qquad d=H_1/(2y),\\
 \widehat v&=T+x(3+2x)+RY,\qquad T_0=y,\quad T_1=yb+d-3 .
 \end{aligned}
$$
Choose $T_3,T_4$ successively to kill degrees three and four of $TR$. Multiplying (1) by $x^3$ gives
$$
          x^5\widehat A+\widehat B
       =4\big((T+RY)^2-x^2(3+2x)^2\big)+3x^7 .
$$
Split at degree five. The missing odd degrees three and four vanish. Requiring the high part after division by $x^5$ to vanish to order two at $P'$ says, with $G=T^2+R^2H$,
$$
              G_5=2y(TR)_5,\qquad G_6=2y(TR)_6+2d(TR)_5 .
$$
This determines $H_3,H_4$ wherever the indicated two by two matrix of coefficients from $R^2$ is invertible. The low numerator then has its required zeros by (1). The six parameters are $y,b,c,H_1,H_2,T_2$. Use the open where $H$ is smooth and $[x^2]\widehat v$ on the negative branch is nonzero.

The reduced images determine these data. The two functions $x$ and $v$ are recovered as ambient ratios and generate the function field. The trace of $\widehat v$ determines $T$, and the square of its half difference gives $R^2 H$. On the open with $R$ quadratic the square factor with constant one recovers $R$ by squarefreeness of $H$, then $H$ itself.

For a smaller family take $T=y$, so $d=3-yb$, and impose
$$
                [x^{5,6,7}](R^2H)=(0,0,3)
$$
where the notation means the three coefficients in succession. This determines $H_2,H_3,H_4$ on an open in $y,b,c$. Now $\widehat A=\ell x^3$ for $\ell=4c^2 H_4$. In particular $A$ vanishes at both marks. A point of all the opens is
$$
              (y,b,c)=(1,1,3),\qquad H=1+4x+4x^2+x^3+4x^4 .
$$

## 2. Lifting three parameters

Keep $H$ fixed at any integral lift with the chosen constant square. Use $C=0$. In the local frame of the numerators at $P$ the initial $u,q$ are $x^4,x^3$. At $P'$ divide the numerators by $x^2$, giving $x^2,x$. Variations of $u,q,v,A,B$ in the reduced equation land in
$$
                   H^0(6\mathcal L-11P-4P')
$$
in additive notation, by inspecting the derivatives. This space has dimension 21. The replay at the point above gives rank 21, rising to 25 when prescribing also the value and first derivative of the variations of $q,A$ at $P$. Thus we can solve each digit on a nonempty open whenever the error section vanishes on $11P+4P'$, allowing these four prescriptions.

Take integral representatives of the initial sections with the indicated $u,q,\widehat A$ exactly, and denote the corrections by subscripts in parentheses, so for example $q$ at $P$ is $x^3+e q_{(1)}+e^2 q_{(2)}+\cdots$. Impose
$$
  q_{(1)}(P)=q_{(1)}'(P)=0,\quad q_{(2)}(P)=s=0,\qquad
  A_{(1)}(P)=a,\quad A_{(1)}'(P)=p .
$$
The first error at order $e$ vanishes to the requisite orders by substitution. Its degrees 11 and 12 at $P$ then force $u_{(1)}(P)=u_{(1)}'(P)=0$ by the unit slope from $u^3qv^2$. At $P'$ degree four forces $u_{(1)}(P')=0$ in its local frame.

At $P'$ give $e,x$ weight one. The orders of $u,q,A,B$ are at least $2,1,1,1$. Every term has weight at least six. The order-two error therefore vanishes to order four. The possible cubic coefficient in the order-three error also vanishes. Indeed the weight-six equation is
$$
                  Q^4(VU-QM)=0
$$
up to a unit, with $V$ the value of $v$, $U,Q,M$ the initial forms of $u,q,B$. The quadratic factor is zero from the already solved degrees six, five and four since $Q$ is monic linear in $x$.

At $P$ give $x$ weight one and $e$ weight two. Discard terms explicitly divisible by $e^4$, since we only need $\Psi$ modulo $e^4$. All remaining terms have weight at least 15. Thus the order-two error vanishes to order 11. At order three it remains to kill degrees nine and ten. The next calculation chooses $a,p$ in advance for exactly this purpose.

Write formally $x=tZ$, $e=t^2$ for collecting the weights. To the required orders take
$$
 \begin{aligned}
 U=u/t^4&=Z^4+gZ^2+w+t(kZ^3+r Z),&
 Q=q/t^3&=Z^3+t(DZ^2+s),\\
 L=eA/t^4&=a+t(\ell Z^3+p Z),&
 W=v&=V+t JZ,\qquad M=B=-V^2+t V(1-2J)Z .
 \end{aligned}
$$
Here $V=2y$ and $J$ is the first coefficient of $v$ at $P$ in its local frame. The slope of $B$ follows from (1). In weights 15 and 16 the relevant terms of $\Psi/t^{15}$ are
$$
 W^2 Q(U^3+3(U+L)^3)+WUQ^3(M+tQ)-WU^2 Q(M+tQ)^2
                        -M Q^5+Q^3 M^3-3t Q^4 M^2 .
$$
In the last two terms use $\binom63=4e$ and $\binom62=3e$ before reducing. The coefficients of degrees 13, 11, 9 at weight 15 solve successively for $g,w,a$ with slopes $2V^2,2V^2,2V^3$. Degrees 14, 12, 10 at weight 16 similarly solve for $k,r,p$. In particular
$$
                a=2V^3+V^2,\qquad
     p=(J+\ell)(V^2+2V)+2s+2V^3-2V^2 .
$$
These do not depend on the other free corrections. The rows for $g,k$ have already been imposed at order one, and those for $w,r$ at order two. Thus after imposing the two prescriptions on $A_{(1)}$, the order-three error lies in the rank-21 space as required. This proves lifting through $5^5$ on the open. At the displayed point $a=0,p=3$, and the replay checks all 48 coefficients of the original polynomial in the numerator basis.

## 3. A necessary cubic at the triple mark

Now allow arbitrary lifts and arbitrary ramification, without using the special family of Section 1. Assume $\Psi=0$ through order five, meaning $\Psi\in(e^5)$, so $7F_*\in(e^6)$. Use local frames lifting the reduced ones. At $P$ use a parameter lifting $x$, translated so the cubic coefficient of $u$ is zero. The derivative of that condition is 4 on reduction. At $P'$ use $v=1$ as frame and $X=q$ as parameter centered at its moving simple zero. We can make these choices independently on the smooth source.

For the estimates, the pure $v$ term in $\Psi$ is $C$ times a unit with initial factor $-v^5$. The pure $u$ difference, after combining with the $u^3 X_2^3$ term via the equation for $K$, consists of terms containing $A$ and at least five factors of $u$ or $u+eA$. The pure $q$ difference has the factor $B$ times five factors of $q$ or $q+eB$. These statements follow by factoring differences of powers. The other mixed products are read from the [record](../../data/cyclic-triple-residual/instance.rec).

For coefficients at $P$ use subscripts for powers of $x$. Take
$$
 \delta=\min\left(\tfrac13,\tfrac{\nu(u_0)}4,\tfrac{\nu(u_1)}3,
 \tfrac{\nu(u_2)}2,\tfrac{\nu(q_0)}3,\tfrac{\nu(q_1)}2,\nu(q_2),
 \tfrac{1+\nu(A_0)}4\right).
$$
This is positive. Giving $x$ weight $\delta$, the orders of $u,q,eA$ are at least $4\delta,3\delta,4\delta$. All terms outside the pure $v$ difference have order at least $15\delta$. Consequently
$$
                    \nu(C_i)\ge(15-i)\delta .                       \tag{2}
$$

At the second mark put $c'=u(0)$ in parameter $X$, $\tau=\nu(c')$. At $X=0$ one has $\nu(C(0))\ge\min(5\tau,5)$ from the pure differences. If $\tau<2\delta$, set $\epsilon=\tau/2$. By (2) the first five jets at $P$ have order at least $11\epsilon$ and the value at $P'$ has order at least $10\epsilon$. These six jets detect a section of $\mathcal L$, since $\mathcal L-5P-P'\sim P'-P$ is nontrivial. The evaluation matrix is therefore a unit matrix up to change of bases, even at the moving centers. So $C$ has global order at least $5\tau$. But the coefficient of $X$ in the mixed terms has a unique lowest contribution after collecting terms, a nonzero multiple of $(c')^3$ of order $3\tau$. Indeed $\tau<1$ makes $eA$ higher, and the other terms linear in $X$ use extra powers of $e$ or higher powers of $c'$. This is impossible.

Hence $\tau\ge2\delta$, and the same six jets give $\nu(C)\ge10\delta$. Take $t$ of valuation $\delta$. In the initial equation at $x=tZ$ the contribution of $C/t^{15}$ has degree at most five. Put
$$
 U=Z^4+u Z^2+v_1 Z+w,\quad Q=Z^3+rZ^2+dZ+b,\quad L=aZ+l
$$
for the initial $u/t^4,q/t^3,eA/t^4$. Here the letters for local coefficients are independent of the family in Sections 1–2. Put $V=v(P)$ and $M=B(P)=-V^2\ne0$, using (1) at the triple mark in its local frame. Up to the $C$ term the initial polynomial of $\Psi/t^{15}$ is
$$
 V^2 Q\big(U^3+3(U+L)^3+Q^4\big)-\eta^4 M^5(Q+\eta M),
                       \qquad \eta=\overline{e/t^3}.                 \tag{3}
$$
This uses the divided sixth power of the $q$ pair. If $15\delta=5$ only the constant term might be affected by the allowed error.

The parenthesis in (3) has degree at most two. Its coefficients at degrees 11 through 8 give
$$
       r=0,\quad u=-2d,\quad v_1=-2(a+b),\quad w=-2(l+d^2).
$$
In degrees seven through three the only common zero in $d,b,l,a$ is zero. The replay checks the unit ideal on setting each of these variables in turn to one, valid by homogeneity with weights $2,3,4,3$. Thus for $\delta<1/3$ the entire minimum is contradicted. At $\delta=1/3$ choose $t^3=e$. All the small coefficients still vanish in the initial forms. In particular (3) forces
$$
             \nu(C_3)=4,\quad [C_3/e^4]=-M^5/V^5,\qquad
             \nu(C_i)>4\ (i<3),\qquad \nu(C_4)>11/3 .              \tag{4}
$$
Brackets denote residue. The first three inequalities for $i<3$ already follow from (2). The strict improvement for degree four uses (3).

In fact $\tau\ge1$. Otherwise the linear coefficient at $P'$ used above would have order $3\tau<3$, contradicting $\nu(C)\ge10/3$. Thus $C(0)$ at $P'$ has order at least five, and the same six jets now give $\nu(C)>11/3$ globally.

## 4. Incompatible coefficients at the simple mark

In the frame $v=1$ at $P'$ write
$$
     u=c'+sX+\kappa X^2+\cdots,\qquad D=eA,\qquad \bar\kappa\ne0 .
$$
First take
$$
           \alpha=\min(1/3,\nu(s),\nu(c')/3,\nu(D_0)/3).
$$
The coefficient of $X^5$ gives $\nu(B_0)\ge\alpha$. In fact modulo order $\alpha$ the row $u$ starts at $X^2$, the terms with an explicit $e$ vanish, and only the $q^5B$ term contributes there. This observation holds for any positive bound at most $\min(1,\nu(s),\nu(c'))$.

Give $X$ weight $2\alpha$. At order $11\alpha$ put $U=c_0+s_0 Z$, $a_0$ for the initial forms of $u,D$ after division by weight $3\alpha$, and $b_0$ for the initial constant of $B$ at weight $\alpha$. With $X$ scaled to $Z$, the equation is
$$
       Z\big(U^3+3(U+a_0)^3\big)+U Z^4-b_0Z^5=0 .                  \tag{5}
$$
Indeed $eB$ has higher order than $X$, the other mixed terms are higher and $\nu(C)>11/3$. Even if a linear right side is allowed, $s_0$ must vanish. Otherwise the cubic $U^3+3(U+a_0)^3$ must have vanishing quadratic and linear coefficients in $Z$. Its quadratic coefficient gives $c_0=-2a_0$. Substitution in the linear coefficient forces $a_0=0$, hence $c_0=0$, and degree four of (5) is then impossible. With $s_0=0$, degree four forces $c_0=0$. In the homogeneous case degree one forces $a_0=0$ as well. Therefore
$$
       \nu(s)>1/3,\qquad \nu(c')>1,\qquad \nu(D_0)>1 .
$$

The first four jets at $P$ and the first two at $P'$ now determine the order of $[X]C$ at $P'$. On reduction the six-jet map has rank five, since $4P+2P'\sim\mathcal L$. Its single left relation uses both the cubic at $P$ and the linear coefficient at $P'$ with nonzero coefficients. Indeed deleting either gives five independent jets by the dimension of sections of a degree-one bundle. On the lift choose $u$ as one basis element. Its six jets have orders strictly greater than $1/3$ by Section 3 and the last inequalities. Choose a primitive left relation annihilating the other five columns exactly. It evaluates on $C$ to order greater than four, since $\nu(C)>11/3$. By (4) and the bound at $X=0$, the only way to cancel the cubic term of order four is
$$
                           \nu([X]C)=4.                             \tag{6}
$$

Repeat the minimum defining $\alpha$, replacing $1/3$ by $4/9$. The constant of $C$ has order at least five and the coefficients of degree at least two contribute above $11\alpha$ since $11/3+4\alpha>11\alpha$. By (6) only at $\alpha=4/9$ can the linear term contribute. All estimates for (5) hold since $\alpha<1/2$, including $4\alpha>3\alpha$ for the quadratic of $u$ and $1+\alpha>2\alpha$ for $eB$. A smaller minimum is impossible by (5). At equality the linear right side is nonzero. Therefore
$$
                  \nu(s)>4/9,\qquad \nu(c')>4/3,\qquad
                  \nu(D_0)=4/3 .                                  \tag{7}
$$

Finally suppose $\nu(s)<1$. In degree two the unique lowest contribution is a unit times $D_0^2s$, of order $8/3+\nu(s)<11/3$. This is impossible. Thus $\nu(s)\ge1$ and also $\nu(B_0)\ge1$ by degree five. In degree three the unique lowest contribution is now a unit times $D_0^2\kappa$ of order $8/3$, again impossible.

For these last comparisons the replay expands all mixed terms containing the $q$ pair, taking the $v$ pair at its initial constant since $eC$ is higher. In ninths of a valuation unit it uses lower bounds $12,h,0$ on the first three coefficients of $u$ (strict at 12), $12,9,9$ for $D$, and $h$ for $B_0$. For degree two check the endpoints $h=4,9$ against $24+h$, with strict inequality needed only in the interior. For degree three use $h=9$ against 24. The surviving term in both cases is from $X_1 X_2^3 Y_0 Y_1$. Pure $u$ differences have at least five factors as above, so through degree two at least three constant factors remain. In degree three at least two remain and the extra $A$ has positive constant order. The mixed $u$-only product obeys the same bounds. Pure $q$ terms through degree three have order at least four by the binomial coefficients. This finishes the contradiction without any assumption on the ramification index.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1
python research/cyclic-triple-residual/cyclic_elliptic_triple_split.py
~~~

Use NumPy and SymPy with assertions enabled. The failed next row correction in the example is a check at one chosen center. Sections 3–4 give the exclusion for all centers.
