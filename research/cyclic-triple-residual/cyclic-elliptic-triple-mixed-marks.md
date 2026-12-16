# A double and a simple mark over zero, with branched infinity

**Result for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) use the [triple-root plane](cyclic-elliptic-triple.md) with smooth elliptic reduction at five. Suppose the common divisor $D$ of the reduced $u,q$ and the fibers of the residual degree-two pencil $x=u/q$ satisfy
$$
              D=2P+P'+O,\qquad K_0=P+P',\quad P\ne P',\qquad K_\infty=2O.
$$
Require $v$ a unit on $D$. **There is at most one parameter of motion in characteristic zero** through any such lift, allowing arbitrary coefficient ramification. We do not prove existence.

The leading local equations give finiteness over the reduced data. A further order is needed globally. The reduced correction $B$ can have both a $q$ and a $u$ component. The odd equation one order higher constrains the two roots of a quadratic in the reduced cover. See the [exact checks](cyclic_elliptic_triple_mixedmarks.py).

## 1. Simultaneous bounds

Keep the conventions $e=5,\ \nu(e)=1,\ \Psi=7F_* /(2e)$ and the integral sections in the [local equation](cyclic-elliptic-triple-infinity.md#1-local-coordinates-and-bounds-on-the-correction). By the [single-mark result](cyclic-elliptic-triple-single.md#4-necessary-vanishing-at-a-branched-infinity-point), $\bar A$ vanishes at each mark and
$$
 C=cq+du+E,\qquad \nu(c)>3,\quad \nu(d)\ge4,\quad \nu(E)\ge13/3.
$$
Restriction to the three zeros of $q$ near $P,P'$ and the zero of $u$ near $O$ detects the complementary summand containing $E$ by a unit minor. At $O$ use $u$ as parameter. The first three coefficients of $q$ have orders strictly greater than $2,1,0$ respectively. In fact $\nu(d)>4$ since the linear row there gives $\nu(C_1)>4$. At weight one on $u$ the mixed terms are strict, as are the pure $u$ terms by $\bar A(O)=0$, and the only possible pure $q$ term at weight five is constant.

At $P$ use the reduced local frame multiplying the meromorphic frame $q=1,u=x$ by $x^2$ and a parameter $z$ lifting $x$. Translate to set $u_2=0$ and rescale frame and parameter to set $u_3=q_2=1$. The translation has unit derivative and the scaling weights differ by one. Only the leading units on reduction matter. For $V=\bar v(P)$ the reduced equation gives $\bar B(P)=0$, $[z]\bar B=V-V^2$. At $P'$ take the frame $v=1$ with parameter $X=q$. Write $u=h+sX+\kappa X^2+\cdots$ with $\kappa$ a unit. Again $\bar B(P')=0$.

Take the largest $0<\lambda\le1$ satisfying the following lower bounds on valuations. Put $w=\max(1,2\lambda)$ and $j_0=w-1$. Subscripts denote local coefficients.

| Place | Entries | Lower bounds in order |
|---|---|---|
| $P$ | $u_0,u_1,q_0,q_1,eA_0,eA_1,B_0$ | $3\lambda,2\lambda,2\lambda,\lambda,3\lambda,2\lambda,\lambda$ |
| $P'$ | $h,s,eA_0,B_0$ | $3\lambda,\lambda,3\lambda,\lambda$ |
| $O$ | $q_0,q_1,q_2,A_0,B_0$ | $3w-1,2w-1,j_0,j_0,j_0$ |
| global | $c,d$ | $9\lambda,8\lambda$ |

For the moment $\bar B(O)$ may be nonzero. Start with the scale capped at $1/2$ and omit the $B_0$ bound at $O$ there (the bound zero is automatic). We will get strictness before increasing this cap.

First
$$
                         \nu(E)>9\lambda,\qquad \nu(d)>8\lambda.       \tag{1}
$$
Give $z,X$ weights $\lambda,2\lambda$ respectively. Then $u,q,eA,B$ have weights at least $3\lambda,2\lambda,3\lambda,\lambda$. Modulo $q$ the pure $v$ difference is a unit times $C$. The pure $u$ and $q$ differences have weights at least $15\lambda$ and $5+6\lambda$ respectively. Division by $q$ at $P$ loses at most $\lambda$ on the coefficients of the remainder. Indeed after scaling, its initial polynomial is monic of degree two, so integral division follows by division on reduction and iteration. There is no loss at $P'$. Also $du$ has weight at least $11\lambda$. At $O$ with $u$ of weight $w$, the weights of $q,eA,eB$ are at least $3w-1,w,w$. Every term outside the pure $v$ difference has weight at least $6w-1$. This gives $\nu(C_0)\ge6w-1>9\lambda$ and $\nu(C_1)\ge5w-1$. Subtract $cq$ in the constant term and use restriction to get the assertion on $E$. The linear term then gives the assertion on $d$, using $\nu(d)>4$ at $\lambda=1/2$.

For $\lambda\ge1/2$ all bounds at $O$ except possibly that on $B_0$ are strict. Take $\nu(T)=w$, $u=TZ$, $Q=\overline{eq/T^3}=b+lZ+mZ^2$, $a=\overline{eA_0/T}$ and $W=\bar v(O)$. At weight $6w-1$ in degrees five through two the equation is
$$
                       W^2 Q\big(Z^3+3(Z+a)^3\big)-aZ^5=0.
$$
The pure $q$ term at this weight is constant. The terms from $E$ in degrees at least two have weight greater than $9\lambda+2w$, and $cq$ is strict. For the contribution from $du$ use (1) and the extra factor of $u$ in positive degrees of $v^5$. The [infinity comparison](cyclic-elliptic-triple-branched.md#2-recovering-the-linear-coefficient-at-infinity) now has no last multiple of $Q$. It gives $W^2m=-a,\ l=-am,\ b=0,\ ma^3=0$, proving the assertion.

## 2. Two finite marks

Take $\nu(t)=\lambda$, with $t=e$ at $\lambda=1$. Substitute $z=tZ$ or $X=t^2Z$. Write $U,Q,L,M$ for the reductions of $u/t^3,q/t^2,eA/t^3,B/t$ in these coordinates. Set $\theta=\overline{e/t},\ c_*=\overline{c/t^9}$ and $\phi(Y,L)=Y^3+3(Y+L)^3$. At either point, taking $V=1$ at $P'$, we get
$$
     V^2\phi(U,L)+V UQ^2(Q+\theta M)-M Q^4-\theta^4 M^5-V^5 c_*=0.     \tag{2}
$$
At $\lambda=1$ this uses $M$ constant, proved below before using that endpoint. Indeed the terms displayed are multiplied by $Q$ in $\Psi$ at weight $11\lambda$. By (1) the terms from $v^5 E$ can only have degree at most one at $P$ and zero at $P'$, including at any smaller order. The pure $e^5 B^6$ term is strict or constant. Thus the product by $Q$ has degree smaller than $\deg Q$ and must vanish. The replay checks the remaining terms before division.

Below one the forms are
$$
\begin{array}{c|cccc}
 & U & Q & L & M\\ \hline
 P & Z^3+gZ+h_0 & Z^2+rZ+d_0 & aZ+b & (V-V^2)Z+m\\
 P'& s_*Z+h_* & Z & l & m'
\end{array}
$$
At $P'$ degree four gives $s_*=m'$. If $s_*\ne0$ then degrees one and two give $h_*^2+3(h_*+l)^2=h_*+3(h_*+l)=0$, hence $h_*=l=0$, impossible in degree three. Thus $s_*=m'=0$, then $h_*=0$ and $3l^3=c_*$.

Suppose $\lambda\le1/2$ and $c_*\ne0$. At $P'$ we have $\nu(eA_0)=3\lambda>1$, $\nu(h)>3\lambda,\ \nu(s),\nu(B_0)>\lambda$. In degree two in $X$, if $\nu(s)<2\lambda$, the sole lowest term up to a unit is $(eA_0)^2s$. Consequently $\nu(s)\ge2\lambda$. In degree three the sole lowest term is then a unit times $(eA_0)^2\kappa$, impossible. The replay checks these two comparisons directly with $2\le1/\lambda<3$. In these degrees $cq$ contributes nothing to the linear term in $C$ since $v=1$, and $du,E$ and higher powers of $C$ are strict.

Hence $c_*=0$ and all displayed coefficients at $P'$ vanish. At $P$ now $Q^3$ divides $\phi(U,L)$, a product of three distinct linear forms in $U,L$. If $L\ne0$, a root of $Q$ outside $L=0$ must be simple and give a triple root of one centered monic cubic $U-\alpha L$. Thus it is zero and that cubic is $Z^3$. A second distinct root would have to be common to $U,L$, impossible. If all roots are shared, a double root of $Q$ needs multiplicity six but the three factors contribute at most $3+1+1$. Therefore $L=0$ and $Q$ divides $U$. Write $U=Q(Z-r)$. Dividing (2) by $Q^3$ gives $Q\mid (Z-r)^3$, so centering forces $Q=Z^2,\ U=Z^3$ and then $m=0$. This proves strictness at both finite points and excludes a maximum below $1/2$.

## 3. The span of the two corrections

At $\lambda=1/2$ strictness just proved gives $\bar A_1=0$ at $P$. Thus $\bar A$ vanishes on the full $D$, giving $\bar A=\sigma q+\tau u$ by Riemann–Roch. On reduction in the frame $q=1,u=x$ the line bundle is $\mathcal O(2P+P'+3O)$. Multiply by $x^3$ to get hats with poles bounded by $9O$ and zeros on $P+2P'$. Write $Y^2=H(x)$ for a cubic model with origin $O$ and
$$
 \widehat v=P_4(x)+R(x)Y,\quad \deg P_4\le4,\quad\deg R=3,\quad T=P_4+3x^2+2x.
$$
The top coefficient of $R$ is a unit by $v(O)$. The reduced identity is
$$
         2(x^5\widehat A+\widehat B)
                =3\widehat v^2+(3x^2+2x)\widehat v+x^7.              \tag{3}
$$
Its odd part $2\widehat B_Y=TR$ has degree at most three, forcing $T$ constant. At the two points above zero $\widehat v$ vanishes, so $T=0$ and $R=xR_2$. Normalize $R_2$ monic by scaling $Y$. The extra vanishing at $P'$ gives $R_2(0)Y(P)=3$. Therefore $V=3+3=1$. Also $B$ is even. In the meromorphic frame it could have a simple pole at zero, but $\bar B(P')=0$ excludes this. Thus
$$
                         \bar B=\gamma q+\beta u .
$$
In particular $\bar B(O)=0$ and $\bar B_1=0$ at $P$. All bounds are now strict at $1/2$.

Increase the cap to one. For $1/2<\lambda<1$ use $V=1,\ M=m$ at $P$. The positive degrees of (2) say that
$$
                 \phi(U,aZ+b)+U Q^3-m Q^4                              \tag{4}
$$
is constant. With respective weights $2,3,1,2,2,3,1$ on $g,h_0,r,d_0,a,b,m$ these equations are homogeneous. Normalizing any of the first six variables to one gives the unit ideal over $\mathbb F_5$ by the replay. When all six vanish degree eight gives $m=0$. Hence $c_*=0$, and strictness holds at both finite marks.

Only $B_0$ at $O$ could now attain a bound. Repeat the span argument modulo elements of order strictly greater than $j_0=2\lambda-1<1$. In this quotient $u,q$ still vanish on $2P+P'+O$ with the indicated residual fibers, and $A$ vanishes on the same divisor since $\nu(A_1)>j_0$ at $P$. These are the chosen centers for the local parameters. The quotient has characteristic five, and $C=0$ there. The argument for (3) works unchanged. Indeed the residual pencil is free of base points by reduction, its polar fiber is still $2O$, and the bases for functions with poles at $O$ lift by Riemann–Roch and a unit minor. One can take a generator of pole order three and subtract half its trace over $x$ to obtain $Y$. In the degree comparison the leading coefficient of $R$ is a unit. The zero at $P'$ of $B$ persists. Thus $B$ is still in the span, giving $\nu(B_0)>j_0$ at $O$, impossible at a maximum. This proves $\lambda=1$.

## 4. Finiteness at fixed reduced data

Now $\theta=1$ in (2), both $M$ are constant, and $L$ becomes $\sigma Z^2+aZ+b$ at $P$ and $\sigma Z+l$ at $P'$. At $P$ for fixed $\sigma$ the top weighted parts in degrees eight through one are exactly those of (4). Thus these coefficients have only finitely many common solutions, since the weighted initial ideal has support at the origin. Degree zero determines $c_*$. Moreover
$$
                           \sigma\ne0\quad\Longrightarrow\quad m\ne0. \tag{5}
$$
Indeed if $m=0$ the equations in positive degrees are homogeneous with $\sigma$ of weight one. The additional chart $\sigma=1,m=0$ has unit ideal.

At $P'$ give $s_*,m'$ weight one and $h_*,l$ weight three. For fixed $\sigma,c_*$ the top parts in degrees four through zero are the coefficients of $\phi(s_*Z+h_*,l)+(s_*Z+h_*) Z^3-m' Z^4$. They have only the origin as a common zero by the argument at $P'$ in Section 2. This proves finiteness for the second mark too.

## 5. One more order in the odd equation

Write $\alpha,\delta$ for the roots of $R_2$, both nonzero. We claim
$$
                 m=(a-\sigma r)\alpha\delta(\alpha-\delta)^4.          \tag{6}
$$
Work modulo elements of order strictly greater than one, so that $e$ times a coefficient depends only on its residue. The common divisor of $u,q$ still contains the length-three part of $q=0$ near $P,P'$ and the section $O$. Indeed at $P$ modulo this precision $q$ is divisible by $z$, with other root of order at least one, while $u$ is divisible by $z^3$. At $P'$ the assertion follows from the bound on $h$. At $O$ the first three coefficients of $q$ vanish and $u$ is a parameter. Thus $x=u/q$ after removing the divisor still has polar fiber $2O$. The three finite marks can now move over the $x$-line.

Take the monic cubic $N_0(x)$ cutting out their three $x$-values with multiplicity, for example the characteristic polynomial of multiplication by $x$ on their finite free algebra. Use hats given by multiplication by $N_0$ in the frame $q=1$. They are regular away from $O$ by Cayley–Hamilton and still have pole order at most nine there. Write $\widehat v=P_4+RY$ over this quotient. Reduction gives the previous hats and $R\bmod\mathfrak m=xR_2$.

Modulo $e$ the span argument of Section 3 applies, since the extra jets required there all have order at least one. Lift the scalar coefficients to write
$$
                 A=\sigma q+\tau u+eA',\qquad B=\gamma q+\beta u+eB'.
$$
Here $A',B'$ in terms multiplied by $e$ can be read on the residue curve. Both vanish at $O$ by the strict bounds. Their hats therefore have poles of order at most eight and odd coefficients of degree at most two. At $P$ the multiplier converting the local frame to hats on reduction has leading term $z$, while at $P'$ it vanishes twice. At $P$ we have $A'_0=0,\ A'_1=a-\sigma r,\ B'_0=m$, and at $P'$ we have $A'_0=0$. Taking the difference on the two sheets gives
$$
       \widehat A'_Y=\frac{a-\sigma r}{2Y(P)}x^2,\qquad
       \widehat B'_Y=\frac{m}{2Y(P)}x+b_2 x^2.                         \tag{7}
$$

In the meromorphic frame multiply $2\Psi$ by $N_0^2$. Work where $x,N_0$ are invertible. Outside the two linear pure terms $42 k^2 x^5 A-42 B$ with $k=K^3$, every occurrence of $A,B$ in $2\Psi$ has a factor $e$, and $C$ vanishes at this precision. Thus all other terms are polynomials in $v$ with coefficients depending only on $x$. Their odd parts are multiples of the actual $R$. The two linear terms have odd part
$$
               -42 e N_0\big(x^5\widehat A'_Y+\widehat B'_Y\big)
$$
since $k^2$ reduces to $-1$. Factor the monic normalization of $R$ into lifts of $x$ and $R_2$ by coprimality. Modulo the lifted quadratic both $x,N_0$ are units. Its quotient algebra is free, so annihilation by $e$ implies vanishing on reduction. We conclude
$$
                        R_2\mid x^5\widehat A'_Y+\widehat B'_Y.
$$
Divide by $x$ in this congruence and use (7). The constant term of the linear remainder of $x^6$ modulo $R_2$ is $-\alpha\delta(\alpha-\delta)^4$, including when the roots coincide. This proves (6).

## 6. Counting parameters

Substitute $\widehat v=3x+2x^2+xR_2Y$ and the two spans in the even part of (3). It gives
$$
 R_2^2 H=f(x)=4+D_1 x+C_2 x^2-2x^5+L_6 x^6+N_7 x^7,
 \qquad L_6=2\sigma/3,\quad N_7=2\tau/3.
$$
Here $D_1,C_2$ are the linear and quadratic coefficients of $(3+2x)^2+(2/3)(\gamma x+\beta x^2)$, so they determine $\gamma,\beta$. Every root of $R_2$ is a root of
$$
                       G=xf'-2f=2-D_1 x-x^5-L_6 x^6.
$$

For fixed $\sigma$ and distinct roots, fixing $D_1$ leaves finitely many roots. Their two values in $f$ determine $C_2,N_7$ since their fifth powers differ. For a repeated root $\alpha$, $G=G'=0$ gives $\alpha^5=2,\ D_1=-L_6\alpha^5$, leaving at most one parameter by $f(\alpha)=0$. This suffices for $\sigma=0$.

For $\sigma\ne0$, at fixed $\sigma$ there are finitely many $m,a,r$ by Section 4, independently of the other reduced data. By (5) and (6) the roots are distinct and $K_*=\alpha\delta(\alpha-\delta)^4$ belongs to a finite set of nonzero values. Eliminating $D_1$ from the two equations for $G$ gives
$$
                2+\alpha\delta(\alpha+\delta)(\alpha^2+\delta^2)+L_6K_*=0.
$$
Put $t=\alpha-\delta$ and $p=K_*/t^4$. Squaring gives
$$
                    (2+L_6K_*)^2=p^2(t^2+4p)(t^2+2p)^2 .
$$
The right hand side has a pole at zero, so there are finitely many $t$, hence finitely many pairs of roots. Now $D_1,C_2,N_7$ are determined. The normalized hats, cubic and marked points are determined up to finite choices. This proves the bound of one parameter overall.

For clarity about passage to characteristic zero, take the local normalized chart of the elliptic curve, degree-six bundle and six sections modulo common scaling and source isomorphism. One can choose an origin realizing the bundle as six times the origin, a finite étale choice at five. The centers at $P,P',O$ are étale local choices by the unit derivatives of $u_2,q,u$ respectively in local coordinates. Normalizations use units. Adjoin just the following scaled functions in the graph closure:
$$
     (u_0/e^3,u_1/e^2,q_0/e^2,q_1/e)_P,\quad
     (h/e^3,s/e)_{P'},\qquad (q_0/e,q_1/e,q_2/e)_O .
$$
All are integral along the given lift and the graph is unchanged after inverting five. On the special fiber these imposed jets keep the indicated divisor and fibers on the open set of the specified units. Any specialization of an actual lift there has only finitely many extra graph coordinates over its reduced data by Sections 1 and 4. No other scaled variables are adjoined. The constraints above are algebraic, so these specializations lie in a constructible set of dimension at most one. On a horizontal component over a complete discrete valuation ring the special closed points are reached after finite extension by cutting to a horizontal curve locally and normalizing. Indeed one can cut by lifts of parameters of the special fiber until the uniformizer is a parameter, then take a horizontal branch. The dimension formula for the horizontal component gives the same upper bound on its generic dimension. This rules out a horizontal surface.

## Replay

From the repository root with assertions enabled, run

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_mixedmarks.py"
~~~
