# Three marked zeros with a mark over infinity

**Result for review.** Work on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) in the [paired plane at five](cyclic-elliptic-drop.md#1-the-rank-three-equation). Suppose the elliptic source has smooth reduction, $u,q$ have exactly three distinct common zeros on reduction, and $v$ is a unit at them. Mark at least one point over infinity for the residual degree-three map $u/q$. Require any **marked** point over zero to be unramified for this map.

**Every actual family of elliptic normal sextics through such a lift has dimension zero.** In particular this holds for two separate finite marks over opposite signs. The result allows arbitrary ramification of the coefficient field and arbitrary algebraic residue fields. It covers collinear marks and strengthens the [repeated-sign bound](cyclic-elliptic-infinity.md). This is a bound on dimension. It allows nonreduced isolated points.

The proof uses a degree-seven calculation for a simple branch, a different cubic for total ramification, and a constraint from two jets of the same section when the marks are collinear. The [eighth-root examples](cyclic-elliptic-eighth.md) pass the repeated-sign equations. The argument does not settle a marked branch over zero or give a protected relation.

## 1. Local conditions and the chart

Use the six sections of the [exact divided equation](cyclic-elliptic-drop.md#1-the-rank-three-equation). Write $e=5$, with valuation one. The three marked centers are the moving simple zeros of $u$ over infinity and of $q$ elsewhere. Use the local frame $v=1$ and the vanishing section as local variable $h$. The [three-point bounds](cyclic-elliptic-three.md#3-local-estimates-for-three-marks) give $C=O(e^3)$, and slopes over $0,\pm1,\infty$ on reduction. At a sign, $A_i=O(e^{1/2})$ and the intercept is $O(e^{3/2})$. At zero and infinity the intercept is $O(e^2)$. The values and first derivatives of $C$ are therefore $O(e^4)$ by the [local expansion](cyclic-elliptic-compatibility.md#1-divisibility-at-the-moving-centers).

Put $C_3=\overline{C/e^3}$. Let $I$ be the residual fiber at infinity and $\Delta$ the three marks. The degree-six bundle is $\mathcal L=\mathcal O(I+\Delta)$. Since $C_3$ vanishes on $2\Delta$, it vanishes identically unless $\Delta\sim I$, that is, unless the marks are collinear in the degree-three embedding.

At infinity write $q=c_0+a_0 h+g_0 h^2+\cdots$ with $h=u$ and $\tau=A(0)$. The terms of degrees five through two give
$$
 \begin{aligned}
 g_0&=42\tau+O(e),& a_0&=-e\tau g_0+O(e^2),\\
 c_0&=-e\tau a_0+O(e^3),& 42[h^2]C&=e\tau c_0+O(e^4).
 \end{aligned}
$$
These are the earlier local comparisons with the quadratic term of $C$ retained. In degrees two through four the relevant mixed terms are $h^3 q+e h^2 A q$. In degree two the pure $u$ term has the extra factor five from $\binom62$. Thus
$$
              [h^2]C_3=\bar\tau^4 .                                   \tag{1}
$$
At a zero mark with $h=q$, the analogous comparison gives
$$
              42[h^2]C_3=-3\overline{A(0)B(0)^2}.                     \tag{2}
$$
In fact only $-e A q(q-eB)^3$ contributes outside the linear block on $C$ at this order. The value of $B$ at an unramified zero mark is a unit by removing the five common factors in the reduced equation.

If $C_3\ne0$, its divisor is exactly $2\Delta$, so every marked infinity is unramified by (1). This is the collinear case of Section 5. Otherwise each marked infinity is ramified, and $A$ vanishes on reduction at all three marks by (1), (2) and the sign estimate. Two different marked points over infinity would be unramified at at least one point, and together with a finite mark are noncollinear. Three marks over infinity are covered by the [one-fiber result](cyclic-elliptic-fiber.md). Hence only one marked infinity $P_\infty$ and two finite marks remain.

Use $u/q=\sigma x$, $v/q=\sigma V$, $B/q=\sigma W$, for $\sigma=\pm1$. For separate finite marks let $o=0$ or $1$ be the omitted element of $\{0,1,-1\}$ in this coordinate. For a repeated finite value write $j=0$ or $1$. The sign choice permits these conventions. Set
$$
 m=\prod_{\text{distinct finite marked values }i}(x-i),\qquad
 n=(x^3-x)/m,\qquad J_0=\deg m .
$$
The reduced equation becomes
$$
                 2W=x^3-x^4V+(x^3-x)V^2-2x^5 A/q .                  \tag{3}
$$
Each finite mark is a simple pole of $V$. On a fiber containing just one mark, $mV$ vanishes on the complementary length-two subscheme. Indeed the pole removes exactly one copy of that mark from the zero divisor of $m$. In a monic cubic $F(x,z)$ the restriction of $mV$ in that fiber is a nonzero multiple of $F(i,z)/(z-z_i)$, even at a ramified sign. For a pair over the same value the remaining length-one subscheme must be a zero.

## 2. Simple ramification

Use [the cubic and pole basis](cyclic-elliptic-infinity.md#1-recovering-the-cubic-from-the-pencil) with $I=2P_\infty+Q_\infty$. Write
$$
 w=x+z,\quad Z=z+h,\quad H=cx+K+(h+P)P,\quad R=rx+v_0,\quad
 F=w(z^2+hz-H)-R,\quad c\ne0 .
$$
Here $P$ is a scalar. The constant in $H$ is written using the parameter $P$ below. At $Q_\infty$ the reduced equation forces $A$ to vanish. Thus $A/q=\lambda w+\mu$ by the pole bound $2P_\infty$. Both $mV$ and $mW$ have pole bound $(3+2J_0)P_\infty+(1+J_0)Q_\infty$. In the basis $1,w,wZ$ their polynomial degree bounds are $J_0+1,J_0,J_0$. This follows directly from the pole orders and the dimension $4+3J_0$ of the space. Write
$$
        2a m V=U+2w(p+QZ),\qquad p=P Q+D,\quad G=h+2P.
$$
The pole at $P_\infty$ is exact, so $a\ne0$ can normalize $Q$ to be monic. Use $(Q,D)=(x^2+sx+t,dx+b)$ for separate marks, $(x+s,t)$ for a repeated value. In this section $U$ is the scalar polynomial called `A` by the [replay](cyclic_elliptic_separate.py).

Write $[\,]_+$ for polynomial part at infinity. For $2mW$, scale the scalar coefficient by $4a^2$ and the two others by $a^2$. The $wZ$ coefficient is
$$
 J=n(UQ+p^2+2xpQ+(H+hx)Q^2)-a x^4 Q .
$$
Its bound forces
$$
 U=a[x^4/n]_+-Q\big((c+G)x+K+GP\big)-2(x+P)D-[D^2/Q]_+ .             \tag{4}
$$
For the repeated value, the remaining coefficient requires $t^2=-ja$. For $j=0$ the [squarefree obstruction](cyclic-elliptic-infinity.md#2-imposing-only-the-pole-bounds) applies. For $j=1$ substitute $a=-t^2$ throughout.

The leading terms of the other two coefficients give $2a^2\lambda=c$ and $8a^2\mu=(c+G)^2-a^2$. Subtract $(p/Q)J$ from the scaled $w$ coefficient and divide by $n$. The polynomial to test in degrees at least $2J_0-2$ is
$$
 \begin{aligned}
 X={}& Q^2(R+(x+P)(cx+K))+QD((c-G)x+K-GP)\\
     &-(x+G+P)D^2-c[m x^5/n]_+ .
 \end{aligned}
$$
The omitted term $-D^3/Q$ has degree at most $2J_0-3$ at infinity. The replay checks this identity against the original coefficient and verifies the bound on $J$ after (4). The coefficients of $X$ in degrees $2J_0+1$ and $2J_0$ recover $r,v_0$ successively. Keep the next two coefficients and the three coefficients in degrees $4+J_0,3+J_0,2+J_0$ of
$$
 N=n(U^2+4RQ(GQ+2D))-2a x^4 U+4a^2m x^3-((c+G)^2-a^2)m x^5 .
$$

**Finite conditions.** For a repeated sign add $F(1,z)=U(1)+2(1+z)(p(1)+Q(1)(z+h))=0$, meaning both expressions vanish at the omitted point. For separate marks $Q(i)\ne0$ and $z_i=p(i)/Q(i)$ by Section 1. Comparing constant terms and evaluating $F$ at this root gives
$$
 L=U+2Q(cx+K)-2GD,\qquad B_*=2QR-PU,\qquad
 QL-2D^2=QB_*-DU=0\bmod m .
$$
The two coefficients of each remainder give four equations. Also include the consequences $UL-2DB_*=0$ at both marks, valid because $Q(i)$ is a unit.

## 3. Finite linear algebra

The [C++ code](cyclic_elliptic_separate.cpp) works with polynomials over the field of five elements in increasing graded reverse lexicographic order. Start with the equations just obtained. Row operations, multiplication by a variable and exact division by a variable known nonzero preserve vanishing on the locus under consideration. To find divisible combinations, project to terms having exponent zero in that variable and eliminate, carrying the full polynomials. Every term of each dividend is checked for divisibility. The choice of shifts can omit consequences. Only the leading terms actually obtained are used.

| Finite marks | Ordered variables | Allowed divisors | Pivots through degree 7 | Remaining monomials |
|---|---|---|---:|---:|
| Repeated sign | $s,K,P,G,z,t,c$ | $c,t$ | 3,364 | 68 |
| Opposite signs | $s,t,K,P,G,d,b,a,c$ | $c,a$ | 11,096 | 344 |
| Zero and a sign | same | $c,a$ | 11,165 | 275 |

In every row **every monomial of degree six and seven is a leading term**. Any higher monomial is divisible by one of degree six. Thus the indicated remaining monomials span the coordinate ring of the reduced admissible locus over the algebraic closure, by division. Equivalently these relations vanish on its affine closure, which has a finite-dimensional coordinate ring. The last column gives upper bounds on numbers of geometric parameter points, with the sign convention fixed. They are not counts of lifted curves.

## 4. Total ramification

Now $I=3P_\infty$. Take $z$ of pole order two. The basis $1,x,z$ embeds the cubic. Remove the $z^2$ coefficient by translation and scale $z$ to make the $x^2$ coefficient on the right one. These choices have finite ambiguity. The relation is
$$
                 z^3=H z+E,\qquad \deg H\le1,\quad E=x^2+r x+v_0 .
$$
Indeed the pole orders force $z^3$ and $x^2$ to have nonzero coefficients. The pole of $V$ has order four. The pole bound on $A/q$ is three, and (3) excludes a term of order three since $x^3V^2$ has order 17. Thus $A/q=\lambda z+\mu$.

Write $2a mV=U+2pz+2Qz^2$ with $Q$ monic. The pole bound $(4+3J_0)P_\infty$ gives degree bounds $J_0+1,J_0,J_0$. In particular a term $x^2z^2$ is essential for two distinct finite fibers. Use the same scalings as in Section 2. The [total ramification replay](cyclic_elliptic_total.py) checks multiplication and uses
$$
 \begin{aligned}
 U&=a[x^4/n]_+-[p^2/Q]_+-HQ,\\
 J&=n(UQ+p^2+HQ^2)-a x^4 Q,\\
 X&=n(Up+2HpQ+E Q^2)-a x^4 p-m x^5,\\
 N&=n(U^2+8EpQ)-2a x^4 U+4a^2 m x^3-8a^2\mu m x^5.
 \end{aligned}
$$
Here $2a^2\lambda=1$ by the leading term of $X$.

**Separate marks.** Use $Q,D,p$ from Section 2 and $H=Gx+K$. The leading term of $N$ gives $8a^2\mu=G^2-a^2+8P$. The two highest terms of $X$ recover $r,v_0$. Use degrees four and three in $X$, and six through four in $N$. The same finite equations hold with $L=U+2Q(H-P^2)-4PD$ and $B_*=2QE-PU$ by comparing $U/(2Q)=z_i^2-H$ at each mark. In both distributions, the eight variables $s,t,K,P,G,d,b,a$ give all 3,003 pivots through degree six, including the constant. Only $a$ is divided out. This case has no admissible reduction.

**Repeated value.** Use $y=x+s$, $Q=y$, $p=by+t$, $H=-dy-u$ and reexpress $E=y^2+ry+v_0$. We have $t^2=-ja$ by $J$. The leading term of $N$ gives $8a^2\mu=d^2-a^2+8b$. The coefficients in degrees four through one of
$$
                 y^3 E+y^2 H p-p^3-y[m x^5/n]_+
$$
vanish by $(yX-pJ)/n$. The first two recover $r,v_0$. For $j=0$ the last two at $t=0$ are coprime in $s$. For $j=1$, $t\ne0$ and they determine $b,u$ successively with coefficients $2t^2,-t$ in degrees one and two. Substitute in degrees five, four and three of $N$ and clear powers of $t$. The resultants in $d$ of the first equation with the other two have gcd $t^{16}$ in the two variables $t,s$. Thus they admit only finitely many common points with $t\ne0$. The first equation has constant term $-2t^5$ in $d$, leaving finitely many $d$ as well.

## 5. The collinear exception at an unramified infinity

It remains to allow $C_3\ne0$. There are two distinct finite values since a repeated value would make the marks noncollinear. Take plane coordinates $[X:Z:T]$ with $x=X/T$ and $Z=0$ cutting out the marks. Scale $Z$ so the monic-in-$X$ normalization below holds for $L$. In the chart $X=1$ write $z=Z/X$, $t=T/X$ and
$$
  n=1-ot,\quad m=(1-t^2)/n,\qquad
  F=t m+z L,\qquad L=D+Hz+c z^2,\quad
  D=1+h t+k t^2,\quad H=l+u t .
$$
Indeed the restriction of the cubic to $Z=0$ fixes its first term up to scale. The coefficient of $X^2Z$ is nonzero because $P_\infty=[1:0:0]$ is unramified. Also $c\ne0$ since the pencil has no base point. In the quadratic presentation of $\mathcal L$ normalize $u_{\rm sec}=\sigma X Z$, $q=T Z$, $v_{\rm sec}=\sigma V$ where subscripts distinguish sections from parameters.

Put $V=U+zB+c g z^2$, $U=a+bt+dt^2$, $B=f+rt$, $a\ne0$. After division by the five common factors, the reduced equation reads
$$
  2A+2\sigma t^5 B_{\rm sec}=-n L V^2-tV+zt^3 .
$$
At $t=0$ we have $zL=0$ and $2A=-a^2 L$ in the fiber ring. Both sides have degree at most two, so their coefficients agree. The vanishing at finite signs then gives
$$
         2A=-a^2(m+Hz+c z^2)+o\delta t(1+t)+\rho tz .
$$
The extra coefficient $\delta$ is necessary for the mark at zero.

Write $Y=1-t^2$, $S=(nU^2-a^2)/t$. Reducing the equation by the monic cubic in $z$ and cancelling $t$ gives the following three expressions modulo $t^4$:
$$
 \begin{aligned}
 C_0'&=(nU^2D-a^2m)/t+o\delta(1+t)-Y(2UB-cg^2tm)+U,\\
 C_1'&=S H-Y(2Ucg+B^2-cg^2D)+B-t^2,\\
 C_2'&=S-Y(2gB-g^2H)+g .
 \end{aligned}
$$
All coefficients through degree three vanish, with the exception of the constant in $C_1'$ which determines $\rho$. The [collinear replay](cyclic_elliptic_collinear.py) verifies the polynomial division. When $g=0$ the equations with $a$ inverted give the unit ideal.

### Scaling the remaining equations

For $g\ne0$, in the next formulas reuse the letters for normalized parameters. Substitute
$$
 \begin{aligned}
 U_{\rm old}&=a U,\quad U=1+bt+dt^2,\qquad
 D_{\rm old}=D/a,\quad D=a+ht+kt^2,\\
 H_{\rm old}&=H/a^2,\quad g_{\rm old}=a^2/w,\quad
 c_{\rm old}=c w^2/a^3,\quad \delta=a v.
 \end{aligned}
$$
Keep $B=f+rt$ and put $S=(nU^2-1)/t$, $G=-S_0-S_2$, where subscripts denote coefficients. The third equation becomes $S-Y(2B/w-H/w^2)+1/w=0\bmod t^4$. Thus
$$
 wG=1,\quad S_1+S_3=0,\qquad H=2wB-w-w^2(S_0+S_1t).
$$
The sum of the odd coefficients of the normalized second equation gives $r=G[t]H$, so $r=wS_1$. Its linear coefficient gives $c(h-2bw)=0$, hence $h=2bw$. Retain the quadratic coefficient and the four coefficients of the normalized first equation.

### One value of the jet parameter for both points

For $o=1$ the two local tests (1) and (2) use the same section $C_3=\theta Z^2$. At $P_\infty$ its quadratic coefficient in the frame $v_{\rm sec}=1$ with parameter $u_{\rm sec}/v_{\rm sec}$ is $\theta\sigma a$. Here $\tau=-\sigma a/2$, so $\theta=\sigma a^3$ in the residue field.

At the zero mark $[0:0:1]$ we have $V=ad\ne0$. The corresponding quadratic coefficient with parameter $q/v_{\rm sec}$ equals $\theta\sigma ad=a^4d$. Also $A/v_{\rm sec}=\sigma v/(2d)$ and $B_{\rm sec}/v_{\rm sec}=kd/2$ by the homogeneous equations. Consequently (2) forces
$$
                              a^4=2\sigma v k^2 .
$$
This condition uses the sign in the actual divided equation. Both signs must be checked.

The replay takes a Gröbner basis in $v,h,f,k,a,c,w,b,d$. For $o=0$ use $v=0$. For $o=1$ the equation $S_1+S_3=0$ becomes $(b-d)(b-d-2)=0$. Use both factors and both signs in the jet equation. All five ideals have a pure power of every variable in their leading ideals. Their basis sizes in the replay are 19, 30, 28, 40 and 40. This proves finiteness even on the collinear exception.

## 6. Returning to actual curves

These arguments bound normalized data, including the source, the rows and the marked divisor. In the ramified cases the functions $x,V$ recover the finite poles, $q$ is determined up to scale by $I+\Delta$, and (3) recovers $W$. In the collinear case the chosen coordinates, the rows and the cubic determine the same data. In either presentation $B_{\rm sec}$ is unique once the other rows are given.

For the [horizontal closure argument](cyclic-elliptic-compatibility.md#5-passing-back-to-actual-curves), the three simple centers persist on the special fiber. The six values and first derivatives of the divided equation together with the quadratic coefficient at the infinity mark have rank six on $C$, since seven zeros with multiplicities exceed its degree. Their block on the three intercepts is zero. Select six independent rows and append the three cubic coefficients. The intercept block in the latter is diagonal with units from the simple roots of the quartic of slopes. All nine equations belong on reduction to the ideal of the intercepts and the six entries of $C$. The invertible block therefore forces these nine quantities to vanish locally. The quartic coefficients fix the slopes. Nonvanishing of $v$ and unramifiedness at any marked zero are open.

Take a generic special-fiber divisor in the normalization of a characteristic-zero component through the reduction. The same conditions hold there. The argument includes every ramification index of the residual pencil at infinity, including a possible change of that index, and allows collinearity to change. Hence there are only finitely many normalized reductions at these generic points. The remaining choices have the common presentation dimension on the two fibers. For example one can use a Weierstrass cubic with a chosen degree-six bundle, matched by translation up to the finite choices of division by six, and a common scale. The dimension formula for the closure over a discrete valuation ring now gives dimension zero after removing the presentation choices.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_separate.py"
python "$d/cyclic_elliptic_total.py"
python "$d/cyclic_elliptic_collinear.py"
~~~

The scripts require Python with NumPy and SymPy, plus a C++17 compiler for the first two. Run without disabling assertions. These calculations do not control other planes, coincident common zeros, singular source reductions, or a mark ramified over zero.
