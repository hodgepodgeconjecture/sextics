# An eighth root of five opens a collapsed elliptic frame

**Result for review.** On the [same fixed sextic](../../data/cyclic-triple-residual/instance.rec), two explicit reductions with a marked branch over infinity have **no unramified lift** of the indicated divided data. Each has exactly 32 geometric lifts in this residue neighborhood, all isolated. An eighth root of five and an unramified extension suffice. The [replay](cyclic_elliptic_eighth.py) computes the leading equations from the protected polynomial. The 18 translates give **1,152** elliptic normal sextics in addition to the [3,456 from unramified pencils](cyclic-elliptic-sign.md). Here ramification of the degree-three map on the residual elliptic curve and ramification of the coefficient field are separate phenomena.

This is an existence result for isolated curves. Neither their number nor the nonzero restriction of the numerator gives the two motions required for the protected pairing.

## 1. A marked branch at infinity

Use the six rows $u,q,v,A,B,C$ of the [paired-plane equation](cyclic-elliptic-drop.md#1-the-rank-three-equation) and write $e=5,\ \Phi=7F_*/e$. Take a smooth cubic with affine equation
$$
 F=z^3+(x+c+d)z^2+(d x+b)z-cx^2+f x+g,\qquad
 g=-12-3c-6d-2b-f .                                                   \tag{1}
$$
The constant imposes $R=(1,2)$ on the cubic. Use the point $P=[1:0:0]$ and $Q=[1:-1:0]$ in homogeneous coordinates $[x:z:t]$. For $c\ne0$ the pole divisor of $x$ is $2P+Q$. The function $z$ has simple poles at both points and $x+z$ vanishes at $Q$. Indeed the coefficient of $x^2$ after setting $z=-x$ in (1) is zero. Write $D$ for the other two points over $x=1$ and use the degree-six bundle
$$
          \mathcal L=\mathcal O(3P+Q+D).
$$
An ordered basis is
$$
    1,\quad x,\quad z,\quad z(x+z),\quad
             (z-2)/(x-1),\quad z(z-2)/(x-1).
$$
The first four have distinct pole orders $0,2,1,3$ at $P$. The last two separate the points of $D$ by their principal parts. These properties persist near the reductions below.

### Finding the example

A way to search for this situation is to put $r=x^3-x$, $w=x+z$ and use the module basis $1,w,zw$ over the pencil. With $P$ selected and two finite marks, the numerator $U=r v/q$ has pole bound $9P+4Q$. In this basis it has the form
$$
                U=U_0(x)+wU_1(x)+zwU_2(x)
$$
with respective degree bounds $4,3,3$. The thirteen functions are independent in the monic cubic basis and exhaust the pole bound. For a first test put $A/q=\lambda w+\mu$. Then impose the same pole bound on
$$
             2W=U^2-x^4U+r x^3-2x^5r(\lambda w+\mu).
$$
Comparing the high terms and requiring the complementary zeros leads to the positive-sign example
$$
 \begin{aligned}
     F&=z^3+(x-1)z^2+x^2+x,\qquad A/q=2w,\\
     U&=x+x^4+w(x+3x^2+2x^3)+zw(-x+x^3).
 \end{aligned}
$$
The identity here is in characteristic five. In particular $U(1,z)=z-2$ modulo five. The cubic is smooth, $x=1$ cuts out $R$ and the two roots of $Z^2+2Z-1$, and $v/q=U/r$ has poles at both of the latter points. Its pole at $P$ is of order three. The coordinate $x$ has order of pole two there, so $u,q$ have a simple common zero at $P$ with $q$ vanishing to order three. The residual degree-three map is ramified there.

### The two initial frames

Set $(c,d,b,f)=(-1,0,0,1)$ and take $\sigma=1$ or $-1$. Here $u/q=\sigma x$. In the basis above the six rows are
$$
 \begin{pmatrix}
 0&\sigma&0&0&0&0\\
 1&0&0&0&0&0\\
 3\sigma&3\sigma&2\sigma&\sigma&3\sigma&0\\
 0&2&2&0&0&0\\
 4\sigma&\sigma&0&4\sigma&3\sigma&4\sigma\\
 0&0&0&0&0&0
 \end{pmatrix}.                                                      \tag{2}
$$
Both solve $\Phi=0$ on reduction. The projected map is birational, since $v/q$ cannot come from the degree-three pencil by its poles on the fiber of 1.

## 2. A local chart without redundant coordinates

Number the columns of (2) from zero. In lifts impose
$$
                   u_3=0,\qquad q_4=q_5=0,\qquad q_0=1 .
$$
This gives 36 parameters from the 36 entries and four cubic coefficients. The first three conditions require $u$ to vanish at $P$ and $q$ at $D$. The last fixes scale.

Here is why this is a local presentation of the data. Follow the simple zero $P$ of $u$ and the two simple zeros $D$ of $q$ near the named points. The bundle $\mathcal L(-3P-D)$ has degree one and determines $Q$ uniquely. Likewise $\mathcal O(2P+Q-D)$ determines $R$. Choose $x-1$ with divisor $D+R-2P-Q$, unique up to scale. Choose $z$ with poles bounded by $P+Q$ so that $x+z$ vanishes at $Q$. Cancelling the simple pole and then the constant fixes $z$ uniquely. Under $x\mapsto 1+\eta(x-1)$ the corresponding $z$ becomes $\eta z+\eta-1$. Thus $z(R)=2$ fixes the last freedom since $2+1$ is a unit. The basis $1,x,z$ presents the degree-three embedding. Its leading cubic term is $z^2(z+x)$, and the vanishing of $x+z$ at $Q$ gives exactly the coefficient rule in (1). This reconstruction works étale locally by the simple roots and the unique sections of the degree-one bundles. In particular a change of canonical presentation cannot identify two different sets of nearby coefficients.

Clear $(x-1)^6$ in $\Phi$ and reduce by (1). The 54 coefficients of the monic remainder represent sections in a subspace of dimension 36, since $\deg(\mathcal L^6)=36$. The replay checks this dimension by products of six basis elements.

## 3. The equations after the 33 unit pivots

Keep the following three free coordinates, using the indicated integral representatives of (2):
$$
                     Y=v_0-3\sigma,\qquad L=A_4,\qquad M=A_5 .
$$
The matrix $J$ of the 54 coefficients differentiated in the other 33 parameters has rank 33 modulo five. Fix a left inverse $X$ modulo five by the pivot rule of the replay and lift its entries to integers. Solve $X\Phi=0$ by the formal implicit function theorem over the unramified integers, with $Y,L,M$ free and the other entries congruent to the initial data at the closed point. Below $\Phi$ also denotes the resulting vector of 54 residuals.

Give $Y$ weight one and $5,L,M$ weight eight. Write $\pi^8=5$ and substitute
$$
                         Y=\pi T,\qquad L=5r,\qquad M=5t .
$$
Here $r,t$ are new parameters. The residuals are divisible by $\pi^{32}=5^4$. After division and reduction their span as polynomials is exactly the span of
$$
 \begin{aligned}
    E_0 &= \sigma+2T^8,\\
    E_1 &=4r^2+4t^2+2t+c_\sigma,\qquad
                   c_1=1,\quad c_{-1}=2,\\
    E_2 &=8rt-8t^2+2r-4t+2 .
 \end{aligned}                                                       \tag{3}
$$
The same calculation on the solved rows gives
$$
  u_4,u_5=O(\pi^8),\quad q_3=O(\pi^8),\qquad A_3=\pi^2 T^2+O(\pi^3),\qquad C=O(\pi^{32}).
                                                                         \tag{4}
$$
On the zero set of (3), $C/\pi^{32}$ reduces to $(0,0,3,0,0,0)$.

### Exact interpolation over five

Here are details of the finite check. It is necessary to distinguish a polynomial of degree eight from its function on the five-element field. Use an auxiliary algebra for each integer $b=0,\ldots,4$:
$$
             (\mathbb Z/5^6)[D]/(D^8-5b).
$$
Use $D$ for $Y$ and $5r,5t$ for $L,M$, successively for the 35 triples $b,r,t\ge0,\ b+r+t\le4$. The algebra can contain nilpotents. Its free basis $1,\ldots,D^7$ suffices. In the filtered calculation $5^nD^j$ has weight $8n+j$ for $0\le j<8$. The coefficient at weight $h$ is read in the $D^{h\bmod8}$ entry at digit $\lfloor h/8\rfloor$. Multiplication respects the filtration.

Use the direct substitution into $7F_*$, reduce by the current cubic and divide by five. This leaves precision through weight 39. At each step $h=1,\ldots,32$, all lower coefficients of the full residual are verified zero. Correct the 33 pivot variables at weight $h$ by applying $-X$ to the current coefficient. This is the unique correction for the solved subsystem at this weight since $XJ=1$ modulo five. At weight 32 the replay checks the solved equations vanish and retains the whole residual vector.

To see that this recovers the formal calculation, take a monomial $Y^{8u+j}L^v M^w$ with coefficient of valuation $d$. It first contributes in weight $8(u+v+w+d)+j$ as a scalar times $b^u r^v t^w$. Up to weight 32 this polynomial has total degree at most four. Its values on the 35 triples determine it, as is also checked by a rank-35 matrix. Induction on the first nonzero weight therefore verifies the claimed divisibility. At weight 32 replace $b$ by $T^8$. The two evaluation matrices of (3) and the 54 residuals each have rank three, and their concatenation has rank three. Appending the coordinates of $C/\pi^{32}-(0,0,3,0,0,0)$ at this weight still leaves rank three. The checks in weights below 32 include the other statements of (4).

Finally the span of the 33 original derivative columns and the residual coefficient vectors has rank 36 and agrees with the space of sections on reduction. Choose three entries of the residual independent on its three-dimensional span. Together with the 33 solved equations these detect a section by a unit minor, since the residual vectors are killed by $X$ modulo five. Hence solving these three divided errors really solves all 54 original coefficients.

## 4. Why every lift has the indicated scale

Consider any lift reducing to (2) over a finite extension, with $v_5(e)=1$. The three marks $\Delta=P+D$ are noncollinear in the cubic embedding, as the line through $D$ misses $P$. Thus $\mathcal L(-2\Delta)$ is nontrivial of degree zero, and values and first derivatives at the three moving centers detect $C$ by a unit minor. For this assertion one uses the moving simple root of $u$ at $P$ and of $q$ at the two finite marks.

Apply the [three-point estimates](cyclic-elliptic-three.md#3-local-estimates-for-three-marks) with $v=1$ in the local frames. The same estimates work when the two finite slopes are equal, since both cubic intercept coefficients are units. They give $C=O(e^3)$, intercept $O(e^2)$ and slope $O(e)$ at infinity. At each finite mark with $h=q$, write $u=c_0+a_0h+\cdots$ and $A_i=A(0)$. Then $a_0=\sigma+O(e)$, $2c_0+e A_i=O(e^2)$ and $A_i^2=O(e)$, so $c_0=O(e^{3/2})$.

The six values and first derivatives now improve the bound to $C=O(e^4)$. At the finite marks the quartic contributes at worst $c_0^3$ or $e A_i c_0^2$ to those jets. At infinity use the stronger intercept bound there. The other terms outside the linear block on $C$ are $O(e^4)$ in these jets by the [local expansion](cyclic-elliptic-compatibility.md#1-divisibility-at-the-moving-centers). The finite quadratic coefficient then gives $e^2 A_i^2=O(e^3 A_i)+O(e^4)$, so $A_i=O(e)$. The two principal parts at $D$ give $L,M=O(e)$.

At infinity write $h=u$, $q=c_0+a_0h+g_0 h^2+\cdots$ and $\tau=A(0)$. The same expansion in degrees five down to two gives
$$
 g_0=42\tau+O(e),\quad a_0=-e\tau g_0+O(e^2),\quad
 c_0=-e\tau a_0+O(e^3),\quad e\tau c_0=O(e^4).
$$
These relations only use the local intercept and slope bounds and $C=O(e^4)$. They imply $\tau^4=O(e)$, hence $v_5(A_3)\ge1/4$ since changing the frame multiplies by a unit.

By uniqueness in the solved subsystem every lift is on its formal graph. The terms of weight below three in (4) say on this graph that
$$
                    A_3-Y^2\in(5,L,M,Y^3).
$$
If $0<v_5(Y)<1/8$, then $v_5(A_3)=2v_5(Y)<1/4$, impossible. Thus $Y/\pi,L/5,M/5$ are integral after a finite extension. This justifies the substitution in Section 3 for every lift, including those with arbitrary ramification.

## 5. Simple roots and exact embedded curves

At $T=0$ the first equation is impossible. In particular there is no lift with all three free increments divisible by five, even over an arbitrary unramified extension.

Over the algebraic closure of the residue field the first equation has eight distinct roots. For the other two equations use the two different roots of $Z^2+2Z-1$. In that algebra put $H=2(r+tZ)$. Then
$$
                 H^2+ZH+2Z+c_\sigma=E_1+E_2 Z .
$$
The discriminants on the two sheets are both $2$ for the positive sign and both $-2$ for the negative sign. There are four simple choices for the pair of values of $H$, giving four simple pairs $r,t$. Thus (3) has exactly 32 simple roots for each sign. Hensel's lemma lifts all of them after adjoining $\pi$ and allowing a finite unramified extension. Every lift lies over one of these simple roots by Section 4, and uniqueness in Hensel’s lemma holds also after further extension. Their $Y$ has valuation $1/8$ in the normalization $v_5(5)=1$. Inverting five makes the derivative of the original square system invertible since the pivot block and the three divided derivatives are invertible.

For independence of the frame, use $P$ with $u(P)=0$. In the frame of the function $z(x+z)$ the values at $P$ are precisely the entries of column three. By (4), $q(P)=O(\pi^8)$, $v(P)$ is a unit and $C(P)=O(\pi^{32})$. In the [exact equation](cyclic-elliptic-drop.md#1-the-rank-three-equation) at this point the terms outside the unit coefficient on $C(P)$ are $O(\pi^{40})$. The two small pure sixth powers are divided by five and the surviving mixed term has the factors $5Aq(q-5B)^3$. Thus $C_3=O(\pi^{40})$, where the subscript here is the **column**.

At the two points of $D$ we have $q=0$, $A=O(\pi^8)$ by the two free coordinates and $u=O(\pi^8)$ by (4). The same exact equation gives $C=O(\pi^{40})$ there since $v$ is a unit. The two principal parts form an invertible block, so the last two entries of $C$ are $O(\pi^{40})$.

Replace the last row by $C/\pi^{32}$ and work modulo $\pi^3$. In columns four and five only $v,B$ can have nonzero entries, and their two-by-two block is a unit by (2). In the remaining four rows, column three has only $A_3=\pi^2 T^2\bmod\pi^3$. Rows $u,q,C/\pi^{32}$ are independent on reduction in columns zero through two by (2), (4) and the computed value of the last row. The determinant after row replacement has order exactly two in $\pi$. Consequently all six rows are independent in characteristic zero.

The local chart and invertible derivative give reduced isolated elliptic normal sextics. They are algebraic by isolation over a number field. The 32 choices remain distinct as images for each sign. To spell out the specialization point, an isomorphism identifying two generic embedded images extends over good reduction. One can choose compatible origins by translating one by the image of the other and then use short Weierstrass equations with unit discriminants, whose isomorphism has unit scaling. The sections agree up to a common unit since they define the same generic map and have nonzero reductions. The reduced map is birational, so it fixes the named marked points under the identification. The reconstruction in Section 2 now identifies the two coefficient sets, impossible for different simple roots. The two signs are distinguished by the doubled value of $u/q$, and both have a mark over infinity, distinguishing them from the earlier finite distributions. The same trivial plane stabilizer gives 18 disjoint translates for each curve.

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_eighth.py
~~~

## 6. A screen for two motions

In this local presentation, append the two equations $A_4=A_5=0$ to the **special-fiber** equations. These hold on the reduction of any family of actual lifts with this marking pattern by Section 4. They need not hold in characteristic zero. The replay checks that the rank in 36 variables rises from 33 to 35 at both examples. To search for two motions in this chart, only points of augmented rank at most 34 can work.

Indeed, locally on the special fiber the six values and first derivatives and three cubic coefficients force $C$ and the three intercepts to vanish. The argument is the [invertible jet block](cyclic-elliptic-trigonal.md#5-attained-precision-and-actual-dimension), interchanging $u,q$ at the infinity mark. The quartic fixes the three slopes. Hence the marks persist. At a generic special-fiber divisor of a normalized horizontal closure the valuations in Section 4 still force $A_4=A_5=0$ on reduction. The reduced special fiber of that closure therefore lies in the augmented locus. The [dimension formula](cyclic-elliptic-compatibility.md#5-passing-back-to-actual-curves) and tangent dimension give the stated necessary rank bound. Other reduced images remain open.
