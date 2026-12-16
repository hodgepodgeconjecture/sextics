# Three noncollinear marks on a trigonal elliptic curve

**Result for review.** Keep the [paired plane and exact divided equation](cyclic-elliptic-drop.md#1-the-rank-three-equation) on the fixed member. Suppose the reduction has a smooth elliptic source, with $u,q$ sharing exactly three distinct zeros $\Delta$ where $v$ is a unit. The residual degree-three pencil $x=u/q$ is unramified over $0,1,-1,\infty$. Choose one mark over each of $0,1,-1$. Assume the three marks are noncollinear in the complete degree-three embedding, equivalently $\mathcal L\ne\mathcal O(2\Delta)$.

Then an actual family of elliptic normal sextics through such a reduction has dimension at most one. The same bound holds with two marks over zero and one over either sign by Section 6. This allows arbitrary ramification at five. There is a new three-dimensional family of birational projected images in characteristic five with lifts on an open through modulus $3125$ of the original equation. The three conditions for the next digit leave at most finitely many normalized points of this family, even over the algebraic closure. The [replay](cyclic_elliptic_trigonal.py) verifies the polynomial calculations and an explicit lift. The dimension and valuation arguments are mathematical deductions.

## 1. A quartic with prescribed values

Write $I$ for the fiber at infinity. The reduced sections have divisor $(q)=I+\Delta$ and $\mathcal K=\mathcal O(I)=\mathcal L(-\Delta)$. Use $v=1$ in local frames at the marks. Write $e=5$ and $O(e^j)$ for valuation at least $j$ with $v_5(e)=1$. We require $\Phi=7F_*/e$ zero modulo $e^5$ for the necessary conditions.

Here are details that apply under ramification. Use the [three-point estimates](cyclic-elliptic-three.md#3-local-estimates-for-three-marks) in $h=q$ at its moving zeros, writing $u=c+i' h+\cdots$. For the initial bounds the nine jets detect $C$ and the cubic coefficient at each mark has a unit linear term in $c$. Thus $c=O(e),\ C=O(e^2),\ i'=i+O(e)$ for $i=0,\pm1$. The six values and first derivatives detect $C$ by themselves since $\mathcal L(-2\Delta)$ is nontrivial of degree zero. They give $C=O(e^3)$. The cubic at zero gives $c=O(e^2)$. At each sign the cubic and quadratic give
$$
           2c+eA_i=O(e^2),\qquad A_i^2=O(e),
$$
where $A_i$ denotes the value of $A$ at that center. Indeed the quartic part is $u h(u(u+eA)-h^2)$, whose quadratic term after the cubic substitution is $-i e^2 A_i^2/4$ modulo $e^3$.

Now all intercepts are $O(e^{3/2})$. The constant and linear coefficients outside $-42C$ are $O(e^4)$, by the same quartic and the terms $-e A h(h-eB)^3$ and the pure powers. Thus $C=O(e^4)$. At zero the quadratic gives $-3e^3 A_0 B_0^2=O(e^4)$. Here $B_0$ is a unit. Indeed, with $r=x^3-x$ the reduction divided by $q^6$ and multiplied by $r$ gives
$$
     2(x^5 r A/q+r B/q)=U^2-x^4 U+r x^3,\qquad U=r v/q .
$$
At zero $U$ is a unit by unramifiedness, and $2 B_0=U(0)$ in the local frame. Hence $A_0=O(e)$. At each sign the same quadratic calculation now gives $e^2 A_i^2=O(e^4)+O(e^3 A_i)$, so $A_i=O(e)$ as well. All intercepts are $O(e^2)$.

On reduction $A$ also vanishes on $I$ by the original divided equation, hence $A=\gamma q$. Set $W=r B/q$. Both $U,W$ have pole bound $4I$, and
$$
                2W=U^2-x^4 U+r x^3-2\gamma x^5 r .                 \tag{1}
$$
At each $i=0,\pm1$, $U$ vanishes at the two complementary points and has value $U_i\ne0$ at the mark. Conversely for such a quartic $U$ satisfying the pole bound on $W$, take $\mathcal L=\mathcal O(I+\Delta)$ and
$$
             (u,q,v,A,B,C)=(x,1,U/r,\gamma,W/r,0).
$$
These are sections of the given bundle, with $B_i/v_i=\beta_i=(U_i-i^4)/2$. The projection is birational since $v/q$ has a pole at just one point of a degree-three fiber, hence generates over the degree-three pencil by primality.

Embed by $\mathcal K$ and use an affine equation
$$
       F=z^3+H z^2+D z+E=0,\qquad
       U=C_2(z^2+H z+D)+P(z+H)+Q .                                 \tag{2}
$$
Here $F$ denotes the plane cubic only. The degree bounds for $H,D,E$ in $x$ are $1,2,3$ and for $C_2,P,Q$ they are $2,3,4$. This is the monic basis in $z$ of the coordinate ring, using the plane embedding to represent sections. At each mark $(i,z_i)$ the fiber condition is precisely
$$
       C_2(i)\ne0,\quad P(i)=C_2(i) z_i,\quad Q(i)=C_2(i)z_i^2,
       \quad F(i,z_i)=0.                                             \tag{3}
$$
In fact $U(i,z)=C_2(i) F(i,z)/(z-z_i)$.

## 2. Distinct roots at infinity

At the three points of $I$, the leading coefficient of $U/x^4$ solves $Y^2-Y-2\gamma=0$. First let the roots be distinct. The expansion through the term in $x$ is fixed for each choice of root by (1). All three choices cannot agree, since subtracting the same binary polynomial leaves a constant, violating (3). Write $\mu$ for the repeated choice, $1-\mu$ for the singleton, and set
$$
 d=1-2\mu,\quad M=(1+\mu^2-\mu)/d,\quad N=-2M,\quad K=\mu+M .
$$
The two expansions are $\mu x^4+M x^2+O(1)$ and $(1-\mu)x^4-M x^2+O(1)$. Here and below $O(1)$ at infinity means regular there.

Translate $z$ by an affine linear function so the singleton root $z_*$ is $O(1/x)$. In each large fiber interpolate the three values of $U$ in the basis $1,z,z^2$. Subtracting the common value leaves, up to bounded errors, a multiple of $F/(z-z_*)$. The errors in the three coefficients have respective orders $O(1),O(1/x),O(1/x^2)$ since the three leading values of $z/x$ are distinct. Thus $C_2$ has degree two, $P=C_2 z_*+O(1/x)$ and $Q=\mu x^4+M x^2+O(1)$. Scale $z$ to make $C_2$ monic. Comparing the singleton difference and using $F(x,z_*)=0$ gives
$$
        D C_2+2H P=d x^4+N x^2+O(1),\qquad E C_2+D P=O(x).
$$
Equivalently, with scalar parameters,
$$
\begin{aligned}
 C_2&=x^2+h x+k,\quad P=p x+n,\quad Q=\mu x^4+M x^2+q_0,\quad H=a x+b_0,\\
 D&=d(x^2-hx+h^2-k)+N-2ap,\qquad E=d(-px+2ph-n),\\
 L_0&=N+d(h^2-2k)-2ap,\qquad h L_0+2(an+b_0 p)=0 .
\end{aligned}
$$

Put $G=q_0+K$. At the marks $C_2 Q=P^2$, giving
$$
        n^2=kq_0,\qquad h G=2pn,\qquad (1+k)G=p^2+n^2.
$$
Neither $G$ nor $q_0$ vanishes. If $G=0$ then $P=0$, and if $q_0=0$ with $G\ne0$ then $n=h=0$. Either makes the marks collinear. Thus $n,n+p,n-p$ are nonzero. Set
$$
        u_0=p^2/G,\quad y=n^2/G=1+k-u_0,\quad w=y-u_0,\quad R_0=y/k .
$$
In particular $w\ne0$ and $q_0=R_0G$. Write $B_*=b_0/n$. If $p\ne0$ put $A_*=a/p$. The last scalar equation at infinity, then $F(0,z_0)=0$ and the average and half difference of the two sign equations, give
$$
\begin{aligned}
 2L_0+G(A_*+B_*)&=0,\\
 L_0+4d u_0 k+B_*R_0G+R_0G/k&=0,\\
 L_0+4d u_0 k+B_*G+G/w&=0,\\
 L_0+4d y(2u_0-1)+G A_*-G/w&=0 .
\end{aligned}                                                        \tag{4}
$$
For instance the cubic equations are obtained by evaluating $E C_2+D P+H Q+Q z_i$ at each mark.

Adding the last two rows and subtracting the first gives $(3u_0-1)k=(2u_0-1)(u_0-1)$. Thus $u_0\ne1,1/3$ and $k$ is determined. Now $G=K/(1-R_0)$, and the determinant of the first three rows in $L_0,A_*,B_*$ is $-G^2(u_0-1)/k$. Substituting their solution into the definition of $L_0$ and multiplying the residual by $2(u_0-1)(3u_0-1)$ gives a polynomial of degree five in $u_0$ with leading coefficient $64d$. The replay checks the identity. So for fixed $\mu$ there are finitely many choices.

If $p=0$, then $h=a=0$ and the middle two equations give $N-2dk=-K$. Again $k$ and then all remaining entries are determined up to finite choices. This proves the bound of one parameter for distinct roots.

## 3. The three parameters at a double root

Now $\gamma=-1/8$. By (1) the three expansions of $U$ are
$$
                   x^4/2\ \pm m x^3+O(x),\qquad m^2=-3/4.
$$
If all signs agree the remainder belongs to $H^0(I)$, hence is affine linear in $x,z$. This cannot distinguish one point from two others at the same finite value. Take $m$ with the sign used twice and translate $z$ as before. The same interpolation with errors of order $O(x)$ gives $\deg C_2=1$, constant $P=n$, and $Q=x^4/2+m x^3+O(x)$. Normalize $C_2=h=x+k$. Then $z_i=n/(k+i)$, $k(k^2-1)\ne0$, and (3) gives
$$
            n^2=k(k^2-1)/2,\qquad Q=x^4/2+m x^3-(k/2+m)x+(k^2-1)/2 .
$$
Indeed $h Q=n^2$ modulo $r$. Conversely these three marks are noncollinear by the nonzero quadratic coefficient of their interpolating polynomial in $i$.

Writing $d=-2m$, comparison at infinity gives $H=a h+b_0,\ D=d x(x-k)+e_0,\ E=(J-nd)h+f_0$. The three cubic conditions are exactly
$$
                       h^3 F(x,n/h)=(J h-n/2)r .                      \tag{5}
$$
The two sides have the same leading coefficient and agree at $h=0$ and the three marks. Comparing the coefficients of $h,h^2,h^3$ determines $b_0,e_0,f_0$ uniquely. Explicit formulas are in the replay, which also verifies (1) has degree at most four after monic division.

We have three parameters $k,a,J$ up to finite choices. Conversely the image recovers the normalized source, $x,v/q$ and then $U$. These fix the singleton, the translate and the scale of $z$ up to finite choices. Smoothness and unramifiedness hold on a nonempty open by the example below. Write
$$
              \beta_i=b+t i+i^2/4 .
$$
Equation (5) and $U_i=h_i F_z(i,z_i)$, with $h_i=k+i$, give
$$
 \begin{aligned}
       2t&=an+(6k^2-2)m+J(3k^2-1)/n,\\
       nJ&=(kt-b)/2-n^2m-1/8 .
 \end{aligned}                                                       \tag{6}
$$
Thus $k,b,t$ also recover all parameters up to finite choices.


## 4. The constraint at infinity and the three finite equations

Work again over the valuation ring in the double-root case. The estimates of Section 1 give $A=O(e)$ at the three moving finite centers. At the three remaining zeros of $q$ use $u=1,\ h=q,\ Z=v$. The exact equation at $h=0$ gives $A(0)=O(e^3)$, since the mixed term there is $(-eB)^3$ and $C=O(e^4)$. Consequently $A=\eta q+O(e)$ globally for some scalar $\eta$. Indeed evaluation at the six zeros has rank five on reduction with kernel spanned by $q$, and the lifted $q$ vanishes at the moving zeros.

At each of the three points over infinity the coefficient of $h^2$ now gives
$$
                        (2Z(0)-1)Z'(0)=O(e).
$$
The reason is that modulo $e$ the only contributions through this degree are $h(Z^2-Z)-42A$ and the coefficient of $h^2$ in $A$ is $O(e)$. Here $Z'(0)$ is a unit since $Z=U/(xr)$ on reduction with first derivative $\pm m$ in $1/x$. Thus $Z(0)-1/2=O(e)$ even allowing ramification. The linear coefficient to the next order gives
$$
                42 A'(0)=Z(0)^2-Z(0)+O(e^2)=-1/4+O(e^2).
$$
Terms from $(h-eB)^3$ begin at $O(e^2)$ in this coefficient, and terms with $eA(0)$ have still higher order. Hence $A+q/168$ has values and first derivatives $O(e^2)$ at all three centers. Since $\mathcal L(-2I)$ is nontrivial of degree zero, the six jets have a unit minor. We conclude
$$
                            A=-q/168+O(e^2)                           \tag{7}
$$
globally. In particular all three finite values $A_i/e$ reduce to zero.

Put $C_4=\overline{C/e^4}$. In the finite frames $v=1,h=q$ the constant and linear coefficients at order four give $C_4(0)=0,\ C_4'(0)=-\beta_i^5$. Thus $C_4/q$ is a section of $\mathcal K$, represented by an affine linear function $l$ of $x,z$. It is uniquely determined by $l(i,z_i)=-\beta_i^5$ because of noncollinearity. From (6) and $z_i=(k^2-ki+i^2-1)/(2n)$ we get
$$
                       l_x=-t^5-k/4,\qquad l_z=-n/2 .
$$

The quadratic coefficient at order four gives
$$
               2[h^2]C_4=\beta_i^3(\gamma+\beta_i) .                  \tag{8}
$$
To see this directly, the cubic coefficient with (7) first gives $c=O(e^3)$, since the term $eA_i$ has this bound. In degree two the contributions other than $-42C$ are then $e^4\gamma\beta_i^3$ from $-eA h(h-eB)^3$ and $7\binom62 e^3\beta_i^4$ from the pure sixth powers, modulo higher valuation. Here $42\equiv2$ and $7\binom62/5\equiv1$ modulo five.

In the reduced frame $h=r/U$, so $[h^2] C_4$ is the derivative of $l$ along the curve times $U_i/r'(i)$. Differentiate (5) at $i$ and use $U_i=h_i F_z(i,z_i)$. Multiplying (8) by $r'(i)h_i^2$ gives the following three conditions on $k,b,t$:
$$
 \begin{aligned}
 0=E_i={}&r'(i)h_i^2\beta_i^3(\gamma+\beta_i)\\
 &-2U_i\big((-t^5-k/4)h_i^2+n^2/2\big)
     -r'(i)\big(nJ h_i-n^2/2\big),\qquad i=0,1,-1 .                  \tag{9}
 \end{aligned}
$$
Use $U_i=2\beta_i+i^4$, $n^2=k(k^2-1)/2$ and (6) to remove $n,J$.

### Why only finitely many triples remain

Let $R_\pm=\operatorname{Res}_b(E_0,E_{\pm1})$. They both have degree 26 in $t$ at every allowed $k$. Here is a check including the leading coefficient. Put $t=s^{-3}$ and $b=B s^{-5}$. Through order two,
$$
 s^{20} E_i=h_i^2\big[r'(i)(B^4+4i B^3 s^2)+4B+4i s^2\big]+O(s^3).
$$
At $s=0$ the first quartic has four simple roots. Its only root in common with either other quartic is $B=0$, since $r'(0)\ne r'(\pm1)$. That root of the first quartic lifts with order at least three, and the other quartic evaluated there has order exactly two. Thus the resultant of the scaled quartics has valuation two. It equals $s^{80} R_\pm(s^{-3})$, giving the claimed degree. At $k=2$ the two resultants have no common root for either choice of $m$, as checked by the replay. Their resultant in $t$ is therefore a nonzero polynomial in $k$ for each choice of $m$. Only finitely many $k$ are possible, then finitely many $t$ and finally finitely many $b$ from $E_0$.

## 5. Attained precision and actual dimension

Take $g^2=3$ in $\mathbb F_{25}$ and $(k,n,m,a,J)=(2,g,g,0,-1)$. The replay checks smoothness, all four unramified fibers, and the complementary zeros. Here $(b,t)=(1+g,0)$ and $(E_0,E_1,E_{-1})=(1-g,1,g-1)$. In particular this reduction cannot pass the next digit, even after ramification.

For a direct lift, keep the chosen $z_i$ fixed and adjust the constant-in-$z$ coefficient of a lifted cubic by a quadratic in $x$ so the marked points remain on it. Represent $H^0(\mathcal L)$ by quartic numerators divided by $r$. Use $r,xr,zr$ and
$$
                   \frac{r}{x-i}\frac{F(i,z)}{z-z_i}
                     \qquad(i=0,1,-1).
$$
The latter three separate the marks and the former span the remaining space. The derivative of $\Phi$ in the first five rows $u,q,v,A,B$ has rank 27 at the example. With $C$ it has rank 33. The replay solves for three integral corrections using the lifted basis, substitutes the actual ambient coordinates into the protected sextic, clears $r^6$, and checks all coefficients modulo $5^5$ on the lifted cubic.

Rank 27 holds on a nonempty open since the image vanishes on $3\Delta$ and the space of such sections of $\mathcal L^6$ has dimension 27. This rank proves the three corrections exist throughout that open. Start with $C=0$ and lifts preserving the common zeros and $A=\gamma q$. The first error vanishes through degree two at the marks. After the first correction $A_i=O(e)$, and the cubic equation modulo $e^2$ gives $c=O(e^2)$. In degrees zero through two the mixed and pure terms are then $O(e^4)$, as in Section 1. Thus the next two errors after division and reduction still vanish on $3\Delta$, and the same derivative removes them with $C=0$.

Finally the special-fiber chart persists locally in the divided equations. Adjoin the three moving simple zeros of $q$ near the marks. The three values and first derivatives and the three cubic coefficients give nine equations in the six coefficients of $C$ and the three intercepts. Each belongs on reduction to the ideal of these nine quantities, since setting them to zero makes the mixed quartic vanish through degree three. The block of the first six equations on $C$ is invertible by noncollinearity, and their intercept block is zero at the given point. The cubic block on the intercepts is diagonal with entries $3i^2-1$. Hence the nine quantities vanish locally in the special fiber. The quartic then fixes the three slopes, and the distinctness and unramifiedness assumptions are open.

Use the [horizontal closure argument](cyclic-elliptic-compatibility.md#5-passing-back-to-actual-curves), for instance in the chart of a monic cubic with six quadratic rows after taking a square root of the degree-six bundle. This choice is étale locally available since two is a unit. The normalization at a generic special-fiber divisor gives a valuation to which the necessary conditions above apply. The normalized reduction has at most one parameter by Sections 2–4. In both characteristics a fixed image contributes nine presentation dimensions in this chart, from eight projective coordinates on the plane and one common scale, with finite square-root and automorphism choices. All six rows in the special fiber are recovered by (1) and (2) up to those choices. The dimension formula over the valuation base therefore bounds the actual image dimension by one.

## 6. Two marks over zero

A second distribution gives the same dimension bound. Take two marks over zero, one over $j=1$ or $-1$, and none over $-j$ or infinity. The same unramifiedness and unit conditions apply. Noncollinearity follows since the line through the first two points is $x=0$. All local estimates of Section 1 still hold, using $2\beta_i=U_i\ne0$ at each point over zero. In (2) the entire numerator $U$ vanishes on the omitted fiber, so $C_2,P,Q$ vanish at $-j$. The singleton still satisfies (3).

In the distinct-root case $Q(j)=Q(-j)=0$, forcing $z_j=0$ and $P(j)=0$. As $P$ is linear this makes $P=0$, hence $E=0$ by Section 2, contradicting irreducibility. The interpolation at infinity used there needs just one finite singleton.

In the double-root case $C_2=x+j,\ P=0$ and the singleton has $z_j=0$. Denote the omitted root at zero by $s$. The family is
$$
\begin{aligned}
 H&=a x+b_0,\quad k=b_0+s,\quad e_0=j/2-sk,\\
 D&=-2m x(x-j)+e_0,\qquad E=s(x-j)/2,\\
 Q&=(x^2-1)(x^2/2+m x+1/2),\qquad
 U=(x+j)(z^2+H z+D)+Q .
\end{aligned}
$$
Indeed $Q$ vanishes at both signs. The equations $U(0,s)=F(0,s)=0$ then determine $e_0,E$, using $\deg E\le1$ and $E(j)=0$. The marked roots at zero solve $Z=z^2+k z+j/2=0$. We have
$$
      2\beta(z)=-js(z+k)-1/2\quad\bmod Z,\qquad
      \beta_j=j e_0-1/2 .
$$
The replay checks a smooth example $(j,a,b_0,s,m)=(1,0,0,2,g)$ directly through original modulus $3125$, with the same derivative ranks 27 and 33. To represent the three additional basis vectors in Section 5, use the numerators $(x^2-1)(z-2)$, its product with $z$, and $x(x+1) F(1,z)/z$.

Equations (7) and (8) apply unchanged. Determine $l$ by $l(0,z)=-\beta(z)^5\bmod Z$ and $l(j,0)=-\beta_j^5$. At either root over zero use $U_i=2\beta(z)\ne0$ and differentiate $l$ along $F=0$. At $j$ use $U_j=2j e_0$. The necessary equations become
$$
\begin{aligned}
 0&=-F_z(0,z)\beta(z)^2(\gamma+\beta(z))
          -4\big(l_x F_z(0,z)-l_z F_x(0,z)\big)\pmod Z ,\\
 0&=2\beta_j^3(\gamma+\beta_j)-4j(l_x e_0-l_z s/2).
\end{aligned}
$$
The second polynomial has value $-2j$ at $s=0$, hence $s\ne0$. Then $l_z\ne0$ by distinctness of the two marked values of $\beta$. The constant coefficient of the first remainder has coefficient $3j l_z$ on $a$ in characteristic five, determining $a$. Eliminate $a$ between the two coefficients of the remainder. The determinant in the replay and the second polynomial have degrees 11 and 6 in $k$, with leading coefficients $js^{11}$ and $2js^6$. They have no common root at $s=1$ for either sign or either $m$. Their resultant therefore leaves only finitely many $s$, then finitely many $k,a$. The same local persistence and dimension argument applies.

This leaves other distributions, collisions, different planes and singular source reductions open.

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_trigonal.py
~~~
