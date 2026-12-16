# Two Prym moduli and a product of curves

**Reduction and obstruction for review.** For the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) there are representatives of all 67 tests which separate into products over a rational two-parameter field. On the generic surface over these two parameters the 67 resulting two-forms are independent **over the algebraic closure of the two-parameter field** modulo field exact forms, **allowing arbitrary poles, even on correspondences between the curves**. This locates a direction that has to occur in any primitive of one of these representatives. The full four-variable primitive and the protected certificate are open.

The main formulas are (1), (3), (5) and the [two-variable operator](#an-equation-allowing-both-moduli-to-move). The separation uses a second point of the *same* sixth-root curve. It keeps the [72-sheet cover](cyclic-prym-sheets.md) in one factor. The four-variable tests allow differentiation in both moduli. The independence statement only concerns integration with the moduli fixed, after the indicated changes of representative.

## Representatives with a holomorphic last factor

Work over $\mathbb C$ with $k=5/7$. Put
$$
\begin{aligned}
 a_1=\ell&=k(r^3+rd+cd),&
 a_2=m&=r^6+k((r^3+r^2)cd+rd^3),&
 a_3=n&=c^6+d^6,\\
 b&=m-\ell^2/4,&
 D(p)&=p^2-4p^3-4n+18np-27n^2,&
 J&=\det\frac{\partial(\ell,m,n)}{\partial(r,c,d)} .
\end{aligned}
$$
Use the two characters on a single curve
$$
 y_-^6=(p-b)^5(p-m)^4D(p),\qquad y_+y_-=(p-b)(p-m)D(p).
$$
Let $\partial_i$ be the three partials in $a_i$ extended to $\mathbb C(r,c,d)$ by separability. Write
$$
 \psi_-=\frac{\ell\,dp}{y_-},\qquad
 \psi_0=\frac{dp}{y_+},\qquad\psi_1=\frac{p\,dp}{y_+}.
$$
These are a basis of the primitive holomorphic forms, in the sense of the two primitive deck characters.

Use the box labels and the convention $w^3 N=h(r,c,d) s_{\rm old}^i T^j$ from the [41-label](cyclic-prym-graphs.md#derivation) and [26-label](cyclic-prym-dual.md) formulas. Write $B=h/J$ and use the following table.
$$
\begin{array}{c|c|l}
 (i,j)&\text{number}&S\\\hline
 (1,0),(1,1)&2+4&B-\partial_1(\ell B)-\partial_2(2m B)-\partial_3(3n B)\\
 (2,0),(2,1)&18+15&\partial_2 B\\
 (3,0),(3,1)&13+4&\partial_3 B\\
 (1,3),(1,4)&4+3&\partial_1 B\\
 (2,3)&4&\partial_1 B
\end{array}
$$
Test absolute exactness of
$$
 \boxed{S\,d\ell\wedge dm\wedge dn\wedge
 \begin{cases}
   \psi_- & j=1,4,\\
   2\psi_0-6\psi_1 & (i,j)=(2,3),\\
   9n\psi_0-\psi_1 & \text{otherwise}.
 \end{cases}}                                                       \tag{1}
$$
By the [fixed-member argument](cyclic-prym-fixed.md) one nonzero combination in either sign suffices. The corresponding tests are necessary too. For example, for the quadratic $vx$ use $\psi_-$ with
$$
                 S=(\partial_1+(\ell/2)\partial_2)(c/J).
$$
The equation directly for the protected label uses $S=\partial_3(r^3c^3/J)$ with the last line of (1).

To see the table, the unmodified tests differentiate relative differentials on the genus-four curve, followed by the Prym traces. For $j=1,4$ the simple-pole form is $T\,ds_{\rm old}/F_T$. For the last two cases of (1) it is $s_{\rm old}\,ds_{\rm old}/F_T$ and $ds_{\rm old}/F_T$ respectively. The differentials displayed in (1) are their images up to the fixed trace constants, common within each sign. First convert the spatial volume to $d\ell\wedge dm\wedge dn/J$. Move the derivative off the *whole* relative differential by absolute integration by parts, dropping a common sign. This gives the partials in the last four rows. In the first row variation of the coefficient $C$ of $s_{\rm old}$ acts by changing $(\ell,m,n)$ to $(\ell/C,m/C^2,n/C^3)$ and multiplying the simple-pole form by $1/C$. Differentiating at one gives the first row. The change of lift contributes only exact terms as in the [trace proof](cyclic-prym-traces.md).

## Straightening the five points

Order the three roots of $D$ as $\rho_0,\rho_1,\rho_\infty$. Choose the fractional linear coordinate $x$ sending these to $0,1,\infty$ and put
$$
 s=x(\infty),\qquad u=x(b),\qquad v=x(m),\qquad
 p=\rho_\infty+\frac q{x-s},\qquad q=s(\rho_\infty-\rho_0).
$$
Here $s,u,v$ are new parameters. Work at the generic point, in particular away from all collisions. The curve becomes constant over the direction keeping $u,v$ fixed. Indeed for
$$
           g(X)=X(X-1)(X-u)^5(X-v)^4
$$
we get
$$
 D(p)=\frac{-4q^3 x(x-1)}{s(s-1)(x-s)^3},
 \qquad
 y_-^6=-\frac{4q^{12}}{(x-s)^{12}}\,\frac{g(x)}{g(s)} .                \tag{2}
$$
Take the sixth root $Y_s$ of $g(s)$, and a compatible sixth root $Y_x$ of $g(x)$. Up to a constant, the negative test in (1) becomes
$$
 \boxed{du\wedge dv\wedge
        \frac{S\,n(27n-1)Y_s\,ds}{(s-u)^2(s-v)^2}
          \wedge\frac{dx}{Y_x}.}                                    \tag{3}
$$
For this, use $d\ell\wedge dm=-2\,db\wedge dm/\ell$, the inverse fractional linear map and $q\,dn=n(27n-1)\,ds/2$ proved below. For the positive sign one likewise gets $du\wedge dv$ wedged with a sum of products of one-forms on the two curves. The $x$ factors are holomorphic, since (2) induces an isomorphism on smooth projective curves and the forms of (1) are holomorphic in the last variable.

In detail, over the field $\mathbb C(u,v)$ take the curve $\Gamma$ with field obtained by retaining $r,c,d$, the ordered roots and $Y_s$. The second curve $\mathcal Y$ has $Y_x^6=g(x)$. Use any component after finite extension of the constant field of the curves. The parameters $u,v$ are independent by varying $b,m$ at fixed $n$, and $n$ is free. Thus $\Gamma$ has transcendence degree one. The product gives a finite extension of the four-variable field and (2) accounts for the curve coordinate. Field exactness in either absolute or relative differentials is preserved and reflected by finite extension, using trace. Relative two-forms in this note mean the coefficients after removing $du\wedge dv$, taken modulo the differentials of $u,v$.

## Transport along the remaining direction

Define
$$
 P(p)=A p^2+B_0 p+C_0,\quad A=4,\quad B_0=36n-1,\quad C_0=-15n,
 \qquad R=2n(27n-1).
$$
Use the following derivation on the coefficient field and its extensions.
$$
 W=\frac{\ell}2\big(A(m+b)+B_0\big)\partial_1+P(m)\partial_2+R\partial_3 .
$$
Let $\widetilde W=W+P(p)\partial_p$. We have $Wb=P(b)$ and
$$
           \widetilde W\log D(p)=12p+108n-2 ,
$$
where logarithmic derivatives mean ratios. Thus $\widetilde W$ fixes $x$ by simultaneous fractional linear motion of the three roots and $p$. It fixes $u,v$ too. Comparing the double pole at $x=s$ in $\widetilde W p=P(p)$ gives $Ws=Aq$, proving the formula for $q\,dn$.

For the Lie derivative in the relative $p$ differentials use a column of coefficients in the basis $(\psi_-,\psi_0,\psi_1)$. Besides $W$ acting on the column, the derivative contributes
$$
 \mathcal A=
 \begin{pmatrix}
 \alpha&0&0\\
 0&\delta&C_0\\
 0&-A&\delta+B_0
 \end{pmatrix},\quad
 \begin{aligned}
  \alpha&=(\ell^2-6m-54n+1)/3,\\
  \delta&=B_0/2-\big(A(b+2m)+5(108n-2)\big)/6 .
 \end{aligned}
$$
This follows by logarithmic differentiation including $P'(p)$ from $dp$. In particular
$$
        18\alpha=-W\log(D(b)^2D(m)),\qquad
        \operatorname{div}_{a} W=W\log(\ell^3 R).                    \tag{4}
$$
After a finite extension the form $(D(b)^2D(m))^{1/18}\psi_-$ is constant in this direction.

Write $\mathbf S$ for the three coefficients in (1), including their multipliers. A test for integrating with fixed $u,v$ is the following system on the spatial field.
$$
 \boxed{\quad W\mathbf H+
        \big(\mathcal A+(\operatorname{div}_{a} W)\mathrm{Id}\big)\mathbf H
                =\mathbf S,\qquad \mathbf H\in\mathbb C(r,c,d)^3 .\quad}       \tag{5}
$$
Use this field for constant combinations. When coefficients also depend on the moduli, adjoin the three ordered roots and those coefficients.

Indeed write $d\ell\wedge dm\wedge dn=du\wedge dv\wedge\tau$ and let $j=\tau(W)$. Then $Wj/j=\operatorname{div}_{a}W$. On $\Gamma$ change to a basis in $x$ depending only on $u,v$, with matrix $G$ from the displayed basis to the constant one. Thus $WG=G\mathcal A$. System (5) means that $jG\mathbf H$ has derivative $jG\mathbf S$ along $W$. This is precisely coefficientwise integration on $\Gamma$.

## The 72 sheets remain connected with the moduli fixed

Write $K=\mathbb C(u,v)$ and $L=\mathbb C(\ell,m,n,\rho_0,\rho_1,\rho_\infty)$. The extension ordering the three roots over $\mathbb C(n)$ has group $S_3$. Indeed $n=t^2+2t^3,\ p=-2t-3t^2$ parametrizes the equation $D(p)=0$, with maps of degrees three and two. In particular $p$ does not belong to $\mathbb C(n)$ and has degree three there. The discriminant is $-16n(27n-1)^3$. The extension still has degree six over $\mathbb C(r,c,d)$ since $c^6+d^6=n$ is geometrically integral and $r$ is independent.

Over the field of the ordered roots with $u,v$ adjoined, $L$ is given by
$$
               \ell^2=\frac{4q(u-v)}{(v-s)(u-s)} .
$$
The map $s$ on the ordered-root curve is nonconstant by $Ws=Aq$. With $\bar K$ as constants the right side has simple poles at points over $s=u,v$ since these values are general. This proves geometric integrality over $K$. Adjoining $Y_s$ also gives a geometrically integral base. In the quadratic field, $g(s)$ has order ten at $s=u$, so is not a cube. Before the quadratic extension it has orders five and four at $s=u,v$ respectively. Neither it nor its quotient by the radicand of $\ell$ is a square there. Thus it is not a square in the quadratic field either.

The geometric monodromy on the spatial sheets over $L$, and also over $L(Y_s)$, is the full $S_{72}$ even after extending constants to $\bar K$. Before extending constants the group contains $A_{72}$, since [the original group](cyclic-prym-sheets.md) is $S_{72}$ and the ordered-root and radical base changes are solvable. More explicitly, any normal closure used to order the roots and take the sixth roots is solvable by adjoining all the conjugate radicals. The geometric subgroup is normal in the arithmetic one. We exhibit a transposition which survives on the geometric generic curve.

At $(r,c,d)=(0,1,1)$ the coefficient point is $(k,0,2)$ and the matrix and its kernel direction give
$$
  \frac{\partial(\ell,m,n)}{\partial(r,c,d)}
    =\begin{pmatrix} k&k&k\\ k&0&0\\0&6&6\end{pmatrix},
  \qquad (\partial_c-\partial_d)J=72k^2 .
$$
This is simple ramification on a smooth component of $J=0$. The image of its tangent space is the whole rank-two image, transverse to $W$ since $W\ell-Wm-k Wn/6=30805/1029$. All five marked points are distinct here and $s$ avoids them. Therefore this branch surface dominates the moduli plane. To see that a **single** transposition occurs at a general point of that surface, use the [90 simple branches on a general $n$-line](cyclic-prym-sheets.md#a-trigonal-curve-and-90-simple-finite-branches). The surface also dominates $(\ell,m)$ provided the image tangent projects with rank two there. This follows from the same matrix since $k\ne0$. Thus at a general such branch point there is just one simple ramification, transverse also to the constant-moduli curve. The ordering and sixth root are étale there. This gives the required transposition, whose conjugates by $A_{72}$ generate $S_{72}$.

In particular the ordered spatial field $L(r,c,d)$ is regular over $K$, as is the version with $Y_s$. Consequently, to prove independence for algebraic coefficients in (5), it suffices to prove it for $K$ coefficients. After finite extension of $K$ expand the unknowns and source in a basis of constants over $K$, linearly independent over $L(r,c,d)$ by regularity. The derivation kills the basis. Any further extensions used to transport forms can first be removed by trace.

## Why arbitrary mixed poles still require (5)

Suppose that the relative form $\sum_i\nu_i\wedge\phi_i$ on $\Gamma\times\mathcal Y$ is exact in its field, where $\phi_i$ are the three primitive holomorphic forms in a constant basis on $\mathcal Y$ over $\mathbb C(u,v)$, and $\nu_i$ are rational one-forms on $\Gamma$. Take smooth projective models and remove the poles of $\nu_i$ from $\Gamma$ to give $U$. We claim each $\nu_i$ is exact in the field of $\Gamma$.

Spread the curves, forms, product and proposed primitive over a smooth parameter open, allowing a generically finite cover. On a general complex fiber the class on $U\times\mathcal Y$ vanishes on a dense open. In degree two the kernel of restriction is spanned by classes of divisors, by localization, removing their singularities and intersections first in codimension two. Use the finitely many divisors from the pole locus, spreading their closures as cycles after shrinking the open and splitting components. In Künneth degree $(1,1)$ these give restrictions of classes from $H^1(\Gamma)\otimes H^1(\mathcal Y)$, since their closures are divisors on the complete product. The restriction in this degree is injective as $H^1(\Gamma)\to H^1(U)$ is injective.

Read a linear combination giving the proposed class at this fiber as a map $H^1(\mathcal Y)\to H^1(\Gamma)$ using the cup product on $\mathcal Y$. It kills $H^{1,0}(\mathcal Y)$ because all $\phi_i$ are holomorphic. It also kills the nonprimitive deck spaces by character. Use the *same complex constants* on the spread divisors, giving a flat map which respects the Hodge decomposition on every fiber. Its rank on each Hodge piece is locally constant. Indeed both ranks are lower semicontinuous and their sum is constant. It therefore kills the holomorphic part throughout a neighborhood. Its kernel also contains all connection derivatives of those holomorphic sections.

In the primitive characters these sections and their first derivatives span the whole cohomology. This follows from [the two nonsingular Kodaira–Spencer pairings](cyclic-prym.md#recovering-the-other-character) in the $b,m$ directions with $n$ fixed. Those directions span the $u,v$ directions by (2), and the change of basis has invertible matrix. In the dimension-one holomorphic space the two derivatives span the two-dimensional quotient, and on the opposite side they reach the one-dimensional quotient by transposition. Thus the map is zero on the primitive part as well. This argument works separately at every general point where the data spread, even if the coefficients chosen to represent a supported class vary from point to point.

By independence of $\phi_i$ it follows that $[\nu_i]=0$ on $U$. This holds in generic algebraic de Rham cohomology as well, by comparison and base change on the family of punctured curves, for instance using the logarithmic complex on their projective models. A vanishing class on an affine curve gives a rational primitive. One can remove an additional point if necessary. This proves the claim. Applying it in the constant basis above gives a solution of (5) after a finite extension, then over the displayed field by normalized trace, since the coefficients and derivation descend. The argument allows poles on the diagonal or on any other curve of the product.

## A full rank obstruction to (5)

Use $m=n=0$. This is a test of a rational differential equation by specialization, and does not require a smooth Prym at the specialization. For $z^6=-1$ consider the rational branch
$$
 h_0=-\frac{x_0^2+kz}{k(zx_0+1)},\qquad
 r=x_0 h_0,\quad d=x_0 h_0^2,\quad c=z d .
$$
Indeed after imposing $c=z d$ and changing coordinates to $h_0=d/r,\ x_0=r^2/d$, the equation $m=0$ off the axes reduces to $x_0^2+kz+k(zx_0+1)h_0=0$. Along this branch
$$
 \ell=\frac{x_0^2(x_0^2+kz)^3
        ((1-k)zx_0^2-k(z+1)x_0+k(z^2-1))}
         {k^3(zx_0+1)^4}=\frac{A_0}{B_1}.
$$
We use a simple zero of the last quadratic, away from the other factors. There $r,d$ are nonzero and the three coordinates $\ell,m,n$ are étale. In fact $n=0$ solves simply for $c$, $m=0$ solves simply for $h_0$, and $\ell$ has nonzero derivative in $x_0$. The same criterion holds at the simple roots of $A_0^2+B_1^2$.

### Keeping arbitrary functions of the moduli

Suppose a relation in (5) with coefficients in $K$ exists over the ordered spatial field. At the generic point of each of our rational branches, keep $\ell$ fixed and set
$$
             n=t^2,\qquad m=tM,\qquad
 \rho_0=2t+O(t^2),\quad \rho_1=-2t+O(t^2),\quad
 \rho_\infty=1/4+O(t^2) .
$$
The three expansions follow by simple root lifting, dividing $D(tX)$ by $t^2$ for the first two. They are allowed in this order on each branch by the degree-six splitting field above. Lift $r,c,d$ from their displayed values to $\mathbb C(x_0,M)[[t]]$ by the invertible Jacobian at the generic point. This defines a field embedding into Laurent series since $\ell,tM,t^2$ are algebraically independent. Now
$$
        s\sim 1/(16t),\qquad u\sim\ell^2/(16t(1+\ell^2)),\qquad
        v=(2-M)/4+O(t) .
$$
Thus one may instead expand in $\tau=1/u$ with coefficient field $\mathbb C(x_0,v)$, by invertible formal coordinate change. Since $W\tau=Wv=0$, $W$ preserves this valuation and acts on its residue field by
$$
          -\frac{\ell(1+\ell^2)}2\,\partial_\ell
$$
at fixed $v$. Indeed $\ell$ stays fixed in the lift and $x_0$ in the coefficient field is separably algebraic over $\mathbb C(\ell)$. The formula follows by reducing $W\ell$.

Scale the relation by a power of $\tau$ so that all label coefficients are integral and some is a unit. Their reductions give the **same** nonzero tuple over $\mathbb C(v)$ on every tested branch. The sources are regular in this valuation. If a component of the unknown column has a pole, take the leading vector at its most negative order. It solves the homogeneous reduced system. At a simple zero of $\ell$ on the branch, the constant matrix $\mathcal A+(\operatorname{div}_a W)\mathrm{Id}$ has eigenvalues $-19/6,-7/3,-10/3$. For a nonzero rational homogeneous solution, taking its leading vector at order $e\in\mathbb Z$ would require an eigenvalue $e/2$. This is impossible. Thus the whole unknown is integral and reduces to a rational solution on the branch. This step avoids substituting directly into possible poles along a codimension-two set.

### Residues at the two nonzero stationary values

On the branch $W=-\ell(1+\ell^2)\partial_\ell/2$. Use the three scalar rows in the order minus, positive constant coefficient, positive linear coefficient plus four times the constant coefficient. This diagonalizes the matrix on the branch. Write $S_*$ for the corresponding right side. The integrating factors are $\ell^{a/3}/(1+\ell^2)^j$ with $(a,j)$ in the following order. Each of
$$
              \frac{-2\ell^{a/3-1}S_*\,d\ell}{(1+\ell^2)^{j+1}}
$$
must be exact after taking a cube root of $\ell$. At $\ell=\pm i$ this extension is unramified. With primes denoting $\partial_\ell$ along the branch, the necessary zero residues, up to nonzero factors, are
$$
 \begin{array}{c|l}
 (19,2)& 9\ell^2 S_*''+69\ell S_*'+91S_*\\
 (14,1)& 3\ell S_*'+8S_*\\
 (20,2)& 9\ell^2 S_*''+75\ell S_*'+112S_* .
 \end{array}
$$
The middle test only sees the four labels $(2,3)$ because $n=0$. After those coefficients vanish the last test uses the 37 remaining positive labels, with a common minus sign.

For an exact rank test use $z=160,309,469,540$ modulo 1009. Each gives twenty points from $A_0^2+B_1^2$, with the open conditions just used. Work modulo its **cube** to retain two derivatives and then reduce the final values modulo the polynomial itself, taking the twenty coefficients as rows. For the first row of the label table the specialized $S$ simplifies to $-5B-\ell\partial_1 B$. All other derivatives $\partial_j(h/J)$ are taken by the inverse Jacobian **before** restricting. The [replay](cyclic_prym_leaves.py) gives the following cumulative ranks.
$$
 \begin{array}{c|rrr}
 z&26&4&37\\\hline
 160&11&1&12\\
 309&19&2&22\\
 469&24&3&32\\
 540&26&4&37
 \end{array}
$$
The four sixth roots of $-1$ lift simultaneously as distinct roots to characteristic zero by simplicity. All polynomial degrees and required inversions are checked at the prime. The nonzero minors thus give full rank in characteristic zero over $\mathbb C$ and hence over the residue field $\mathbb C(v)$ used above. This rules out (5) for any nonzero combination, proving the claimed independence. A primitive of (1) must have a part differentiating in at least one of $u,v$. The result makes no assertion about the same restriction on other representatives obtained using derivatives in those two directions.

## An equation allowing both moduli to move

For the 26 negative labels one can give a precise three-variable problem retaining unrestricted spatial poles. In this section use $b,m,n$ as coordinates and extend their partials to $K_{\rm sp}=\mathbb C(r,c,d)$. Since $d\ell\wedge dm=-2\,db\wedge dm/\ell$, use $S$ from (1) and $\phi=dp/y_-$ with no $\ell$ factor. Set
$$
 a_b=5/6,\qquad a_m=2/3,\qquad Z=m-b,\qquad
 T_0=W+(28b+32m+864n-19)/6 .
$$
Define the following three second-order operators.
$$
\begin{aligned}
 P_{bm}&=Z\partial_b\partial_m-a_b\partial_m+a_m\partial_b,\\
 P_i&=D(i)\partial_i^2+
  \left((a_i+1/6)D'(i)-\frac{a_j D(i)}{j-i}\right)\partial_i
   +\frac{a_i D(j)}{j-i}\partial_j
   +a_i\left(\frac5{12}D''(i)-4a_j(j-i)\right),
       \qquad \{i,j\}=\{b,m\}.
\end{aligned}
$$
Use formal adjoints for $db\wedge dm\wedge dn$, so for instance $(h\partial_i)^*F=-\partial_i(hF)$. The following **suffices** for the protected certificate, with $S$ from any nonzero constant combination in this sign.
$$
 \boxed{\quad S=T_0 H+P_{bm}^* U+P_b^* V+P_m^* Z_1,\qquad
              H,U,V,Z_1\in K_{\rm sp} .\quad}                       \tag{6}
$$
In particular the simplest new term has no remaining discriminant denominators. Returning just in the last equality to derivatives in $\ell,m,n$ gives
$$
 P_{bm}^* U=Z U_{bm}-U_m/6+U_b/3
          =-\partial_1^2 U-(\ell/2)\partial_1\partial_2 U-\partial_2 U/6 .
$$
The operators $T_0$ and $U\mapsto P_{bm}^*(ZU)$ commute, so the latter acts on the quotient by $T_0$. One can try to produce the nonzero obstruction in that quotient by applying this operator.

More precisely, equation (6) is equivalent to an absolute primitive for the specified representative of (1) whose **relative one-forms have zero residues**. Write a three-form using the three pairs of base differentials wedged with relative one-forms, plus a multiple of all three base differentials. The requirement is that each of the three one-forms be of the second kind on the generic proper curve. There is no such condition on the four-variable certificate problem itself.

Here is the proof. At fixed $p$, differentiation in the coefficient field induces the Gauss–Manin connection on second-kind classes. This also follows by local Laurent integration of their polar parts. Changes of lift add an exact differential. Directly,
$$
 \begin{aligned}
  P_{bm}\phi&=0,\qquad
  P_i\phi=d_p\!\left(-\frac{a_i D(p)}{(p-i)y_-}\right),\\
  (W-c_0)\phi&=-d_p\!\left(P(p)/y_-\right),\qquad
  c_0=(5-20b-16m-216n)/6 .
 \end{aligned}                                                       \tag{7}
$$
The negative adjoint of $W-c_0$ is $T_0$. Thus (6) gives a primitive by integration by parts. The relative one-forms needed are combinations of $\phi$ and its first derivatives, all of the second kind.

Conversely, after projecting to the character of $\phi$, the three classes $\phi,\partial_b\phi,\partial_m\phi$ form a basis in degree one by the same Kodaira–Spencer pairings. For a primitive as specified, pass to the relative curve cohomology. In signed omitted-coordinate order this gives $S[\phi]=\sum_i\partial_i [Q_i\phi]$ for operators $Q_i$ of order at most one, where $i$ ranges over $b,m,n$. Hence $S-\sum_i\partial_i Q_i$ annihilates $[\phi]$. Every such annihilator is a left combination of (7). Indeed first eliminate $\partial_n$ using the last operator and $Wn=R\ne0$. Then eliminate all terms of order at least two by the three second-order operators using their displayed leading terms, differentiating as necessary. This leaves an operator of order at most one in $b,m$ and the stated independence forces it to be zero. Finally take formal adjoints and evaluate on $1$. The terms $(\partial_i Q_i)^*1$ vanish, giving (6). This proves the characterization without assuming that a general primitive has zero relative residues.

## A genus-three pair chart at the fixed coefficient

Here is a second way to use the coefficient field in (1). The trace of each $B=h/J$ down to it vanishes by [the weight bound](cyclic-prym-sheets.md#degree-and-trace), since the weights of $h$ in both signs are at most 15. Thus every $S$ has zero trace too, by commutation with derivatives. Taking the difference of the same test on two distinct sheets of $\ell,m,n$ is equivalent for absolute exactness by the [two-sheet argument](cyclic-prym-sheets.md#the-two-sheet-test). The curve extension for the two characters is the same.

Keep $k=5/7$ fixed. The threefold of ordered pairs is birational to a fibration in **hyperelliptic curves of genus three** over the constant Fermat surface $X^6+1=Y^6+t^6$. Use
$$
       (r,c,d)=(r,Xd,d),\qquad (r',c',d')=(a r,Yd,td),\qquad h=d/r.
$$
Put $P=1-at+(X-Yt)h$. Equality of $\ell$ gives $r=-hP/(1-a^3)$. Then the difference of the $m$ values divided by $r^6$ is $(1-a^3)G/P^2$ with
$$
 G=(1+a^3)P^2-kh(X-a^3Yt)P+k(1-a^3)\big(X-a^2Yt+(1-at^3)h\big).
$$
As a quadratic in $h$ it has discriminant of degree eight in $a$, squarefree already at $(X,Y,t)=(2,1,-2)$. This gives the genus and geometric integrality of the generic curve by ramification of the double cover. The formulas are mutually inverse on their open sets. The quadratic gives a three-dimensional family of distinct pairs since $a$ is free, and $h,P$ are nonzero generically by irreducibility. The full pair space off the diagonal has a unique component over the generic coefficient point by $S_{72}$ monodromy. Finiteness of the coefficient map ensures the image has dimension three there. This is a chart for varying the two sheets with the same moduli. One still has to integrate their difference **with** the moduli allowed to move.

## Replay

From the repository root use Python 3.10 or later with NumPy, SymPy and PyYAML.
~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in traces dual sheets leaves; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~
The geometric arguments require mathematical review. Prepared with OpenAI Codex assistance. No protected primitive or Lean proof is supplied.
