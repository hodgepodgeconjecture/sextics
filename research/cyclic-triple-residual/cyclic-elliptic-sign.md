# Exact lifts from three marks on two fibers

**Results for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) the three-mark construction gives at least **3,456 isolated smooth elliptic normal sextics** in characteristic zero. They come from 192 different projected images on one plane at five, followed by 18 symmetry translates. In particular the proposed distribution $1,1,0$ gives 32 such images on the plane and 576 curves after translation. A [direct Newton calculation](cyclic_elliptic_sign_audit.py) independently checks a representative of that distribution through modulus $5^{10}$ of the original polynomial.

The result also bounds the dimension of a family of elliptic normal sextics through any lift in the following chart by **one**. Take the [paired plane](cyclic-elliptic-drop.md#1-the-rank-three-equation), a smooth elliptic source at five, three distinct common zeros $\Delta$ of $u,q$ with $v$ a unit there, and the residual degree-three map $x=u/q$ unramified over $0,1,-1,\infty$. Suppose all three marks are over finite values. The dimension bound allows ramified coefficient lifts. There is no two-form from two motions on the fixed member here. In particular these exact curves alone give no protected certificate.

The [main replay](cyclic_elliptic_sign.py) checks the equations, census and algebraic rank conditions used below. The deformation, lifting and counting arguments are written proofs, pending review.

## 1. The two-fiber problem

Use the [trigonal equation](cyclic-elliptic-trigonal.md#1-a-quartic-with-prescribed-values). Lowercase $q$ denotes a section in this calculation. The pole parameter of the instance stays one. Write $j$ for the doubled value, $i$ for the singleton and $o=-i-j$ for the omitted value among $0,1,-1$. Write $I$ for the fiber at infinity. The three marks are noncollinear since two of them determine the line $x=j$. In particular $\mathcal L=\mathcal O(I+\Delta)$ differs from both $\mathcal O(2\Delta)$ and $\mathcal O(2I)$.

The estimates in the linked calculation are pointwise in the three slopes, including when two coincide. When zero is omitted, all the marked slopes are signs, so each uses the sign estimate. Thus a lift requires on reduction
$$
 \begin{aligned}
 r&=x^3-x,\qquad (u,q,v,A,B,C)=(x,1,U/r,\gamma,W/r,0),\\
 2W&=U^2-x^4U+r x^3-2\gamma x^5 r .
 \end{aligned}                                                        \tag{1}
$$
Here $U,W$ have pole bound $4I$, and the entries in the frame are represented as meromorphic functions. In the degree-three embedding write
$$
 F=z^3+H z^2+D z+E,\qquad U=C_2(z^2+Hz+D)+P(z+H)+Q,                \tag{2}
$$
where $F=0$ is the elliptic cubic, not the ambient polynomial. On the omitted fiber $C_2,P,Q$ all vanish. At the singleton $z_i$ we have $C_2(i)\ne0$, $P(i)=C_2(i)z_i$, $Q(i)=C_2(i)z_i^2$. At the doubled fiber there must be a common root of $U(j,z),F(j,z)$, the point omitted from that fiber. The image is birational because $U/r$ has a pole at just one point of the singleton fiber and the pencil has prime degree.

### Distinct roots at infinity

For this first equation we can change $x$ to $-x$, taking $U,W$ unchanged. Take $j=1$. Use the normalization of [the distinct roots](cyclic-elliptic-trigonal.md#2-distinct-roots-at-infinity), with
$$
 d=1-2\mu\ne0,\qquad M=(1+\mu^2-\mu)/d,\quad N=-2M,\quad K=\mu+M .
$$
Here $\mu$ is the value of $U/x^4$ taken twice at infinity. All three cannot agree by the singleton condition. Write
$$
 C_2=x^2+h x+c,\quad h=k+1,\quad c=-ok,\qquad P=p(x-o).
$$
These choices express $C_2(o)=P(o)=0$. Then $C_2(i)=(i-o)k\ne0$ and $z_i=p/k$. For $i=0$ we have $Q=\mu x^4+M x^2-K$, and for $i=-1$ omit the constant term. In both cases $p^2=-kK$. If $p=0$, the formula for $E$ below would give a reducible cubic, so $K\ne0$.

Set $H=(A_1 x+B_1)/p$. The remaining constraints at infinity give
$$
 \begin{aligned}
 D&=d(x^2-hx+h^2-c)+N-2A_1,\quad E=dp(-x+2h+o),\\
 0&=h(N+d(h^2-2c)-2A_1)+2(-oA_1+B_1).
 \end{aligned}
$$
Together with $k F(i,p/k)/p=0$, this is a linear system of determinant two in $A_1,B_1$. Substitute its solution, then take the resultant in $Z$ of $F(1,pZ)/p$ and $U(1,pZ)$. Both polynomials involve $p$ only via $p^2$. The replay gives degree seven in $k$ with leading coefficient $8K^3 d^2$ for $i=0$ and $4K^3 d^2$ for $i=-1$. Thus for fixed $\mu$ only finitely many normalized data are possible. The additional coefficient $p$ survives the first test but cannot give a second parameter.

## 2. A normal form at the double root

Here $\gamma=-1/8$ and $m^2=-3/4=3$ in characteristic five. The expansions of $U$ are $x^4/2\pm m x^3+O(x)$. They cannot all agree by the two complementary points on the singleton fiber. As in [the double-root interpolation](cyclic-elliptic-trigonal.md#3-the-three-parameters-at-a-double-root), take $m$ with the repeated sign. Translate $z$ so the exceptional branch has $z=O(1/x)$. Normalize $C_2$ to be monic linear. The omitted fiber forces $C_2=x-o,\ P=0$. Then $z_i=0$ and $Q$ vanishes at $i,o$. This fixes
$$
 Q=x^4/2+m x^3+(j/2-m)x+q_0,\qquad
 q_0=\begin{cases}0&j\ne0,\\-1/2&j=0.\end{cases}
$$
Put $T=-Q(j)/(j-o)$, so $T$ is nonzero. Let $s$ be the omitted root on the doubled fiber and write $Z=z^2+kz+T$. Comparing $U(j,s)=F(j,s)=0$ and $F(i,0)=0$, and using the infinity coefficients, gives
$$
 \begin{aligned}
 H &=a(x-j)+k-s,\\
 D &=-2m(x-j)(x+j+o)+T-sk,\qquad E=s(x-i)/2,\\
 U &=(x-o)(z^2+Hz+D)+Q .
 \end{aligned}                                                        \tag{3}
$$
Indeed $F(j,z)=(z-s)Z$ and $E(j)=-sT$. The identity $-T/(j-i)=1/2$ holds in all six cases since $Q(j)=r'(j)/2$. Smoothness forces $s\ne0$. The replay verifies that (1) gives a quartic modulo $F$, and checks the fiber identities. In particular at the marked pair the correct value is
$$
                    U(j,z)=-(j-o)\big(s(z+k)+T\big)\pmod Z.           \tag{4}
$$
The constant $Q(j)=-(j-o)T$ is essential. Both values in (4) are nonzero since $s$ differs from the two roots of $Z$ and $T\ne0$. The singleton has $U_i=(i-o)D(i)\ne0$.

### Three conditions on three parameters

Use $\beta=(U(j,z)-j^4)/2\bmod Z$ and $\beta_i=(U_i-i^4)/2$. There is a unique affine linear function $l$ with $l(j,z)=-\beta^5\bmod Z$ and $l(i,0)=-\beta_i^5$. Its $z$-coefficient is nonzero since the two marked values of $\beta$ are different. Write $L=l_x F_z-l_z F_x$. By the [local equations (7) and (8)](cyclic-elliptic-trigonal.md#4-the-constraint-at-infinity-and-the-three-finite-equations), define
$$
 \begin{aligned}
 p_0+p_1 z&=\big[r'(j)F_z(j,z)\beta^3(\gamma+\beta)
                  -2U(j,z)L(j,z)\big]\bmod Z,\\
 q_*&=r'(i)\beta_i^3(\gamma+\beta_i)-2(i-o)L(i,0).
 \end{aligned}                                                        \tag{5}
$$
All three coefficients must vanish. Here the local coordinate $h=q/v=r/U$ gives $dx/dh=U/r'$ at the marks. Only the singleton permits cancelling $F_z$ against $U_i$. The first equation uses the actual values (4) on both sheets.

The two $p$ coefficients are affine in $a$, and $q_*$ is independent of $a$. In particular $[a]p_0=2(j-o)T^2 l_z\ne0$. With $\mathcal D=([a]p_1)p_0-([a]p_0)p_1$, solve $\mathcal D=q_*=0$ for $k,s$, then recover $a$. The degrees in $k$ are 12 and 6 with leading terms nonzero constants times $s^{12}$ and $s^6$. The resultant in $k$ is nonzero for either choice of $m$ in all six distributions.

### Exact census

Reduce the resultant modulo $m^2-3$ to $R_0(s)+mR_1(s)$. Factor $R_0^2-3R_1^2$ over $\mathbb F_5$. Discard $s=0$. For a simple irreducible factor use $m=-R_0/R_1$ in its field. The replay obtains a linear gcd in $k$, checks (5) and the nonsingular Jacobian of $(\mathcal D,q_*)$ in $k,s$. It removes four points with ramified infinity. Every retained cubic has the three partials times the six quadratics spanning all 15 ternary quartics, proving geometric smoothness. The four fiber discriminants and $j+T-sk$ are nonzero.

For each repeated factor impose it together with $m^2=3,\ \mathcal D=q_*=0$ and invert $(k^2-4T)(s^2+ks+T)$. The resulting ideal is the unit ideal except at $(j,i)=(0,-1)$ with $s^2=2$. There the basis gives $k=(m+2)s$, with both signs of $m$ and both of $s$ admitted. All four points pass the same checks, including the Jacobian. Multiplicity in the norm alone does not measure the local dimension.

| Doubled $j$ | Singleton $i$ | Degree of norm | Retained from simple factors | Retained from repeated factors |
|---:|---:|---:|---:|---:|
| 1 | 0 | 268 | 64 | 0 |
| $-1$ | 0 | 268 | 48 | 0 |
| 1 | $-1$ | 300 | 60 | 0 |
| $-1$ | 1 | 300 | 56 | 0 |
| 0 | 1 | 300 | 76 | 0 |
| 0 | $-1$ | 300 | 76 | 4 |

This gives 384 parameter points over the algebraic closure. Sections 3–4 explain why the finite constraints suffice to produce actual curves in this case.


## 3. The three equations are the first nonzero lifting conditions

We show that each of the 384 points has an isolated lift. Work locally over unramified integers at five with sufficiently large finite residue field. Enlarge the field to split the four fibers as needed. Let $e=5$. Use a smooth presentation of the elliptic source, degree-six bundle and six rows, with common scale removed. This has 36 parameters. For instance present the curve by a monic cubic in a square root of the degree-six bundle, with six quadratic rows. There are nine cubic coefficients and 36 entries of the rows. Changes of the three plane coordinates account for nine parameters, including common scale on the rows. The square-root and scale choices are étale at five. The infinitesimal action is free here since the map by the first three rows is birational, so a coordinate change fixing the data is projectively trivial on the cubic, and the scalar acts with weight two. One can cut out a local slice by a unit minor. The exact divided polynomial $\Phi$ has 36 coefficients as a section of $\mathcal L^6$.

### Rank at five

At a double-root point of (3), the special-fiber solution in this slice is smooth of dimension three. Here are details addressing possible extra tangent directions.

* Adjoin the three simple marked roots of $q$ locally. At each use $h=q/v$. As in [the persistence argument](cyclic-elliptic-trigonal.md#5-attained-precision-and-actual-dimension), the values, first derivatives and cubic coefficients of $\Phi$ force the three intercepts $u/v$ at the centers and the six entries of $C$ to vanish on the special fiber, even over dual numbers. The six jets detect $C$ by $\mathcal L(-2\Delta)\ne\mathcal O$. The cubic block on intercepts has diagonal units $3x^2-1$ at the marks. The quartic coefficients fix the slopes. This recovers $x$, the marked pencil and its degree-three bundle over the dual numbers.
* At the three other zeros of $q$ use $u=1,\ h=q,\ Z_0=v$. In characteristic five the value and linear coefficient give $A(0)=0$ and $2A'(0)=Z_0(0)^2-Z_0(0)$. Since the last expression is stationary at $1/2$, it is unchanged under any first-order variation. The six jets at $I$ detect all of $A-\gamma q$ by $\mathcal L(-2I)\ne\mathcal O$, so this section vanishes even to first order.
* Consequently (1) holds on the varied pencil with $\gamma=-1/8$. The coefficient of $h^2$ at each infinity point forces $Z_0(0)=1/2$ over the dual numbers because $Z_0'(0)=\pm m$ on reduction is a unit. The next two coefficients fix $Z_0'(0)=\pm m$ and the quadratic coefficient at their original values. Equivalently the leading three coefficients of $U$ on every sheet remain fixed. The interpolation of Section 2 therefore works over the dual numbers. Its Vandermonde determinant and the normalization of the leading coefficient of $C_2$ are units. Equations (2)–(3) recover the whole tangent deformation from $s,k,a$, up to the étale choices, including the sign of $z$.
* Conversely (3) gives a three-parameter family on an open, recoverable by those same operations. This proves the tangent dimension and smoothness, hence derivative rank 33. In particular the three parameters, even when all later coefficients are allowed to vary, are local coordinates on the reduced solution space at the given point.

### Eliminating 33 equations

Take the nine jets through degree two at the three moving centers among the 36 coordinates of the equation. The surjectivity of this jet map follows from the positive degree $36-9$ of the remaining bundle. Complete them by any 27 linear coordinates on the kernel. In the derivative of the nine jets the only contribution is $-42\,\delta C$ in the local frames. The first six jets of orders zero and one already detect it. Hence those six and the 27 other coordinates have rank 33. Solve these 33 equations by the formal implicit function theorem. The remaining equations are the three quadratic coefficients.

We need divisibility as a function of the three free parameters. In the formal power series ring over the unramified integers, reduce the solved system modulo $e$. This is exactly the smooth three-parameter family just proved, since it lies in the smooth rank-33 subsystem with the same tangent space and dimension. Thus $O(e^r)$ in the following calculation means coefficientwise divisibility. Write in the finite frames
$$
               u=c+i' h+\cdots,\quad h=q,\quad v=1 .
$$
Initially $c,A(0),C=O(e)$. In the value and linear coefficient of $\Phi$ all terms outside the invertible linear block on $C$ are $O(e^3)$. In particular the quartic contributes at worst $c^3$ to the linear coefficient. Hence $C=O(e^3)$, and the three quadratic errors are $O(e^2)$. This forces the entire section to be $O(e^2)$. The cubic coefficient now gives $c=O(e^2)$, using $A(0)=O(e)$. Returning to the values and first derivatives yields $C=O(e^4)$. The quadratic errors are then $O(e^4)$ as well. For example the quadratic contribution from $-eA h(h-eB)^3$ is $O(e^3 A(0))+O(e^4)$, and $\binom62$ is divisible by five. Thus $\Phi=O(e^4)$ on the solved system.

Only this precision at infinity is needed to obtain the [global section congruence](cyclic-elliptic-trigonal.md#4-the-constraint-at-infinity-and-the-three-finite-equations)
$$
                           A=-q/168+O(e^2).                           \tag{6}
$$
Indeed $A$ has value $O(e^3)$ there. It equals a scalar times $q$ modulo $e$ globally. The quadratic coefficient at infinity gives $(2Z_0(0)-1)Z_0'(0)=O(e)$, so $Z_0(0)=1/2+O(e)$. The linear coefficient then gives $42 A'(0)=-1/4+O(e^2)$. Use the unit minor on the six jets at $I$.

At the finite centers (6) improves the intercepts to $O(e^3)$ by the cubic coefficient. Put $C_4=\overline{C/e^4}$. The solved values and linear coefficients give $C_4/q=l$, the affine linear function of Section 2. The three remaining equations divided by $e^4$ reduce to
$$
             \beta^3(\gamma+\beta)-2[h^2]C_4 .
$$
The terms outside $C_4$ come from $-e A h(h-eB)^3$ and $7\binom62 e^3 h^2 B^4$, using (6). Differentiating $l$ on the marked cubic gives precisely (5) up to units and an invertible change from two values to two remainder coefficients. All this holds as an identity in the reduced parameter ring.

At each retained point the Jacobian of these three divided errors is invertible by the census. Indeed $[a]p_0$ is a unit and elimination reduces to the two checked derivatives in $s,k$. Hensel's lemma gives a lift of the complete section equations. Over the fraction field their derivative is invertible. It is important here that the preliminary divisibility was proved in the parameter ring. Merely solving a single point modulo $5^5$ would give no such conclusion.

## 4. Opening the frame and counting images

The six rows must become independent over the fraction field. Write
$$
               A_*=\overline{(A+q/168)/e^2}.
$$
At each infinity point keep the frame $u=1,h=q$ and write $Z_0(0)=1/2+e\zeta$ and $B(0)\equiv b$. The coefficient of $h^2$ in $\Phi$ divided by $e$, then the linear coefficient through order $e^2$, give on reduction
$$
 2\bar\zeta Z_0'(0)=3b+\gamma/4,\qquad
      A_*(0)=0,\qquad 42(A_*/q)(0)=3b^2+\bar\zeta^2 .               \tag{7}
$$
For the first identity, the terms are $-3b$ from $(h-eB)^3$, $2\bar\zeta Z_0'(0)$ from $h(Z_0^2-Z_0)$ and $-\gamma/4$ from the extra $eA$ factor. In the linear term $(h-eB)^3$ contributes $3e^2 b^2$, $Z_0(0)^2-Z_0(0)$ contributes $-1/4+e^2\zeta^2$, and $A(0)=O(e^3)$. As $4m^2=-3$, the last expression in (7) becomes
$$
              3b^2+(3b+\gamma/4)^2/(4m^2)
                  =-\gamma b/2-\gamma^2/48 .
$$
It has nonzero slope in $b$.

Use $Y=z/x$ on $I$. Its three values are zero and the two roots of $Y^2+aY-2m$. The leading polynomial of $W/x^4$ gives the three values $b=w_2 Y^2+w_1Y+w_0$ of $B/u$. The replay checks
$$
                   2w_2=j+T-sk\ne0,\qquad w_1-a w_2=-s/4\ne0.
$$
Therefore the values of $b$ differ on the two nonzero roots. The restrictions of $u,C_4,B$ in this frame are independent on $I$, since $C_4/u$ there is $l_x+l_zY$ with $l_z\ne0$. The sections $q,v-u/2,A_*$ vanish on $I$. After division by $q$, their values are respectively $1$, the two slopes $\pm m$ with the repeated slope on the two nonzero roots, and a function distinguishing those two roots by (7). This proves independence of all six sections. In the divided frame the invariant-factor valuations are $0,0,0,0,2,4$. The change back to the original ambient coordinates is invertible after inverting five.

The lift is therefore an elliptic normal sextic. The local chart of smooth curves with a complete degree-six basis is a chart for embedded curves in characteristic zero. The invertible derivative proves that the lift is reduced and isolated on the fixed member. The point is algebraic over a number field by isolation in this finite-type system, so it gives a complex curve. One can make a common choice of embedding into $\mathbb C$ for the finite list. The same derivative gives local persistence under changes of ambient coefficients. These motions change the sextic.

The normalized projected image recovers its elliptic normalization and the functions $x=u/q$, $U=r v/q$. They determine the pencil, the selected points and $m$ on the repeated two sheets. The exceptional infinity branch fixes the translation of $z$, and the monic normalization of $C_2$ leaves only $z\mapsto -z$. This pairs $(s,k,a)$ with $(-s,-k,-a)$, with no fixed point since $s\ne0$. Hence the 384 parameters give 192 distinct reduced images. They distinguish the generic curves. Indeed the three reduced rows have no common base point, so the proper model maps to projective space and the support of its special image is the specialization of the generic image.

Finally, the [18 diagonal symmetries](cyclic-pencil-characters.md#the-weights) have trivial stabilizer on the paired plane. Matching the scalings within the pairs forces $3c=2a=2b$ and $3c-2a=0$ modulo six, hence all parameters zero. Each reduced image spans its plane since $U/r$ is outside the pencil field. Thus the 18 translates give at least $192\cdot18=3456$ distinct exact curves. The original numerator $u^3 x_{\rm ambient}^3$ is nonzero on each of these nondegenerate curves. This restriction alone supplies no two-form on the space of curves.


## 5. The remaining collinear case and the dimension bound

If all marks are in one fiber, use the [single-fiber proof](cyclic-elliptic-fiber.md). For one mark at each finite value with $\Delta$ noncollinear use [the earlier bound](cyclic-elliptic-trigonal.md). This leaves one mark at each finite value, now collinear, so $\mathcal L=\mathcal O(2I)=\mathcal O(2\Delta)$.

### The necessary slope condition

Work over an arbitrary valuation extension at five. Use the [three-point estimates](cyclic-elliptic-three.md#3-local-estimates-for-three-marks) without any rank assumption on the lifted parameters. They give $C=O(e^3)$, intercept $O(e^2)$ at zero, and $A_\pm=O(e^{1/2})$ at the moving sign centers, where $A_i$ denotes a marked value in the frame $v=1$. At the three other moving zeros of $q$ we have $A=O(e^3)$ by the equation with $u=1$. Evaluation at these three points and the two sign centers has rank five on the six rows of a degree-six linear system. Indeed the kernel on reduction has degree one after imposing the five zeros, and is spanned by $q$. This gives
$$
                A_0=O(e^3)+O(A_+)+O(A_-)
$$
by a unit minor, also with fractional valuations.

The constant and linear coefficients at the three marked centers now give values and first derivatives of $C$ of order at least four. The extra quadratic coefficient at zero is $O(e^4)+O(e^3 A_0)$. These seven jets detect $C$ by degree. At the signs the cubic and quadratic estimates therefore give
$$
           e^2 A_\pm^2=O(e^4)+O(e^3 A_\pm)+O(e^3 A_0).
$$
In detail the cubic gives $2c+e A_\pm=O(e^2)$ in the local frame. Substitution in the quadratic term of $u h(u(u+eA)-h^2)$ gives $-i e^2 A_\pm^2/4$ with errors of the indicated orders, including the bound on $C$. A minimum sign valuation strictly below one would make the left side of strictly lower valuation for that sign. Thus all $A_i=O(e)$ and $C=O(e^4)$. We have (1) on reduction as well as $l(i,z_i)=-\beta_i^5$. Since the points are collinear with distinct $x$ values, their $z_i$ are affine linear in $i$. The $\beta_i$ must also be affine linear in $i$, since the slopes $i$ are in the prime field.

### Contradiction on the normalized cubic

At a double root at infinity, $C_2=x+k$ and $P=n$ is constant. The equations at the singletons force $n^2=k(k^2-1)/2\ne0$. The values $n/(i+k)$ are noncollinear, as in [the double-root model](cyclic-elliptic-trigonal.md#3-the-three-parameters-at-a-double-root).

At distinct roots use the symbols of [Section 2 of the trigonal calculation](cyclic-elliptic-trigonal.md#2-distinct-roots-at-infinity), so $C_2=x^2+h x+k,\ P=p x+n,\ Q=\mu x^4+M x^2+q_0,\ G=q_0+K$. Then
$$
                 n^2=kq_0,\quad hG=2pn,\quad (1+k)G=p^2+n^2 .
$$
Here $k\ne0$ and $G\ne0$, since $G=0$ forces $P=E=0$. If $n\ne0$ then $z_0=n/k,\ z_\pm=G/(n\pm p)$. Collinearity gives $n^2-p^2=kG$, hence $p^2/G=1/2$. Now $p\ne0$ and the four scalar equations [(4) in the earlier note](cyclic-elliptic-trigonal.md#2-distinct-roots-at-infinity) apply. Their derivation needs only the indicated nonvanishing denominators. They give $(3u_0-1)k=(2u_0-1)(u_0-1)$ for $u_0=p^2/G$, impossible at $1/2$.

If $n=0$ then $q_0=h=0$ and $p^2=(1+k)K\ne0$. The infinity constraint forces the constant coefficient of $H$ to vanish. Write $H=ax$ and $D=d x^2+D_0$ where $D_0=-dk+N-2ap$. By $U_i=C_2(i)F_z(i,z_i)$,
$$
          U_0=kD_0,\qquad U_+=U_-=3K+2ap+(1+k)(D_0+d).
$$
It follows that $2(\beta_+-\beta_0)=U_+-U_0-1=K\ne0$, contradicting the required affine dependence. This rules out the collinear case without a residue-field restriction.

For the dimension assertion, apply the [horizontal closure argument](cyclic-elliptic-compatibility.md#5-passing-back-to-actual-curves). At a collinear reduction the three values and first derivatives of $C$ have rank five. Append its quadratic coefficient at zero to reach rank six because seven zeros counting multiplicity exceed the degree. These jet equations have zero linear intercept block at the special solution. Together with the three cubic coefficients they therefore still force the intercepts and $C$ to vanish locally on the special fiber. Thus the three simple centers and their slopes persist, including if collinearity itself changes. At noncollinear reductions the same statement uses the six jets alone. Distinctness, unramifiedness, the paired-plane chart and unit values hold on the required open. One can take the valuation at each generic special-fiber divisor of the normalized horizontal closure. After removing the common presentation dimensions, its reduced image data have dimension at most one in every case above. The dimension formula gives the same upper bound on the generic component.

## 6. Independent check of one exact curve

The [second replay](cyclic_elliptic_sign_audit.py) uses the instance polynomial directly. Take $j=1,\ i=0$. Use the unramified degree-eight extension at five defined by
$$
             t^8+t^7+t^6-t^5+2t^3-t+1=0.
$$
In ascending powers of $t$, start with
$$
 \begin{aligned}
  s&=t,\qquad k=(3,0,4,3,3,4,4,1),\\
  a&=(0,0,3,3,1,1,1,3),\qquad m=(1,2,1,2,3,1,0,3).
 \end{aligned}
$$
Keep the indicated integral lift of $m$ fixed in the cubic (3). Use the following basis of numerators over $r$:
$$
    r,\ xr,\ zr,\ x(x+1)(z-s),\ zx(x+1)(z-s),\
             (x^2-1)(z^2+H(0)z+D(0)).
$$
The last three separate the three selected points after clearing $r$. They vanish at the complementary points on the chosen lift of the cubic.

With the 36 row entries and $s,k,a$ as variables, substitute the actual ambient coordinates into $7F_*$, clear $r^6$ and reduce by the monic cubic. There are 72 coefficients, of which 36 suffice locally. The code selects 33 independent pivots modulo five and three more from differences of the residual. All 72 coefficients are checked to vanish modulo $5^{10}=9,765,625$. The chosen 36 coefficient functionals have rank 36 modulo five on products of six basis elements, so they detect sections throughout this residue neighborhood by a unit minor.

For the selected square system after division by five, central differences with step $5^3$ give the derivative modulo $5^5$, since the error is divisible by $5^6$. The 36 elementary divisors have valuations zero 33 times and four three times. Fix the three unselected variables. The inverse derivative loses at most four digits. From an error of order $n\ge9$ in the divided polynomial, the Newton correction has order at least $n-4$ and the next error has order at least $2(n-4)>n$. The derivative and divided frame remain unchanged modulo $5^5$. The frame valuations $0,0,0,0,2,4$ therefore prove independence at the limit. This check of an individual exact lift does not use the general obstruction equations or the census.

All fixed-width integer calculations in the audit use residues of size below $5^{10}$. The largest dot products before modular reduction have length at most 96 at full precision, including the twelve shifted products of eight entries. The field multiplication table has coefficients at most 21 in absolute value. Larger elimination matrices use only residues modulo five.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_sign.py"
python "$d/cyclic_elliptic_sign_audit.py"
~~~

The dimension assertion leaves ramified fibers of the pencil, repeated marks, other planes and singular source reductions open. Isolation on this member prevents using these curves directly for the required two-motion pairing.
