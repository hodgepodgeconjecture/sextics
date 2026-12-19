# Two points on one elliptic curve and a nonzero return trace

**Construction for review at $k=5/7$.** The [four directions](cyclic-prym-wave-mellin.md#the-four-directions) single out a cubic. We use a degree-twelve map on an elliptic curve to make the coefficients coincide at two moving points. This gives a family of genus-ten curves over the space of ordered pairs on a varying elliptic curve. We obtain the following results for the 67 labels of the [fixed member](cyclic-prym-fixed.md).

1. One differentiation along the **second point**, with a $55$ by $55$ linear system, converts every input to a four-form with a **holomorphic last factor** on the genus-ten curve. This includes the contribution of a mixed logarithmic derivative. The other three variables are the elliptic parameter and two point coordinates.
2. Trace back to the original variables over **all eleven companions**. In field cohomology the answer is twelve times the starting class, in the normalization below. This also gives the reverse implication for exactness.
3. On the resulting *representatives* we can even multiply by one fixed weight and sum over the three cubic roots. The 67 outputs are linearly independent rational functions over the constants. The [replay](cyclic_prym_wave_elliptic_pairs.py) checks a nonzero determinant modulo 101.

This last nonvanishing is about differential forms. Multiplication by a nonconstant weight need not preserve exactness. In particular it gives neither a lower bound for ranks in field cohomology nor a supporting divisor. The new test for the [protected certificate](../../data/cyclic-triple-residual/instance.rec) still needs a primitive, or a relation coming from a moving point with appropriate weights. The compact input in the construction is given in advance. Producing it by a Gysin map as in the [holomorphic weight test](cyclic-prym-wave-moment.md) remains open. Prepared with OpenAI Codex assistance.

## A cubic with two coefficients to match

Work over $\mathbb C$. Throughout, use function fields, or shrink to nonempty opens where the displayed functions, changes of coordinates and finite traces are regular and the maps are separable. In the original order $(u,v,T,x,y,w)$ take $v=1$ and put
$$
 t=T,\qquad e=x/y,\qquad
 \sigma=y^2,\qquad L=\frac{u^3}{T y^2},\qquad R=\frac{uw}{T y}.
$$
The six inverse choices are exactly the order-six symmetry with weights $(2,0,0,3,3,1)$. From here take $k=5/7$ and set
$$
 H=\frac{R^6}{L^2}+k(L+R),\qquad
 \varphi(L,R)=t L^2+kR+ke(L+tR^2).
$$
Then the original polynomial in this chart is
$$
 F=A+B\sigma+C\sigma^2+D\sigma^3,\qquad
 (A,B,C,D)=(1+t^6,t^4H+kt^3e,t\varphi(L,R),1+e^6).                  \tag{1}
$$
For example $w^6=t^4 R^6\sigma/L^2$ and $u^2xyw^2=t^2R^2e\sigma^2$. The cubic is irreducible over $\mathbb C(L,R,t,e)$ since the original smooth projective sextic is irreducible, the torus map is finite surjective and the cubic is generically separable.

For label $(a,b,c,x_0,y_0,g)$ of total degree six put
$$
 m=(a-g)/3,\qquad j=(2a+3x_0+3y_0+g+9)/6.
$$
These are integers for the 67 labels, with $2\le j\le4$. Use the following common normalization of the double-pole forms, writing $d^4z=dL\wedge dR\wedge de\wedge dt$.
$$
 \frac{t^{1+c+g+m}e^{x_0}R^g L^{m-1}\sigma^{j-1}}{F^2}
                 \,d^4z\wedge d\sigma .                             \tag{2}
$$
Indeed the log change has determinant of absolute value six. In ordinary coordinates the product $uTx y w$ is $teR\,y^3$, leaving the factor $1/L$ in the Jacobian. Thus the common sign and factor of six in comparing (2) with the projective convention have no bearing on the test. For $u^3x^3$ the numerator in (2) is $t^2 e^3\sigma^3$.

Use the **field residue** along the cubic, with the normal differential first. This means formal extraction of the coefficient of $dF/F$ in the transverse variable at the generic point. On forms modulo exact forms it agrees with ordinary residue on the open torus. By the [fixed-member test](cyclic-prym-fixed.md) and injectivity on field cohomology under a finite extension in characteristic zero, exactness of this residue for any one box label suffices. In the opposite direction a solution gives field exactness for all of them. We will use only operations on the function fields, with arbitrary poles allowed for primitives.

## The twelve points

At fixed $H$ write $Z=R^3/L$. The level curve has plane equation
$$
 kR^3+kZR+Z^3-HZ=0,\qquad L=(H-Z^2)/k-R .
$$
This is an elliptic curve $E_H$ with a rational point at the origin for $H(432H^3+k^4)\ne0$. For example, with $X=R/Z$ and $Y_0=1/Z$ we have
$$
             (2HY_0-kX)^2=4HkX^3+k^2X^2+4H.
$$
The cubic on the right has discriminant $-16Hk^2(432H^3+k^4)$. On the plane model there are three distinct points at infinity, each with a simple pole of $Z$ and a double pole of $L$. Thus $\varphi$ has degree twelve for $t\ne0$.

We need an unweighted cancellation for the coefficient part of (2). Let $J=\partial(H,\varphi)/\partial(L,R)$ denote the Jacobian determinant at fixed $t,e$. Then
$$
       \sum_{(L,R)} R^g L^{m-1}/J=0                                  \tag{3}
$$
over one general fiber of $(H,\varphi)$. Here and below sums count all geometric sheets. To see (3), on $E_H$ use the meromorphic differential
$$
 \frac{R^g L^{m-1}}{\varphi-\varphi_*}\,\frac{dR}{H_L}.
$$
Its residues over the specified value $\varphi_*$ are the summands. On the smooth finite torus one may also use $-dL/H_R$. At the origin of the plane model $L$ tends to $H/k$. At the two points with $R=0$, $Z^2=H$, $L$ has order three and $H_L$ has order $-3$, giving order $g+3m=a$ for the differential. At each infinity $H_L$ tends to $3k$, giving order $4-g-2m\ge0$. These checks exhaust the possible additional poles. The residue theorem proves (3).

## The moving pair

Take a second point $(U,V)$ of $E_H$. Use the base with function field
$$
       K=\mathbb C(H,L,R,U,V),\qquad H=H(L,R)=H(U,V).
$$
This is the generic product $E_H\times E_H$ over the $H$-line. Use $H,L,U$ as separating parameters. The diagonal is excluded. The equality $\varphi(L,R)=\varphi(U,V)$ determines $e=n/d$ where
$$
 n=-t(L^2-U^2)-k(R-V),\qquad d=k(L-U+t(R^2-V^2)).
$$
Put $\sigma=d^2s$. Then (1) gives a curve $\mathcal C$ over $K$ with equation
$$
\begin{aligned}
 Q(t,s)&=q_0+q_1s+q_2s^2+q_3s^3,\\
 q_0&=1+t^6,\qquad q_1=t^4Hd^2+kt^3nd,\\
 q_2&=t\big((tL^2+kR)d+kn(L+tR^2)\big)d^3,\qquad
 q_3=d^6+n^6.                                                       \tag{4}
\end{aligned}
$$
The compactification in $\mathbb P^1\times\mathbb P^1$ is smooth, geometrically integral of genus ten. Indeed the discriminant of the binary cubic has 24 simple finite zeros, disjoint from $q_3=0$. This suffices by the simple-branch criterion, including at infinity since the discriminant has degree 24. In detail, there is no whole vertical fiber as the four coefficients cannot vanish simultaneously. At a simple discriminant zero there is just a double root with $Q_t\ne0$, by the tangent equation of the discriminant, or by factoring off the simple root. A smooth divisor of bidegree $(6,3)$ cannot have disjoint components since any nontrivial splitting has positive intersection. Adjunction gives the genus and holomorphic basis
$$
        t^i s^j\,dt/Q_s,\qquad 0\le i\le4,\quad 0\le j\le1.
$$
For the discriminant check take $(H,L,R,U,V)=(3,12,4,5,6)$ modulo 101. The leading coefficient is 84 and the gcd with the derivative is one. Also $n,d$ are relatively prime. The two partial derivatives $H_R,H_V$ on the respective copies are units there. Thus the point lifts in characteristic zero by Hensel's lemma. The nonzero tests hold generically on the geometrically integral base.

Projection to the first point gives degree eleven over the original cubic field. Here are details to check connectedness and the count. Before imposing (1), the generic $\varphi$-fiber over the first point has eleven further points and they all satisfy $d\ne0$. Indeed, for an off-diagonal pair on the product over $H$, having $d=n=0$ would require
$$
          (L-U)^2(L+U)=k(R-V)^2(R+V)
$$
if $t$ is nonzero and the differences are nonzero. This proper condition follows by eliminating $t$, and is proper since with the second point fixed the two sides have pole orders six and three at infinity. The cases of zero differences also give proper loci. With $n=d=0$ at most finitely many $t$ are possible for each distinct pair. Thus even with $e$ free these loci have dimension at most three. The first point with $e,t$ free has dimension four. Away from $d=0$ the incidence is birational to the product base with $t$ free. After imposing (1), the cubic stays irreducible over this extension of degree eleven, since adjoining a root would require degree divisible by three. The other projection has the same description. In particular the substitutions are two **field** maps, written $p_1^*,p_2^*$ on forms.

Let $\omega$ be the residue class of (2). The Euler sum (3) gives
$$
 \operatorname{Tr}_{p_1}(p_1^*-p_2^*)\omega=12\,\omega.               \tag{5}
$$
Indeed in coordinates $H,\varphi,e,t$ the coefficient being summed is exactly $R^g L^{m-1}/J$ times common factors. The whole cubic and its transverse residual calculation are common. The eleven first terms give eleven copies of the input. The sum over the other eleven points gives its negative. This argument uses ordinary trace. To lift through the original order-six quotient and descend, use normalized trace on that separate extension.

## One differentiation

Write $X_1=H_R(L,R)$, $X_2=H_V(U,V)$ and $J_1=dJ(L,R)$, $J_2=dJ(U,V)$ with $e=n/d$ **after** the partials defining $J$. Thus $J_i$ are polynomials in $t$ of degree at most two. The difference of the two ambient pullbacks of (2) has numerator
$$
 N=\frac{t^{1+c+g+m} n^{x_0} d^{2j-2-x_0} s^{j-1}}{X_1X_2}
       \left(R^g L^{m-1}J_2-V^g U^{m-1}J_1\right)                  \tag{6}
$$
over $Q^2$, with volume $dH\wedge dL\wedge dU\wedge dt\wedge ds$. For example at fixed $H,L,t$,
$$
                \partial_U e=-J_2/(X_2d^2).
$$
This accounts for the moving second point. The factor from $d\sigma$ in the wedge is $d^2$. The same calculation with the points exchanged gives the second term with the sign in (6). The enumerated labels have $2j-2-x_0\ge0$ and the degree in $t$ is at most $10-b$ by the degree sum. In particular $N$ is in the 55-dimensional space of bidegrees at most $(10,4)$.

In this space use the following columns in order. Use increasing $j'$ then increasing $i$ within each block, with $h=t^i s^{j'}$. In the first four blocks the table gives the residual numerator over $Q$ obtained by integration by parts from the indicated column over $Q^2$.

| Column | Bounds on $(i,j')$ | Remainder |
|---|---|---|
| $hQ_t$ | $(5,1)$ | $h_t$ |
| $h(6Q-tQ_t)$ | $(5,1)$ | $(5-i)h$ |
| $hQ_s$ | $(4,2)$ | $h_s$ |
| $h(3Q-sQ_s)$ | $(4,2)$ | $(2-j')h$ |
| $Q Q_{ts}-Q_t Q_s$ | one column | $0$ |

The last identity is $\partial_t(Q_s/Q)$. Include columns $0$ through $38$ and $49$ through $54$, starting at zero. Append ten more columns
$$
                 hQ_U,\qquad i\le4,\quad j'\le1.
$$
Here $H,L,t,s$ are fixed, with $V_U=-H_U/H_V$ on the second point. All 55 columns form an invertible matrix $M$ at the generic base point. This follows from the replay already at the first lifted point above. The mixed derivative matters. The first four blocks have 54 columns with at least ten independent relations obtained from the two Euler equations for $Q$ times the ten $h$ of bidegree at most $(4,1)$. Thus they have rank at most 44.

Solve $M z=N$. Let $W$ be the polynomial with the last ten coefficients of $z$ in the $h$ basis. Let $B_0$ be the combination of the table remainders with the first 45 coefficients. Put
$$
              G=B_0+\partial_U W,\qquad
              \eta=dH\wedge dL\wedge dU\wedge G(t,s)\frac{dt}{Q_s}.  \tag{7}
$$
Only one solve and its first derivative are needed, with $z_U=M^{-1}(N_U-M_Uz)$. In taking residues, the order of the ambient variables above puts the normal differential from the last variable first with positive sign. Then
$$
             [\eta]=(p_1^*-p_2^*)\omega,\qquad
             \operatorname{Tr}_{p_1}[\eta]=12\,\omega.                 \tag{8}
$$
In fact the last ten columns use
$$
             W Q_U/Q^2=W_U/Q-\partial_U(W/Q).
$$
All five variables are included in the ambient divergence and taking the field residue preserves exactness. The algebraic parameters give commuting lifts of the indicated partials. Equation (5) now proves (8). This calculation also works with higher poles away from the cubic in a subsequent field primitive.

In particular exactness of (7) is equivalent to the certificate test for each of the 67 inputs. The representative (7) has no poles along the generic complete curve. It can have poles over the base. In these coordinates there is no assertion that an arbitrary relative holomorphic differential extends to an absolute holomorphic differential or that a coefficient computed before $\partial_U W$ is invariant under changes of representative.

## A single weighted moment after the return

Now take **actual differential forms**. For each of the eleven other points at fixed $(L,R,t,e)$ use its own $d,J_2$ and (7). Write $G=g_0(t)+g_1(t)s$. Then
$$
 \operatorname{Tr}_{p_1}\eta
   =\frac{T_0+T_1\sigma}{F_\sigma}\,d^4z,\qquad
 T_j=\sum_{(U,V)\ne(L,R)}\frac{X_1 X_2}{J_2}
                           \,\frac{g_j(t)}{d^{2j}} .                  \tag{9}
$$
Indeed $Q_s=d^2 F_\sigma$ and the base Jacobian is the same one used in (6). The unweighted sum over the three roots of (1) is zero. With weight $\sigma$ it is
$$
                  \boxed{\quad \frac{T_1}{1+e^6}\,d^4z .\quad}         \tag{10}
$$
This uses the three Lagrange interpolation identities $\sum \sigma^i/F_\sigma=0,0,1/D$ for $i=0,1,2$. In particular (9) includes the entire return over the companions before taking (10).

For the protected label the pair $(T_0,T_1)$ at $(12,4,2,3)$ is $(54,69)$ modulo 101. The scalar in (10) is 3. More generally **the 67 functions in (10) are independent over the constants**. Use the labels in lexicographic order. Evaluate at
$$
                 (L,R,t,e)=(12+3i,4+5i,2+7i,3+11i)
$$
for $0\le i\le82$, omitting
$$
             4,8,19,20,30,31,37,42,43,56,58,62,64,65,79,80 .
$$
The determinant is 17 modulo 101. All these evaluations are reductions of defined rational functions of the four coordinates. We explain the units in this calculation next. Nonvanishing of the rational determinant gives the independence over $\mathbb C$. This tests the prescribed representatives in (7)–(10) only. In particular one must retain the unweighted return (9) in applying (8).

### Replaying the trace without choosing eleven roots

The second equation $\varphi(U,V)=\varphi_*$ gives $U^2=aU+b$ with
$$
 a=-ke/t,\qquad b=(\varphi_*-kV-ketV^2)/t .
$$
Reduce $V^6+(k(U+V)-H)U^2$ using this rule to get $cU+d_0$. The eliminant
$$
                d_0^2+a c d_0-b c^2
$$
has degree twelve and is monic in $V$. Remove $V-R$ to get $m_0$. The replay checks squarefreeness before removal and recovers $U=-d_0/c$ modulo $m_0$. All divisions in the computation in the algebra modulo $m_0$ use checked units, including $J_2$ and $d$. In particular the linear system is inverted over the **whole** degree-eleven algebra by expanding each entry as its multiplication matrix. The code checks the solve, the cubic coefficients after substituting $s=\sigma/d^2$, smoothness of the elliptic curve and separability of the physical cubic at the test coordinates.

For differentiation, lift $U(V)$ along $H(U,V)=H$ modulo $m_0^3$ by two Newton steps. Use
$$
                   \partial_U=-\frac{H_U}{H_V}\frac{d}{dV}.
$$
This differentiates along the elliptic curve. We impose the matching value $\varphi_*$ only at evaluation. The lift is needed because differentiating lowers the order by one, and the solution derivative can use $Q_{UU}$. At the end take traces by extracting the degree-ten coefficient of $m_0'$ times the summand reduced modulo $m_0$, by interpolation. These procedures use only rational operations with the same formulas in characteristic zero. Invertibility after reduction ensures invertibility for the rational samples.

### Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_elliptic_pairs.py
~~~

Use Python 3.10 or later with python-flint 0.9. Besides the trace and smoothness tests the script checks that the ten coefficients of $W$ and the ten of $G$ each give stacked ranks $10,20,30,40,50,60,67$ at seven displayed pairs above $H=3$ modulo 101. These auxiliary checks are independent of the rank proof using (10).

## Where a moving relation can enter

In (7) one now has three base coordinates, ten holomorphic coefficients and a degree-three function $t$ on the curve. Here is one search that retains arbitrary moving contributions. Put $P=H^1_{\rm dR}(\mathcal C/K)$ and let $\nabla$ denote its connection. Write (7) as a three-form on the base with coefficients in $P$. Use points of $\mathcal C$ over finite extensions of $K$ and closed two-forms on their fields with zero total trace. Lift these as residues to a two-form $\xi$ with values in meromorphic relative curve differentials modulo relative exact forms. Seek
$$
                      \eta=\nabla\xi+\nabla\beta,\qquad
                     \beta\in\Omega^2_{K/\mathbb C}\otimes P           \tag{11}
$$
in the space of three-forms with coefficients in $P$.

This is the moving-point criterion of Section 1A.3 in the [generic fiber draft](https://github.com/hodge-computer/sextics/blob/5f01cdc660185a542a95e9b5ee025d0085555149/docs/01a-generic-fiber.md#1a3-moving-points-on-a-curve) of `benediamond` in [PR 330](https://github.com/hodge-computer/sextics/pull/330). Briefly, for the function field of a curve over $K$ the relative de Rham complex has terms only through degree one. Top field cohomology is therefore relative degree one modulo total derivatives in the three base directions. In relative degree one the quotient by $P$ is exactly the lists of residues of total trace zero, with the connection differentiating those residues. Thus a primitive above (7) yields a closed list as required in (11), and any lift of that list leaves a two-form with values in $P$ to find. Conversely (11) gives field exactness. This uses the same unrestricted field question as [wave equation (8)](cyclic-prym-wave.md#the-moving-term), including its higher adjoints and moving terms.

For a concrete source of positions, replace the second point of the pair by a third moving point on $E_H$. Equality of all three values of $\varphi$ after eliminating $e$ gives a polynomial of degree at most two in $t$, then (4) supplies three choices of $s$. Equal weights on all three roots only give a fiber of the pencil. Try weights varying across those roots and compare after summing over the companions in (9). The nonzero scalar (10) for the target does not supply such weights by itself.
