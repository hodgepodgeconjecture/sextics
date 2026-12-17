# Three differences of tritangent contacts

**Construction for review on the fixed member and an enlarged family.** Work on the genus-four curve of the order-six quotient. Two tritangents give three differences of moving points which absorb **every proper derivative** in either nontrivial character. The matrix has size nine. One difference already gives an isomorphism from the tangent space of the parameter field to the three-dimensional proper cohomology in the chosen character. This gives a scalar closedness test. Four tritangents work in the full cohomology even when the $T$ rotation is broken. The corresponding matrix has size 24.

In particular the [full wave test (8)](cyclic-prym-wave.md#the-moving-term) is equivalent, via the protected problem, to (7) below with three fixed differences and a trace from **one** additional closed point of unrestricted degree. All proper corrections can use exact weights. A tritangent alone also gives a local solution with just two weights and the original three spatial variables. Algebraicity of a local solution is open. The [72-sheet calculation](cyclic-prym-contact-sheets.md) determines what happens if the weights use exactly the coefficient space supplied by the 26 targets. We have no global solution of (7).

The argument uses [absorption by moving points](cyclic-prym-wave-wedge.md), the [single point criterion](cyclic-prym-point.md) and the principle of [propagation from one relation](cyclic-prym-cubic-locus.md). The [replay](cyclic_prym_tritangents.py) verifies the contact equations and ranks. Prepared with OpenAI Codex assistance.

## A family with and without the rotation

Use complex coefficients and set $v=1$. In the [quotient coordinates](cyclic-prym.md#finding-the-curve) use
$$
 u=rw^2,\quad x=cw^3,\quad y=dw^3,\quad s=w^6,\qquad K=\overline{\mathbb C(r,c,d)} .
$$
Then on the protected member
$$
 \begin{aligned}
 F(T,s)&=T^6+\ell sT^3+1+s+ms^2+ns^3,\\
 \ell&=k(r^3+rd+cd),\qquad m=r^6+k((r^3+r^2)cd+rd^3),\qquad n=c^6+d^6,\quad k=5/7 .
 \end{aligned}
$$
Use $x_i=\ell,m,n$ as separating coordinates on the base, $\partial_i$ their derivations and $\Omega=d\ell\wedge dm\wedge dn$. Write $J$ for the determinant of these coordinates in $r,c,d$ order.

Allow all 92 invariant coefficients of the [enlargement](cyclic-prym-cubic-locus.md) as constants. Then $F$ still has weighted degree at most six in $T,s$ of weights $1,2$. Indeed for exponents in record order $(i,j,t,a,b,q)$ the power $2i+3a+3b+q$ of $w$ is a multiple of six and at most $3(6-t)$. Keep the base coordinates $x_i$ above. Homogenize with $v$ of weight one. Work where $C=(F=0)$ is smooth in $\mathbb P(1,1,2)$ and avoids the vertex, $F(T,0)$ has simple roots and the leading weighted part at $v=0$ has three distinct roots in $s/T^2$ with nonzero coefficient of $s^3$. These conditions hold generically already at the protected point, including smoothness by the two squarefree cubics in $s$ with quadratic coefficients $m,m-\ell^2/4$.

Denote a proper class by $[N]$ for the residue with affine expression $N\,dT\wedge ds/F^2$. Use $N$ of weight at most eight. There are 25 entries. Quotient them by
$$
       U F_i-(\partial_i U) F,\qquad i=T,s,v,\qquad
                       \deg U=2+\deg i                                  \tag{1}
$$
in homogeneous notation, with the derivative in this display in the ambient coordinate. This gives $H^1_{\rm dR}(C/K)$ of dimension eight. For a verification, pull back by $s=W^2$ to the ordinary plane. The pullback has numerator $2W N$ and is invariant under $W\mapsto-W$ with the volume included. The plane curve is smooth by the open conditions. The usual double-pole description by plane residues gives the invariant part from odd numerators of degree nine, since pole orders one and two give both steps of $H^1$. The simple-pole numerators are included by multiplying by $F$. The invariant part is the cohomology of the quotient by finite trace, of genus four by adjunction. Relations (1) are projective exacts by contraction of the ambient volume and the Euler field, or by ordinary reduction on the plane. For the $s$ relation the vector coefficient in $W$ before division by $F$ is $U$ since $ds=2W\,dW$. The replay finds rank 17, which proves completeness. These statements use smooth curves in characteristic zero. The rank computation only supplies nonzero minors.

For any of the 26 negative labels, or the 41 positive ones, use the input
$$
 G_N=\frac{r^i c^a d^b}{J}\,[T^t s^{(2i+3a+3b+q+3)/6}].              \tag{2}
$$
These formulas also apply over the enlargement, with no projection when there is no $T$ rotation. The displayed exponent is an integer by the invariant character of the residue and the weighted degree is at most eight. This is the direct ambient density after including $w^8 dw$ and changing $s=w^6$, with a common constant omitted. At the protected point retain just the sector $t=1\bmod 3$ for the negative labels or $t=0\bmod 3$ for the positive labels. The volume contributes one more power of the character. Either sector has dimension three in (1). Write $V$ for the chosen space, and project all classes to it.

## A polynomial for three moving points

Let a quadratic $P(T)$ pass through three points on $C$, meaning that their $s$ values are $P(t_j)$ at distinct finite $T=t_j$. Write
$$
                       F(T,P(T))=b(T)e(T)
$$
with $b$ cubic of simple roots $t_j$. The letter $e$ denotes a polynomial of degree at most three here. We may have $e=b$. Choose constants $\epsilon_j$ summing to zero, and take the unique linear polynomial $L$ of degree at most one with
$$
                         L(t_j)=\epsilon_j b'(t_j).
$$
This is just interpolation, since the top quadratic coefficient is the sum of the weights. On $C$ use
$$
 \nu=\frac{L}{b}\,\frac{F(T,s)-F(T,P)}{s-P}\frac{dT}{F_s}
                  =-\frac{L e}{s-P}\frac{dT}{F_s}.
$$
Its only poles are simple with residues $\epsilon_j$ at the contacts with the indicated weights, omitting zeros. The first expression works at any unramified contact. If $F_s=0$ there then $F_T\ne0$, $b'e=F_T$ there and $dT/F_s=-ds/F_T$ gives the same residue by the second expression. The two expressions cover all remaining finite points. At infinity $dT/F_s$ has order two and the multiplier in the first expression has pole order at most two.

Define the proper $V$-valued one-form $\Theta=\pi\nabla[\nu]$ where $\pi$ is the chosen projection. Derivatives have zero residues and $\nabla\Theta=0$. Here is a formula which uses all three root velocities. For each $i$ set
$$
 \begin{aligned}
 v_i&=-\frac{\partial_i b}{b'}\bmod b,\qquad \deg v_i\le2,&
 D_i&=\partial_i+v_i\partial_T,\qquad K_i=D_i b/b,\\
 \Pi_i&=D_i P+2[T^2]v_i\cdot T(s-P),&
 \Theta_i&=\pi\left[
    L\,\frac{e(D_i F+\Pi_i F_s-K_i F)-(D_i e)F}{s-P}\right].
 \end{aligned}                                                        \tag{3}
$$
All divisions in the last expression are exact polynomial divisions. Indeed substitute $s=P$ and use the derivative of $be$. The numerator after division has weight at most eight. For the degree bound put $a_i=[T^2]v_i$. The highest part of $v_i\partial_T+\Pi_i\partial_s$ acts as $a_i T$ times the weighted Euler field. The linear coefficient of $K_i$ is $3a_i$, and the degree-four part of $D_i e$ is $3a_i T$ times the cubic part of $e$. This cancels the possible top term of weight eleven before division.

To check (3), $v_i$ gives the motion of each $t_j$. Differentiating the prescribed constant residues gives
$$
                         D_i L+(v_i'-K_i)L=0 .
$$
Indeed the expression vanishes at the three roots by the derivative of $D_i b=K_i b$ in $T$, and has degree at most two. Differentiate the ambient simple-pole form with multiplier $-L e/(s-P)$ along $D_i+\Pi_i\partial_s$. The logarithmic derivative of $s-P$ cancels $\partial_s\Pi_i$ in the divergence. The last identity handles the divergence $v_i'$ and the derivative of $L$. The result is exactly the double-pole representative in (3). Such a change of lift changes the connection computation only by an exact form, by Cartan's formula on the open complement, and residue commutes with the connection. Restriction of proper degree-one classes to the field is injective, so the formula also identifies the proper class.

## Fixed contacts

Take **tritangents**, thus $F(T,P)=b^2$. Equation (3) becomes
$$
 H_i=\frac{\partial_iF+v_i F_T+\Pi_i F_s-2K_i F}{s-P},
 \qquad                         \Theta_i=\pi[L b H_i].               \tag{4}
$$
Solve for $\partial_i P$ modulo $b$ by $F_s(T,P)\partial_iP=-\partial_i F(T,P)$, where the last derivative is of coefficients before evaluation. Division by $2b$ in the differentiated identity gives $\partial_i b$.

Here are the seeds over $\mathbb F_{29}$ at $(r,c,d)=(3,2,2)$, so $(\ell,m,n)=(14,8,12)$. Coefficients are in increasing order.

| $P$ | $b$ | ordered roots |
|---|---|---|
| $3,6,9$ | $9,18,9,22$ | $16,5,1$ |
| $5,7,10$ | $13,2,2,13$ | $28,27,14$ |
| $25,20,25$ | $13,2,17,25$ | $24,22,9$ |
| $27,17,11$ | $14,22,18,20$ | $24,5,2$ |

The seven-equation Jacobian in $P,b$ is invertible in each row. The other required units, including $J$ and the two cubic discriminants, are checked in the replay. Consequently the simultaneous system with ordered roots lifts to characteristic zero and to the generic spatial point by étaleness and Hensel lifting. It works on a component dominating the space of coefficients and spatial variables by the same criterion. In particular it works over the generic point of each [transverse plane](cyclic-prym-cubic-locus.md) through the protected line, since the lifts exist étale locally already above the fixed coefficient. We may use finite extensions for all the choices.

For each row take differences second minus third and first minus third, in that order. List the resulting one-forms (4) row by row as $\Theta_j$. Put $q=\dim V$. Then
$$
  (\Omega_K^1)^q\ \xrightarrow{\ \sim\ }\ V\otimes\Omega_K^2,\qquad
       (\alpha_j)\longmapsto\sum_{j=1}^q\Theta_j\wedge\alpha_j .          \tag{5}
$$
Use the first three differences in either projected sign, and all eight for the full group. The replay computes the ranks after each difference as $3,6,\ldots,3q$ modulo 29. The nonzero determinants lift as above. In both projected signs even the three columns of $\Theta_1$ form a basis of $V$. This also follows from the computation of the individual determinants in the replay.

## The closedness test

Identify a two-form $\sigma$ with its column $v$ by $\sigma=\iota_v\Omega$, and put $B_j v=\Theta_j(v)$. Since the one-forms are flat for the exterior covariant derivative,
$$
             \nabla\left(\sum_j\Theta_j\wedge\alpha_j\right)
                   =-\sum_j\Theta_j\wedge d\alpha_j .                 \tag{6}
$$
Thus in $\Omega_K^3\otimes V$ the image of the proper connection equals the contributions of the fixed differences with exact two-form weights. In particular the projections use only five distinct contacts in total.

At the protected coefficient take $G=G_N$ with $N=vxT^4$ in the negative sector. One can also take any nonzero constant linear combination of the 26 inputs. Put $K_0=\mathbb C(r,c,d)$. Allow one more point $P_*$ defined over a finite extension $L/K_0$ with $s,T$ finite and $s\ne0$. For (3) group it with two distinct sections $s=0$, $T^6=-1$, avoiding the chosen $T$. Take residues $1,-1,0$ respectively. Call the result $\Theta_*$ and use $B_*$ as above.

Then the following is **necessary and sufficient** for the protected certificate, allowing $L,P_*$ to vary.
$$
 \boxed{\quad
     \operatorname{div} v_j=0,\qquad
      G=B_1 v_1+B_2 v_2+B_3 v_3+\operatorname{Tr}_{L/K_0}(B_* v_*)
           \quad\text{in }V,\qquad j=1,2,3,* .\quad}                 \tag{7}
$$
Divergence uses the three coordinates $x_i$. The first three columns $v_j$ have entries in $K$, the last in $L$. Take ordinary trace, summing over embeddings. The first three weights may be required exact and the last holomorphic on a smooth projective model of $L$. Under these stronger requirements the test is still equivalent. With unrestricted closed weights one can eliminate $v_1$ by the ordinary inverse of $B_1$ and impose the single remaining scalar condition
$$
        \operatorname{div}\big(B_1^{-1}(G-B_2v_2-B_3v_3-
                        \operatorname{Tr}_{L/K_0}(B_*v_*))\big)=0
$$
on three divergence-free inputs.

Indeed (7) gives a field primitive. In the quotient by relative exacts take the connection derivative of the sum of $[\nu_j]\otimes\sigma_j$ with the indicated trace and project. The derivatives of the weights disappear by closedness and the result is $G\Omega$. This is the usual [relative-first calculation](cyclic-prym-point.md#the-compact-correction). One can work on the complement of all the points and their translates, and use (3) there. The finite extensions of the spatial field used for the first three terms cause no problem by normalized trace. Field exactness for this nonzero label combination suffices by the [fixed-member argument](cyclic-prym-fixed.md#labels-and-consequences).

For necessity the [single point argument](cyclic-prym-point.md#why-one-point-must-suffice) gives the proper representative up to a proper connection derivative from one closed point with a holomorphic weight, tracing from its field. The same proof works for the combination by the [unprojected support statement](cyclic-prym-single.md) and the [compact identification for all labels](cyclic-prym-one-pole.md#the-compact-part-of-the-quotient). The two fixed sections can be chosen simultaneously for all conjugates. In the single point calculation the compensating residues at infinity are invariant and disappear under projection. Here the finite compensator disappears after trace since $\operatorname{Tr}_{L/K_0}\sigma_*=0$. Indeed trace of a holomorphic form stays holomorphic on a smooth projective model by resolving the map and using proper pushforward, and the spatial base is rational. Thus the two projected lifts of the traced residues differ by a proper class. Their derivatives agree modulo proper connection derivatives. The overall sign and constant can be absorbed into the weight. Now (5) and (6) supply the three exact weights. This proves the test. Its equivalence with the wave problem is through the common certificate criterion.

## Local solutions and a universal target

At a generic ordinary complex point even just the first tritangent gives a **local holomorphic** solution for arbitrary holomorphic $G$ in either projected sector. In the formula without the last two terms put $D=B_1^{-1}B_2$ and $v_1=B_1^{-1}G-Dv_2$. The equations are
$$
         \operatorname{div}v_2=0,\qquad
         \operatorname{div}(Dv_2)=\operatorname{div}(B_1^{-1}G).
$$
By the rank six in (5), $D$ is nonscalar. Choose a constant linear coordinate with differential $\lambda$ such that $\lambda,\lambda D$ are independent at the point. Use two components of $v_2$ giving a nonzero minor and set the third to zero. The two normal derivatives are then determined in terms of the values and tangential derivatives. Zero initial data give a local solution by Cauchy–Kowalevski. For algebraic input each Taylor coefficient in the normal coordinate is algebraic over the other two, by recursion on an ordinary initial plane.

There is also a uniform construction for the full group of dimension eight. Use all eight differences, and any constant nonzero normal covector $\lambda$. The images under the $B_j$ of the tangent plane $\ker\lambda$ together span $V$. Otherwise application of a nonzero element of $V^\vee$ to (5) would have image contained in $\lambda\wedge\Omega_K^1$, contradicting surjectivity. Solve algebraically for eight tangential components of the $v_j$ in terms of $G$ and the eight normal components, with the remaining tangential components zero. Now the eight divergence equations solve for the eight normal derivatives, giving the same local conclusion. Neither recursion proves algebraicity of the resulting functions.

On the generic [enlarged plane](cyclic-prym-cubic-locus.md#from-one-moving-relation-to-the-fixed-member), or the full invariant family, take the $x_i$ derivatives at fixed coefficients. Seek **any one** nonzero invariant primitive input combination from (2), now including the 13 box labels of $T$-exponent two, equal in the full $V$ to a sum of $B_j v_j$ with algebraic divergence-free columns. Additional moving triples from (3) are allowed. Such an identity over a finite algebraic extension of the generic function field suffices. Indeed the same relative calculation gives field exactness. In the field the base degree is three and the relative degree is one, so there is no higher filtration term to check after taking the connection derivative in top base degree. The [propagation and specialization theorem](cyclic-prym-cubic-locus.md) then applies, since the input labels are independent at Fermat and hence generically. As in the [off-paired construction](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) the goal is a single useful moving relation. Here propagation uses the varying Hodge subspace of supported classes. The existence of the algebraic relation remains open.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_tritangents.py"
python3 -B "$d/cyclic_prym_point.py"
python3 -B "$d/cyclic_prym_cubic_locus.py"
~~~

The first program uses python-flint. It represents $s$ by $T^{16}$ within the indicated degree bounds, checks the contact identities and finds ranks $3,6,9$ twice and $3,6,\ldots,24$ in the full group. It uses row vectors, so the matrices of $B_j$ there are transposed. The other programs check ingredients of the earlier reductions. The geometric implications and differential equations are arguments for review.
