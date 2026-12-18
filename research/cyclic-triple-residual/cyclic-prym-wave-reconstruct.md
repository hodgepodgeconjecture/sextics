# Recovering the weights of two moving levels

**Construction for review on the protected coefficients.** Use two conjugate elliptic levels. They give 24 moving positions in the [full wave problem](cyclic-prym-wave.md#the-moving-term). We can now do two things.

* We construct weights on the actual cover **algebraically**, regular on the complete curves over the generic spatial point. They match all 31 polynomial coefficients of a chosen target, allowing three explicit regular corrections. In particular the second elliptic moment can be exactly $1/9$ in the usual units **after summing the positions, the sixth-root choices and parity**. This identity is over the function field. The weights still have to be closed to use the divergence construction.
* On a nonempty open condition on the jets of the two levels, there is a finite test with **no weight functions to guess**. With the levels algebraic over $\mathbb C(z,a)$, a successful test would automatically supply algebraic closed weights. The matrices need derivatives of the levels only through order four. The rank test for success is over the function field, so a success at a single point would not suffice.

For the explicit pair below, eight independent combinations of the 26 compact targets allow matching through order two with closedness through order one. They still allow the full nonzero moment. Advancing by one order leaves **none**. This illustrates the importance of the compatibility test. There is no assertion about all algebraic choices of levels. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open. [Replay](cyclic_prym_wave_reconstruct.py). Prepared with OpenAI Codex assistance.

This extends the [earlier recovery test](cyclic-prym-wave-recovery.md#recovery-for-a-sum) by allowing all plane gradients. This matters for detecting compact input, where the output is specified only modulo these gradients. We also give a consistency test at one further order, the full trace with its normalization and the comparison with arbitrary compact weights on the levels.

## Algebraic matching and closedness

Use the [rational lift](cyclic-prym-wave-series.md#the-lift-independent-of-the-level) with its notation and degree bounds. Recall
$$
 P=4I^3-J^2,\qquad Q=\theta^6/(27z^2),\qquad W^6=QP,\qquad
 \mathcal T(U)=UP-6P\operatorname{div}U+P\,U\log Q .
$$
The variables are $u,x,z,a$, with $z,a$ the spatial parameters and $I,J$ as in the [plane calculation](cyclic-prym-wave-plane.md#plane-calculation). Use a level $\lambda=4-d^2$ with $d\lambda\ne0$ in the sense of the product of the two functions. Take $p,q,s,b,C,h,A,B$ as in (1) of the lift. Impose that system together with its tangencies (2),
$$
      p(\lambda)=2\lambda C-2B,\qquad
      q(\lambda)=3(4-\lambda)(A+\lambda b).                           \tag{1}
$$
These are $180+31$ linear equations on 236 entries. The 25 coefficients
$$
                 f=((p_z)_{\le4},(q_z)_{\le3})
$$
are free coordinates on the open where the remaining square matrix is invertible. Subscripts on vectors denote components and the degree bounds are in $u,x$. Therefore the outputs $(A,B)$, of degrees at most $3,5$, are a linear function $M f$ over the field of the parameters, level and first derivatives.

The polynomial pair $(A,B)$ represents $S(A,B)=12I^2 A-2JB$. We allow three more columns $G$, with arbitrary coefficients in the spatial field. The first two are $(I_u,J_u),(I_x,J_x)$ and the last is
$$
               (4I-uI_u-xI_x,\ 6J-uJ_u-xJ_x).
$$
They are independent on our open. Their $S$ values are exactly $\mathcal T$ on $\partial_u,\partial_x,-u\partial_u-x\partial_x$. Multiplication by spatial coefficients does not change these identities. These are also the three plane gradient relations. Indeed for a variation $T=T_2R^2+T_1R+T_0$ of the cubic, take $(A,B)=(\dot I,\dot J)$. All pairs occur by taking $T_1=A/(3z),T_0=(B-3mA)/(27z^2),T_2=0$, using $m$ from the plane calculation. The remaining multiples of the $R$ derivative in weight five give zero by translation of $R$. Differentiating in $u,x$ gives the first two columns. For the homogenizing variable $y$ use the homogeneous invariants of weights four and six and set $y=1$ after differentiating.

Closedness consists of the two divergence identities (3) of the lift,
$$
 \delta p=4s-\tfrac23 C+\tfrac{5}{3\lambda}B,\qquad
 \delta q=h-6b+(1-10/\lambda)A,\qquad
             \delta v=\operatorname{div}v-\tfrac16 v\log Q .
$$
Writing $(p_a,q_a)=Nf$ in the same 25 slots as $f$, these identities have the form
$$
                   \partial_z f+\partial_a(Nf)+K f=0 .               \tag{2}
$$
Here $K$ takes the remaining terms of the left minus right, including the $u,x$ divergences. No additional base derivatives enter $K$.

For clarity the top degrees five and four cancel. Write $I_2,J_6$ for the highest homogeneous parts, $J_6=27z^2(u^6+x^6)$. The $qJ$ equation in the lift forces the fifth-degree plane part of $q$ to be $h_4(u,x)/6$ with $(u,x)$ here the radial vector, up to a constant multiple of $(x^5,-u^5)$. Its divergence is $h_4$. The $pJ$ equation similarly gives the sixth-degree plane part of $p$ as
$$
         \frac{3s_5+C_5}{6}(u,x)+l(x^5,-u^5)
$$
for $l$ linear. At the six slopes $J_6=0$, $I_2$ is a unit on the projective chart $x=1$. Using the first equation $pI=2Is-bJ$ gives
$$
         s_5-C_5/3=2(l_u x^5-l_xu^5)
$$
there, since $x^5(I_2)_u-u^5(I_2)_x=2x^5 I_2/u$ there. This is an identity of binary quintics. The divergence is therefore $4s_5+C_5$, as required by $B_5=\lambda C_5$ from (1).

For two levels let $D_*$ be the target pair, for example the derivative for $Ru^3$ or any nonzero constant combination from the [26 labels](cyclic-prym-wave-targets.md#the-26-right-sides). Solve
$$
                   M_1 f_1+M_2 f_2+G c=D_*                           \tag{3}
$$
with three coefficients $c$ and impose (2) on each level. Indeed the two rational fields to sum, before adding the three corrections, are
$$
             U=\frac{\lambda(Jp+I^2q)}{F},\qquad
                         F=J^2-d^2 I^3 .
$$
The lift proves $\mathcal T(U)=S(A,B)$ exactly when (2) holds, given the algebraic equations. This yields a field solution before passage to the seven third-order adjoints. As in the [transport construction](cyclic-prym-wave-transport.md#the-fixed-targets-and-equation-8-of-the-wave-test), algebraic spatial coefficients suffice by trace. The test also allows the pair for the original scalar from that note.

## Finite recovery

Make a matrix $L_j$ over a differential field with commuting $\partial_z,\partial_a$. Take (3) and its derivatives through total order $j$, and the two systems (2) and their derivatives through total order $j-1$. The unknowns are the jets of $(f_1,f_2,c)$ through order $j$. For (3) keep the differentiated right side separate. Taylor coefficients instead of derivatives give equivalent matrices. In particular $L_2$ has size $336$ by $318$.

**Recovery rule.** If $L_2$ has full column rank, solve the linear system at order **three** in the field. Consistency is necessary and sufficient. In case of success take the order-zero entries of the solution. They satisfy (2) and (3). For constant target coefficients use all 26 right sides together and seek consistency for a nonzero combination over the **constants**.

To prove sufficiency, the entries through order two are uniquely defined over the field by $L_2$. Differentiate the equations through that order, now differentiating these actual field elements. Subtract the equations made using the proposed jets one order higher, using derivative coordinates for jets. All terms in which a derivative hits a matrix coefficient cancel. For either derivative the differences between actual derivatives of slots through order two and proposed next slots lie in the kernel of $L_2$. They are therefore zero. In particular (2) holds with actual derivatives. This also proves that an analytic solution on an open with the full rank property automatically has entries given by the algebraic linear solve.

This argument applies at any consecutive orders with the first matrix injective, also for more levels. For conjugate levels the sum of the reconstructed fields descends by uniqueness. The **rank hypothesis** can be proved at a test point. For **consistency**, all the augmented minors must vanish identically on the base. Alternatively reconstruct by a nonsingular minor of $L_2$ and substitute directly into (2) and (3).

## Full trace of the constructed weights

Use the [complete curves](cyclic-prym-wave-transport.md#all-six-slopes-at-once)
$$
 C_d\colon\quad r^2=I,\qquad J=dr^3,\qquad W=\ell r,\qquad \ell^6=Q\lambda,
 \qquad L=2rJ_u-3dr^2 I_u.
$$
Work over an open of the spatial base with smooth projective curves, the stated ranks and the indicated denominators units in the base. Take a solution to the **algebraic** equations and use the lift
$$
 \begin{aligned}
 v_i&=\lambda(p_i+r q_i/d)\qquad (i=u,x,z,a),\\
 v_r&=\lambda r s+\lambda(qI-bd^2I)/(2d),\\
 \sigma&=\ell^{-1}\iota_v\big(dx\wedge dz\wedge da/L\big).
 \end{aligned}
$$
Indeed $2r v_r=vI$ on the curve and $vF=0$ there by tangency. These identities suffice on a dense open and give both tangencies everywhere in the affine part. The [degree argument](cyclic-prym-wave-transport.md#regularity-on-the-complete-curves) gives regularity of the two-form out to infinity on the complete family over the open. Equation (2) is equivalent to closedness by (6) and (7) of that calculation, since $H\mapsto [H]\bmod F$ is injective in degree four. In fact $[H]$ restricts to $JH$ on the curve.

Use $Z^3=z$, $\gamma=27z^2$ and [the elliptic differential](cyclic-prym-wave-moment.md#the-field-and-the-moment). In these coordinates
$$
   U_E=\theta^2/(Z^2\ell^2),\qquad V_E=d\theta^3/(z\ell^3),
   \qquad \eta_e=\frac{2Z\ell}{3\theta\lambda}\,\mathrm d d.
$$
In particular $\ell$ cancels **on each sheet**. Since $F_u=JL/r$ at the roots, the sum for one level at fixed $\ell$ is
$$
 \sum u^j\eta_e\wedge\sigma=
 -\frac{Z\,dx\wedge dz\wedge da}{3\theta}
       \sum_{F=0}\frac{u^j(Ip(\lambda)+Jq(\lambda)/d^2)}{F_u}.           \tag{4}
$$
The numerator before $u^j$ has degree at most nine in $u$. Its ninth coefficient is $3\gamma [u^3]A$ by (1). Interpolation in the twelve roots of $F$ with leading coefficient $\gamma^2$ gives zero for $j=0,1$ and coefficient $-Z[u^3]A/(\theta\gamma)$ against the base volume for $j=2$.

For a sum satisfying (3) let $C_3,C_1$ be the constant coefficients of the targets coming from $Ru^3,Rux^2$. These are the only labels contributing to the homogeneous cubic of $A$ in $u,x$, giving $3z(C_3u^3+C_1ux^2)$. The corrections contribute nothing there. With levels stable as a set under the base conjugations and parity, sum all their roots and average over the six choices of $\ell$ and over parity. The result for $j=2$ is exactly
$$
                       -\frac{C_3}{9}
                          \frac{dx\wedge dz\wedge da}{Z^2\theta}.        \tag{5}
$$
Here parity sends $(u,z,W)$ to $(-u,-z,W)$, transporting the data before evaluating with the same reference scales. For the pair below we can leave $d,r,\ell$ fixed under parity. The signs of $dz$ and $L$ cancel in the contraction formula. Equivalently apply (4) also to the transported fields, using the parity of the target in (3). Taking all sheets works on the disjoint union even if some factors split. The sign in (5) uses the contraction above. The residue convention in the [calculation at the six slopes](cyclic-prym-wave-slopes.md#values-at-the-six-slopes) gives the opposite form.

This uses no base extension condition on $\sigma$ beyond the open and does **not** use (2). Thus the normalized nonzero value is achievable as an exact identity of rational differentials independently of the remaining closedness problem. Compact holomorphic input would automatically be closed.

## An exact example at the protected coefficients

Choose the conjugate pair
$$
                 d_\pm=\frac72+\frac{z^2-64}{16}\ \pm\frac{\sqrt a}2 .
$$
Test at $z=8,a=1,\sqrt a=1$ where the values are $3,4$. The replay uses Taylor coefficients over $\mathbb F_{1009}$ and inverts both 211 by 211 blocks. The rank data are

| order | rows | columns | rank of $L_j$ | rank adjoining 26 right sides |
|---|---|---|---|---|
| 0 | 31 | 53 | 31 | 31 |
| 1 | 143 | 159 | 143 | 143 |
| 2 | 336 | 318 | 318 | 336 |
| 3 | 610 | 530 | 530 | 556 |

All these ranks are maximal and lift to characteristic zero at the center and over the field. There are no divisions by the test prime. The two curves have the required good reduction as well. The replay uses the following checks.

* At infinity the top quadratic of $I$ misses $u^6+x^6=0$, giving twelve simple points. The finite common points of $I,J$ are transverse by the squarefree degree-twelve resultant, as in the [complete curve argument](cyclic-prym-wave-transport.md#all-six-slopes-at-once). Also $J_u$ is a unit there. Thus the plane curve $F=0$ has ordinary cusps there and the curve in $r,u,x$ is smooth above them.
* The resultant of $F,F_u$ in $u$ is the cube of that common resultant times a coprime squarefree polynomial of degree 60. Each cusp contributes three by using $J$ as local coordinate at fixed $x$ and transversality. A further singularity would contribute at least two, since $F$ has order at least two there and $F_u$ vanishes. The resultant counts intersection lengths because the leading coefficients are units. This proves smoothness elsewhere. These checks apply in characteristic zero by the same open conditions or smoothness of the projective complete intersections.
* The two polynomials $F$ are separable in $u$, coprime to $P$ and coprime to their own $x$ derivatives. They share no root over the generic $x$ since $I,J$ have none there. Thus all 24 positions move with $x$.

By the first row of the table **every** target in (3) has a rational solve over $\mathbb Q(z,\sqrt a)$, and we can take the conjugation and parity averages. In particular taking $C_3=-1$ gives (5) with coefficient $1/9$.

At order two there is an eight-dimensional target space at the center. Its projection to $(C_1,C_3)$ is onto by the replay. Indeed the kernel of the augmented matrix projects injectively to the 26 coefficients, and its image under the two further rows has rank two. This lifts because the augmented matrix has full row rank and a unit minor gives a basis reducing to a basis. We may still take $C_3=-1$, even with $C_1=0$. The replay also takes a kernel vector with nonzero $C_3$, substitutes the resulting jets into the literal four-variable operator by the quotient rule through order one, and checks the moment numerator through order two.

These two-jets can coexist with **identical** algebraic matching (3). Transport them to the four points on the double cover with $z=\pm8,\sqrt a=\pm1$, permuting levels for conjugation. All targets have the requisite parity. Interpolate the jets there by polynomials, then repair (3) by applying a rational right inverse to the defect. For example $L_0^{\mathsf t}(L_0 L_0^{\mathsf t})^{-1}$ is regular at all four points by full row rank over the reals. The repair vanishes through order two. Average over both symmetries. The resulting rational weights have (5) exactly and closedness through order one at the center.

At order three the extra 26 columns are independent modulo $L_3$. No nonzero constant combination can work in the field for this pair. This conclusion also holds over algebraic extensions and allows potential poles at the center, since the unit minor already proves independence over the generic field. It does not restrict solutions of (8) using other moving contributions.

## What compact weights would require

Here is a stronger reason to use the rank test when looking for a pair. Suppose the level sets are stable under base conjugations and parity, have the smooth complete curves and unit conditions above, and satisfy the 211 by 211 invertibility hypothesis. If a **compact holomorphic** weight on them or any finite cover gives a nonzero second moment after full trace, (2) and (3) must be solvable for a nonzero constant combination. In fact the 26 targets must all work separately, using the [compact image argument](cyclic-prym-wave-slopes.md#sufficiency-and-necessity). This assertion concerns support on these levels. It uses neither injectivity of $L_2$ nor an assumption that the original weight is given by a polynomial field.

First trace to the level curves, including all sheets, using the proper trace of forms on smooth models. A component carrying no weight can be assigned zero. Project to the inverse deck character and take parity invariants. Only these terms enter. Over a spatial open we now have forms as above for some tangent field $v$, since contraction with the indicated volume is an isomorphism at the generic point. Multiplication by $\ell$ removes the sheet dependence. The field is regular at finite points since the volume is a residue generator there. At infinity its components in $1/x,z,a$ have pole orders at most four, hence those in $x,u,r$ have orders at most six. Indeed $u/x,r/x$ are regular in the local chart with parameter $1/x$. Thus the entries are normal polynomials of the indicated degrees. This follows also by reducing polynomials on the affine curve first, then testing their leading part at the twelve points at infinity. The two signs separate the coefficients with and without $r$, each of degree at most five in $u/x$.

We can arrange $[ru^5]v_x=0$. Subtract a spatial multiple of $dz\wedge da/\ell$, since its field has $v_x=L$ with $[ru^5]L=12\gamma$. This leaves closedness and (4) unchanged. It also has zero plane symbol after sheet projection, as explained below. Now the [comparison with the lift](cyclic-prym-wave-series.md#comparing-to-the-complete-intersections) applies and gives all equations for a single level, including (2).

To compare plane symbols use the [resolved surface and weighted line test](cyclic-prym-wave-slopes.md#two-ways-to-read-a-class). We give the details because regularity only over a base open would not by itself force constant coefficients.

1. For a general value of $d$, each curve at fixed $\ell$ on the surface over a spatial point is the fiber of $e$ at $(U_E,V_E)$, up to proper transform. Indeed the two elliptic coordinates determine $r=W/\ell$ and give both defining equations. No exceptional curve is a component of a general fiber. All six divisors have the same class in $H^1(\Omega^1)$ since point classes on the elliptic curve agree there. Thus the term just subtracted gives zero in the plane symbol on summing with coefficients proportional to $\ell^{-1}$.
2. For normalized $v$, the projected plane symbol of $\sigma$ is **minus** the symbol of the variation represented by $(A,B)$. Use $V=\lambda(Jp+I^2q)$. We have $VF=0\bmod F$, $VP=F S(A,B)\bmod P$ by the lift identities, and $V=Jv$ in the four components on $F=0$. The residue of $\iota_{V/F}(du\wedge dx\wedge dz\wedge da/W)$ there is $-\sigma$ by $F_u=JL/r$. Apply [the line residue proof](cyclic-prym-wave-slopes.md#values-on-the-lines) with $F$ in place of its denominator. For general $d$ on a general weighted line all intersections are finite and simple off the branch. Indeed the line misses the cusps and the level function on it is nonconstant by the simple discriminant roots. At its general direction at infinity the denominator has degree twelve and the plane and spatial numerator bounds are twelve and ten. Thus in coordinates $1/u,x/u,z,a$ all components of $V/F$ vanish at least to first order and there is no residue at infinity. The branch residues are precisely those of $S(A,B)$, giving the stated symbol by cylinder injectivity.
3. Both comparisons specialize to the open of smooth levels in use. For detail, deform $d$ by adding a small constant and keep the free $f$ fixed in the 211 by 211 solve. Closedness is unnecessary in the symbol calculation. The maps of the smooth complete curves to the resolved surface vary regularly. At a finite cusp the coordinates $I,J$ are $r^2,dr^3$ and the last blowup has ratio $J^2/I^3=d^2$. At a slope the [local coordinates](cyclic-prym-wave-slopes.md#resolution-and-euler-characteristic) have $t/s^3=\pm d/2$. In each case these sections miss all crossings for $d(4-d^2)\ne0$ and the sixth root divided by the local exceptional factor is a unit. Thus the same charts on the normalized cover work throughout. The pushed symbols vary regularly as well. For example, take the coherent Gysin map for the graph of the family over the deformation parameter, using differentials relative to that parameter, and proper trace. These commute with restriction to a fiber by the residue sequence for the graph and relative duality. The plane symbol bundle has constant rank 28 and is pulled back from the unchanged plane family. This proves the comparisons without assuming transversality of the special intersections with the test lines.

Consequently the sum of the pairs represents the negative of the projected compact symbol. By (7) of the [compactness calculation](cyclic-prym-wave-slopes.md#compactness-and-the-single-test) it agrees modulo the three gradients with a constant combination. A nonzero moment implies a nonzero symbol, and the same fixed support with forms allowed to vary gives the whole 26-dimensional image by that note. Tracing and normalizing each such form proves the claim. In particular for the displayed pair even passing to a cover cannot turn the nonzero rational moment into one from compact holomorphic input.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_reconstruct.py
~~~

Use Python 3.10 or later with python-flint and SymPy, and the dependencies of the [target calculation](cyclic_prym_wave_targets.py). Expect the four rows of ranks and the two independent leading coefficients. The geometry and the differential field argument are for review.
