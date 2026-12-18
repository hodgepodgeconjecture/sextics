# Ramified motion at the two twist divisors

**Construction and selection rule for review.** At the protected coefficients use the elliptic curve
$$
        b^6=a^2(1+4a),\qquad y=b^3/a,\qquad y^3-y=4b^3 .
$$
It supplies one base change for **both** $a=0$ and $1+4a=0$. It is isomorphic over the algebraic numbers to the elliptic curve of the [moment](cyclic-prym-wave-moment.md). At all three points over these divisors we can do the following.

* Construct 31 moving levels with closed weights and the full prescribed output in the completion along the divisor, regular on the complete curves over a neighborhood of a general point there.
* For **any** prescribed order, use 33 levels over the function field of the elliptic curve with $z$ adjoined. Match the whole polynomial output exactly, with closedness to the specified order simultaneously along both divisors. The last two levels can be fixed once and for all by translations on the elliptic curve. For the target below the full physical moment including trace down the base change is **exactly $1/9$** in the usual units.

The construction addresses a global problem with the [37 critical levels](cyclic-prym-wave-nodal.md). Those levels cannot give a nonzero compact target over the field, even allowing all seven third-order adjoints, arbitrary pole orders there and singular residue forms. At the second twist divisor the fractional exponent forces a particular tangency condition that fails at all 37. This also settles the proposed field test (13) in that note for nonzero target combinations. The new construction avoids this obstruction. It still lacks **closedness over the field**. In particular the rational inputs can change with the required order.

[Exact replay](cyclic_prym_wave_ramified.py). Prepared with OpenAI Codex assistance.

## Boundary matrices

Use the notation of [the critical level calculation](cyclic-prym-wave-nodal.md#selecting-the-poles). Thus $P=4I^3-J^2$, $\gamma=27z^2$, $D=z^2-4-4ak^2$, $k=5/7$,
$$
   Q=\theta^6/\gamma=a^4(1+4a)^5D^3/\gamma,\qquad W^6=QP.
$$
Write $\lambda=4-d^2$. Use the [level-independent lift](cyclic-prym-wave-series.md#the-lift-independent-of-the-level), writing $b_0$ for its auxiliary polynomial $b$. In particular $f_i=(p_i,q_i)$ for $i=z,a$ consists of 15 and 10 coefficients in degrees at most four and three. Write $V=(A,B)$ for the 10 and 21 output coefficients in degrees at most three and five. The lift solves a square system of order 180 and in particular gives
$$
                 f_a=C_0 f_z+D_0 V .
$$
Use $E$ for the inclusion of the 25 slots into 31 by appending six zeros to the first group. Write
$$
              T_\lambda(f_z,V)=(2\lambda C-2B,\ 3(4-\lambda)(A+\lambda b_0)).
$$
Here $C,b_0$ come from the lift. The tangencies are
$$
               T_\lambda(f_z,V)=E(\lambda_z f_z+\lambda_a f_a).         \tag{1}
$$
At $a_*\in\{-1/4,0\}$ put
$$
     H=-C_0^{-1}D_0,\qquad
     L_\lambda V=T_\lambda(HV,V),\qquad M_d=L_{4-d^2}^{-1} E .
$$
The replay gives the following determinants at $z=8$ modulo $1009$. Use increasing total degree and then increasing $u$ exponent within each group.

| $a_*$ | lift | $C_0$ | $L_{4-3^2}$ | $L_{4-4^2}$ | all columns of $M_3$ then first six of $M_4$ |
|---|---:|---:|---:|---:|---:|
| $-1/4$ | 196 | 838 | 808 | 129 | 521 |
| $0$ | 322 | 179 | 912 | 607 | 156 |

The nonvanishings hold in characteristic zero at the center and over the boundary function fields. The smooth quadric, slope and base point checks in the replay give smooth complete curves for general constant initial $d$ by the [pencil argument](cyclic-prym-wave-transport.md#all-six-slopes-at-once). These checks concern $I,J$ independently of $Q$. Use the complete intersections $r^2=I,J=dr^3$ and plane equations $F=J^2-d^2 I^3$ throughout.

## What the fractional exponent requires

Work first with a smooth general fiber of a level over an algebraic extension of $\mathbb C(z,a)$, and a two-form regular on the complete curves over a base open. Project to the inverse deck character on all $\ell$ sheets, $\ell^6=Q\lambda,\ W=\ell r$. Trace down any extra covers first. As in the [reconstruction argument](cyclic-prym-wave-reconstruct.md#what-compact-weights-would-require), multiplying by $\ell$ leaves a form defined on the curve over the level field with $d$ adjoined. We can use the split six-sheet algebra even if it has several components. The resulting tangent field in the four coordinates is $v=\lambda(p+rq/d)$, where the form before multiplication was
$$
          \sigma=\ell^{-1}\iota_v\Omega,\qquad
          \Omega=\frac{dx\wedge dz\wedge da}{2r J_u-3dr^2 I_u}.
$$
Normalize by removing a base multiple of $dz\wedge da/\ell$. It is closed and gives zero moment since the elliptic point depends only on $z,a$ and their algebraic extensions. The normalized slots then satisfy the lift and (1). If the form is closed they also satisfy
$$
 \begin{aligned}
 0&=\operatorname{div}p-p(\log Q)/6-4s+2C/3-5B/(3\lambda),\\
 0&=\operatorname{div}q-q(\log Q)/6-h+6b_0+(10/\lambda-1)A .             \tag{2}
 \end{aligned}
$$
Here $s,h$ are slots and $\operatorname{div}$ is in $u,x,z,a$. The reconstruction up to these identities uses no invertibility of the level tangency matrix.

Take a place above $t=a-a_*=0$ with ramification index $e$ in the level field and finite limiting $\lambda_0\ne0,4$. Adjoining $d$ here costs no further ramification. Put $m=\operatorname{ord}_t Q$ so $m=5,4$ respectively. If
$$
                         em/6\notin\mathbb Z ,
$$
a nonzero normalized closed field requires
$$
              \det(L_{\lambda_0}-\lambda_{0,z} E H)=0 .                \tag{3}
$$
In particular (3) is a nontrivial first-order algebraic condition. To see it use Puiseux series with coefficients algebraic over $\mathbb C(z)$, and let $j$ be the least $t$ order among all normalized slots, including $V$. The coefficient of order $j-1$ in (2) is $(j-m/6)(f_a)_j$. Thus $(f_a)_j=0$. The lift gives $(f_z)_j=H V_j$. Necessarily $V_j\ne0$. Also $(f_a)$ has order at least $j+1/e$ and $\lambda_a$ has order at least $1/e-1$. For ramified levels we need a stronger estimate. The coefficients in (2) apart from $\partial_a f_a-(m/6t) f_a$ have order at least $j$, since $\partial_z$ preserves orders. Thus every coefficient of $f_a$ below order $j+1$ vanishes, using the same nonresonance. This removes $\lambda_a f_a$ at order $j$ in (1), proving (3).

### Application to all 37 critical levels

At $a=-1/4,z=8$ the replay verifies the same critical algebra conditions as in the [nodal construction](cyclic-prym-wave-nodal.md#selecting-the-poles). In particular the degree 49 resultant is squarefree, with the twelve transverse common zeros removed to get the étale algebra of degree 37. The 37 values are distinct and avoid $0,4$. The levels are unramified at the generic point of this divisor.

A two-form regular on the complete normalization still has the polynomial description above, now with
$$
                   (Jp_i+I^2 q_i)(o)=0,\qquad i=z,a                     \tag{4}
$$
at the node $o$. Indeed contract on the normalization using the pullback of the dualizing volume. On each branch with relative parameter $s'$ this volume is a unit times $ds'/s'\wedge dz\wedge da$. All components of the vector vanish at the section there, including those on $u,x,r$ since these are regular functions there. They therefore descend across the node, as the two values agree. This can be checked after étale splitting of the branches. At all other points the same degree and normalization argument applies, and the polynomial identities hold on the dense smooth part. Removing the base term preserves (4).

In (3) delete the constant row of the first group and append the first row of (4), using $f_z=HV_j$ for the leading coefficient. In the power basis of the critical algebra the resulting $1147$ by $1147$ matrix has determinant **256** modulo $1009$ at the stated point. The derivative used here is $\lambda_{0,z}=J(3JI_z-2IJ_z)/I^4$ at the critical point. Invertibility over the product after splitting follows by base change. This precludes a nonzero normalized closed field at every level. The remaining horizontal terms all have zero moment.

### Why arbitrary adjoints and poles give the same obstruction

Suppose a nonzero constant combination of the [26 compact targets](cyclic-prym-wave-targets.md) were obtained in the [full wave test](cyclic-prym-wave.md#the-moving-term) using just the above positions in the physical $u$ variable, allowing infinity as well. This includes a divergence solution with arbitrary pole orders there and at the branch points. Indeed after taking the relative derivative quotient, residues off those positions vanish, the branch points have trivial character and arbitrary second-kind terms are accounted for by the full adjoint space. Base poles are unrestricted.

Here is the compactness step in detail. Work on a sufficiently small smooth affine open in $x,z,a$ with the smooth **proper** $u$-curves, passing to a finite étale base change for the scales, positions and all coefficients. Each closed two-form in the moving formula is regular there. By the [relative localization calculation](cyclic-prym-wave-descent.md#from-the-moving-formula-to-compact-cohomology), their Gysin sum after character and elliptic-kernel projection equals the projected restriction of the compact class, up to common nonzero normalization. Equality in the field connection quotient suffices after shrinking. The adjoint identities give ordinary connection coboundaries, with only finitely many algebraic coefficients needed. The proper degree-four group in this character is exactly degree three on the base with coefficients in relative degree one.

On this open the projection away from the elliptic summand is a morphism of mixed Hodge structures, using the proper elliptic map and subtracting pullback of its trace divided by the degree. The deck projection is taken over the cyclotomic field, or one can take the primitive pair first and then the desired character. The projected compact class has weight four and type $(3,1)$ and remains nonzero in the field quotient. Apply strictness to the **projected** sum of Gysin maps from degree two twisted by $(-1)$. As in the [compact input argument](cyclic-prym-wave-descent.md), this gives the same image from holomorphic two-forms on smooth compactifications of the sections. Indeed bottom weight comes from compactifications, and after taking this weight one need only take the indicated Hodge component. Trace down and take parity, which preserves the target class. The elliptic projector is compatible with this descent since changing the reference roots just composes the elliptic map with an automorphism. Thus a point on this support has nonzero compact output in the proper quotient. By the [moment theorem for each such point](cyclic-prym-wave-moment.md#two-coefficient-extractions) some holomorphic two-form on that point must give a nonzero second moment after full trace. Infinity gives zero. On the 37 levels proper trace to the normalization and the preceding calculation give zero as well.

In particular the logarithmic construction over the completion cannot descend to the field with the same allowed positions, even if the numerator and pole orders are changed. The argument uses the compact image and the field quotient. It does not conclude vanishing of arbitrary logarithmic moving terms in that quotient.

## The elliptic change of parameter

The smooth plane cubic $y^3-y=4b^3$ has three points with $b=0$, where $y=0,1,-1$. There $b$ is a parameter. Use $a=(y^2-1)/4$ of ramification indices $6,3,3$ respectively. The identities
$$
 a_b=\frac{3a(1+4a)}{b(1+6a)},\qquad
 \widehat\theta=\frac{\theta}{a_b},\qquad
 \widehat Q=\frac{Q}{a_b^6}
         =\frac{(1+6a)^6D^3}{3^6\gamma}                                 \tag{5}
$$
give units $\widehat Q,\widehat\theta$ over the generic points there. In particular one can choose $\widehat\theta=(1+6a)\sqrt D/3$. On the elliptic curve of the moment use
$$
             U=\frac{3b}{y},\quad V_E=\frac{\sqrt{-27}}y,\quad
       V_E^2=4U^3-27,\quad
       \frac{dU}{V_E}=\frac{3}{\sqrt{-27}}\frac{db}{1+6a}.
$$
These rational maps with rational inverse over the indicated extension give an isomorphism of smooth complete curves. The differential never vanishes.

Use $\widehat W=W/a_b$ and $\widehat\ell=\ell/a_b$ in the changed coordinates, and $f_a=a_b f_b$ for the components of a vector. The four-volume divided by $W$ is unchanged when using $db$ and $\widehat W$. This also holds for the residue volume divided by $\ell$. Thus in (2) simply use $b,\widehat Q$ in place of $a,Q$ with the transformed vectors. In particular the derivative of the Jacobian cancels. The target is unchanged. One has
$$
                  \frac{dx\wedge dz\wedge da}{Z^2\theta}
                = \frac{dx\wedge dz\wedge db}{Z^2\widehat\theta},
                             \qquad Z^3=z .                            \tag{6}
$$

### Transport through the boundary

Prescribe $f_b$ freely at each level. Compute $f_z$ from
$$
            f_z=H V+C_0^{-1}a_b f_b
$$
using the matrices now evaluated at the varying $a$. In (1) use $\lambda_b f_b$ instead of $\lambda_a f_a$. Take initial $\lambda$ constant in $z$ on each of the three divisors. Since $a_b=\lambda_z=0$ there, the initial tangencies give exactly
$$
                         V=M_d f_b\,\lambda_b .                       \tag{7}
$$
Near these data the tangencies determine $V$ by an invertible matrix and are affine in $\lambda_b$ at fixed $\lambda,\lambda_z,f_b$. The lift is linear, so the remaining fields are obtained without differentiating $f_b$.

Use 31 levels, initially $\lambda_i=4-d_i^2$ with distinct positive integer $d_i$ lifting 25 copies of $3$ and six of $4$ modulo $1009$. Avoid the finitely many bad members at both centers in characteristic zero. Use the 25 basis vectors then the first six for initial $f_{b,i}$. By the last column of the table the exact equation
$$
                           \sum_i V_i=V_*                              \tag{8}
$$
can be solved for the 31 derivatives $\lambda_{i,b}$ at and near all three initial divisors. We can take any target regular there, in particular
$$
                      V_*=(-3zu^3,-9zmu^3),\qquad
                        m=kx+ak^2(z^2-4)/D .
$$
Here $m$ denotes the original coefficient of the cubic. All 26 pairs from the [velocity table](cyclic-prym-wave-targets.md#the-26-right-sides) are regular at the generic points in question.

Write the solved derivatives as $G_i$ and introduce $\xi_i=\lambda_{i,z}$. By (2) the remaining evolution is
$$
        \partial_b\lambda_i=G_i,\qquad
        \partial_b\xi_i=\partial_z G_i,\qquad
        \partial_b f_{b,i}=-\partial_z f_{z,i}-K_i .                     \tag{9}
$$
The $K_i$ are the terms in the two transformed residuals after removing the two base derivatives of components. Use coefficients of degrees at most four and three respectively. These suffice by the [degree calculation](cyclic-prym-wave-reconstruct.md#algebraic-matching-and-closedness), which uses the slope conditions and tangencies. After substitution the right sides are regular rational functions of the state, $z,b,y$ and first $z$ derivatives. The identity for $\xi_i$ propagates. The same [Cauchy argument](cyclic-prym-wave-transport.md#evolution-and-closure) gives power series over $\mathbb Q(z)$ for the displayed target, convergent near the centers. Each series solves both the algebraic conditions and closedness. The two-forms are regular on the complete curves over these neighborhoods by the residue formula and the units in (5). The levels give genuine moving positions in $u$ over $x$, since the smooth geometrically integral complete intersections are birational to their plane curves of degree twelve and hence admit no constant $u$ component. For the displayed output some levels must also move in $b$ by (7).

### Exact rational matching and simultaneous jets

On the cubic in (5) denote by $P_b$ its image in the elliptic curve, including the choice of $y$. For a constant point $T$ put
$$
                      \lambda_T=27/U(P_b+T)^3 .
$$
This is the level of that elliptic point since $4-V_E^2/U^3=27/U^3$. At any of the three initial points the value of $\lambda_T$ ranges over a dense open as $T$ varies, with $\partial_b\lambda_T\ne0$ for general $T$. This follows from translation invariance of the regular differential, and separability of the level function. Choose two general algebraic translations, once. Their initial levels avoid each other, the other levels and all bad members simultaneously. By the table and (7) the two together, now varying their $f_b$ inputs, give rank 31 at all three centers. Indeed the indicated minor multiplied by the corresponding velocities is nonzero on a dense open for each center. Intersect the three opens in the irreducible product of two elliptic curves. Use zero weight on this pair at first.

Fix $n\ge0$. Interpolate the first 31 solutions for $\lambda_i,f_{b,i}$ on the cubic over the field of rational functions in $z$, agreeing modulo $b^{n+3}$ at all three points. This is just the Chinese remainder theorem on the affine cubic with its three distinct maximal ideals, using that $b$ is a local parameter there. Recompute the derivatives of the levels, the tangencies and all other slots. The errors are divisible by $b^{n+2}$ at each point. Apply the inverse minor for the last two levels to the defect of (8), keeping their other $f_b$ entries zero. This repairs (8) over the field, changing the added slots only by multiples of $b^{n+2}$. The remaining residuals in (2) in the transformed coordinates therefore vanish modulo $b^{n+1}$ everywhere specified.

For the physical output use the [twelve-root identity](cyclic-prym-wave-reconstruct.md#full-trace-of-the-constructed-weights). It holds independently of (2), and (8) fixes the coefficient of $u^3$ in the total $A$ to $-3z$. Sum over all twelve roots on every level. Average over the six sheets, every embedding of the base extension, and parity, transporting the data first and evaluating with common $Z,\theta$. The sign choice of $d$ does not affect the answer. The contribution on each copy of the whole construction is the same by (6), so the result is
$$
              \boxed{\quad \frac{dx\wedge dz\wedge da}{9 Z^2\theta}.\quad}       \tag{10}
$$
All three places have been included, so conjugation preserves the claimed order of closedness on the ramified base. The equalities apply to rational differentials. They alone give no compact holomorphic form.

## Replay and further construction

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_ramified.py
~~~

Use Python 3.10 or later, python-flint 0.9, NumPy and SymPy. This checks the finite rank witnesses, the geometric open conditions used at the centers and the critical algebra at $-1/4$. The proofs using them, including the Hodge and differential arguments, are for review.

One can now try to prescribe the moving levels by the group law itself. The map from the twist cover to the moment curve has a fixed invariant differential and the translates have the same derivative in that frame. The next question is whether the variation of the **complete curves** along those translations has a fixed part capable of supplying a two-form, or whether motion also in $z$ is needed. This addresses algebraicity of the weights, which cannot be inferred by increasing the truncation order.
