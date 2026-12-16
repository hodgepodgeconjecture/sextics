# One closed point on the genus-four curve

**Criterion for review.** At $k=5/7$ one can seek the entire correction to the [zero-residue equation](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move) on a **single closed point** of the original genus-four curve over $K=\mathbb C(r,c,d)$. The point may have arbitrary degree. Given its coordinates, a nine-column linear system computes the correction. A closed rational two-form suffices. If a certificate exists, the two-form can even be chosen holomorphic on a smooth projective model of the point field.

This uses the [absence of vertical supports](cyclic-prym-vertical.md) and the [single-support argument](cyclic-prym-single.md), including its assertion about unprojected images. No successful point or protected certificate has been found.

## The test

Use the [genus-four notation](cyclic-prym-vertical.md#from-a-vertical-divisor-to-a-two-form)
$$
\begin{aligned}
 M&=1+s+ms^2+ns^3, & \Delta&=1+s+bs^2+ns^3, & b&=m-\ell^2/4,\\
 F&=T^6+\ell sT^3+M, & z&=T^3, & y&=z+\ell s/2,\\
 C&\colon F=0, & y^2&=-\Delta,& \eta&=\frac{T\,ds}{F_T}=\frac{ds}{6Ty}.
\end{aligned}
$$
Take $C$ smooth proper. Write $J=\det\partial(\ell,m,n)/\partial(r,c,d)$ and
$$
 S=\left.\partial_\ell(c/J)\right|_{m,n},\qquad
 \Omega=db\wedge dm\wedge dn,\qquad
 \mathscr I=T_0 K+P_{bm}^*K+P_b^*K+P_m^*K
$$
with the operators of the [two-moduli equation](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move). This $S$ uses just the box label $vxT^4$. Below, the three independent partials $\partial_b,\partial_m,\partial_n$ are in $b,m,n$ order, extended to algebraic elements. On $C$ lift them with $s$ fixed.

Choose a closed point $P=(t,\tau)$ with $F(t,\tau)=0$, $t\tau\ne0$, and let $L=K(t,\tau)$. Choose $v_i\in L$ with $\sum_i\partial_i v_i=0$. Equivalently $\theta=\iota_v\Omega$ is closed, where $v=\sum_i v_i\partial_i$. Put
$$
                  \nu=\frac{\tau(z+\tau^3+\ell t)}{s-t}\,\eta .
$$
Solve for $A,B,D_1$ in $L$ and polynomials $G_3,G_1$ of degrees at most three and one over $L$ by the rational identity
$$
 v\nu=A\eta+B\partial_b\eta+D_1\partial_m\eta
       +d_C\!\left(\frac{G_3(s)+G_1(s)y}{Ty(s-t)}\right).               \tag{1}
$$
Here $v\nu$ differentiates the relative one-form with $s$ fixed, including the motion of $t,\tau$. The differential $d_C$ keeps $L$ fixed. The solution exists uniquely.

Then a protected certificate exists if and only if some such data satisfy
$$
       \boxed{\quad S-\ell\operatorname{Tr}_{L/K}
              \big(A-\partial_b B-\partial_m D_1\big)\ \in\ \mathscr I.\quad}   \tag{2}
$$
The same criterion works if $\theta$ is required to extend holomorphically. All fixed nonzero normalizations of the trace term are equivalent since $v$ can be rescaled.

## The compact correction

Use the negative character of $T\mapsto\omega T$. Before projection the relative form
$$
          \frac{F(t,T)}{(T-\tau)(s-t)}\,\frac{ds}{F_T}
$$
has one simple finite pole of residue one at $P$. Indeed the numerator divided by $T-\tau$ is a polynomial. At a ramified point over $s=t$ use $ds/F_T=-dT/F_s$ and $F(t,T)-F(s,T)$ to obtain the same assertion. At each of the three infinities $s,T$ have pole orders two and one, so the residues are all $-1/3$. Projecting to the negative character keeps degrees one and four of the numerator polynomial in $T$, giving exactly $\nu$. Its residues are constant and supported on the three translates of $P$. Thus $v\nu$ is of the second kind. In particular $t$ may be a root of $M$ or $\Delta$.

The classes $[\eta],[\partial_b\eta],[\partial_m\eta]$ are a basis of negative proper curve cohomology by [the rank-two calculation](cyclic-prym.md#recovering-the-other-character). This gives the first three coefficients of (1), leaving an exact relative differential. Take its negative-character primitive $f$. The function $fTy(s-t)$ is invariant, hence belongs to the elliptic field $L(s,y)$. It has no finite poles. To see this, the only possible finite poles of the differential are over $s=t$, $y=0$ and $T=0$. For a coefficient derivative $\delta$ at fixed $s$ use
$$
 \delta\eta/\eta=-\delta z/(3z)-\delta y/y,\qquad
 2y\,\delta y=-\delta\Delta.
$$
At $y=0$ alone the differential has pole order at most two. At $T=0$ alone the order is at most two since $\eta$ vanishes to order one and $z$ has order three. At $s=t$ alone it is at most two. If $s=t$ coincides with $y=0$ or $T=0$, its local order as a zero of $s-t$ is two or three. The differential then has pole order at most four or five, respectively. Integrating reduces each positive pole bound by one, precisely enough for the indicated denominator.

At infinity the fixed-$s$ derivative preserves regularity by using a local parameter $s^{-1/2}$ over algebraic constants. Thus $f$ is regular there and $fTy(s-t)$ has pole order at most six at the elliptic infinity. The functions $1,s,s^2,s^3,y,sy$ form a basis for this space. This proves (1), including uniqueness since no nonzero constant is negative. To form the linear system divide by $\eta$, multiply by $6\Delta M(s-t)^2$ and reduce by $y^2=-\Delta$.

Write $\mathcal Q(C)$ for the [connection quotient](cyclic-prym-vertical.md#consequence-for-the-operators). In the negative character it is canonically $H^4_{\rm dR}(C/\mathbb C)_-$, interpreting this by spreading over opens of the spatial base. Indeed the relative Leray spectral sequence with the Gauss–Manin differential has only the degree-one fiber row in this character, since fiber degrees zero and two are trivial under the action. At the generic point the base complex on this row ends in degree three, giving precisely $\mathcal Q(C)_-$.

The negative Gysin class of $\theta$ at $P$ is represented in this quotient, up to a fixed sign, by
$$
              \Omega\otimes\operatorname{Tr}_{L/K}[v\nu].               \tag{3}
$$
For details remove all translates of $P$, taking distinct closed points. Relative residue gives a short exact sequence of connections in the negative character, with proper $H^1$ as subspace, the open $H^1$ in the middle and the point residues as quotient. The final degree-sum map has trivial character. The connecting map on base cohomology is the Gysin map, up to the sign convention for connecting morphisms. Indeed the logarithmic residue sequence on a smooth spread, filtered by base differentials, induces precisely this sequence in the sole surviving fiber row, with the residue term shifted by one. A lift of the projected residues of $\theta$ is the trace of $\theta\otimes[\nu]$. Its derivative gives (3) since $d\theta=0$. This argument also covers a point whose translates coincide as closed points, by splitting into geometric points and then tracing.

Under the [Prym correspondence](cyclic-prym-dual.md#a-reciprocal-graph-equation) one can normalize $[\eta]\mapsto\ell[\phi]$, where $\phi=dp/y_-$ in the two-moduli equation. In (1) integration by parts in $b,m$ moves the derivatives off the entire $[\eta]$. Hence (3) maps to the trace term of (2) times $\Omega\otimes[\phi]$. The kernel on scalar coefficients of this class is exactly $\mathscr I$ by [the adjoint characterization](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move). A Gysin class disappears on deleting its support. Thus (2) suffices by field exactness of the nonzero label.

## Why one point must suffice

Write $\gamma=[vxT^4]$. Use the [proper weighted planes and compact identification](cyclic-prym-one-pole.md#the-compact-part-of-the-quotient). In coordinates $[w:h:T]$ of weights $1,1,3$, the morphism
$$
 [w:h:T]\longmapsto [rw^2h:h^3:T:cw^3:dw^3:wh^2]
$$
gives the proper curve $\widetilde C$ over $K$ and the degree-six map $q$ to $C$ with $[a:T:s]=[h^3:T:w^6]$. On $h=1$ the numerator times volume becomes, up to sign,
$$
   c w^{11}T^4\,dr\wedge dc\wedge dd\wedge dw\wedge dT
    =\frac{c}{6}sT^4\,dr\wedge dc\wedge dd\wedge ds\wedge dT .
$$
In the weighted plane downstairs the numerator $a^2sT^4$ comes from differentiating the simple fraction with numerator $aT$ in $\ell$. Thus the pullback to $\widetilde C$ equals, up to a nonzero constant, the pullback by $q$ of
$$
 \frac{c}{J}\,d\ell\wedge dm\wedge dn\otimes\partial_\ell[\eta]
 \equiv -S\,d\ell\wedge dm\wedge dn\otimes[\eta].
$$
The equivalence uses integration by parts in the indicated volume. Since $d\ell\wedge dm\wedge dn=-2\Omega/\ell$, its Prym image is a nonzero constant times $S\Omega\otimes[\phi]$.

Now suppose a protected certificate exists. There is a prime divisor whose **unprojected** Gysin image contains $\gamma$, from a holomorphic two-form on a resolution. By [vertical exclusion](cyclic-prym-vertical.md) it dominates the spatial base. On $wh\ne0$ the weighted curve family is the original chart itself, so the generic divisor gives a single closed point of $\widetilde C$ and a holomorphic two-form on a smooth projective model of its field. Push by $q$ and trace the form to the image point $P$ on $C$. This trace remains holomorphic on a smooth projective model by resolving and using proper pushforward. The point has $t\ne0$, and $\tau=0$ is impossible since then the projected Gysin image is zero.

The equality after restricting to $wh\ne0$ suffices even in the proper calculation. Spread over a smooth spatial open where all the point schemes and the two boundary divisors above are finite étale. The pullback of $\gamma$ and the Gysin of the point form are both of weight four and type $(3,1)$ there. Their difference is supported on the boundary. By localization and strictness for mixed Hodge structures, any such difference comes from the $(2,0)$ part of weight two on the boundary. This part vanishes. At $w=0$ the fields are rational, and at $h=0$ the field is $K(\sqrt[6]{-n})$, birational to a curve times a rational surface by taking $c/d$ and $\sqrt[6]{-n}/d$. Smooth projective models therefore have no holomorphic two-forms, and weight two on an open comes from a compactification. The difference is zero. Finally $q_*q^*$ is multiplication by six. Formula (3) now gives (2) after rescaling the form, proving necessity.

## Replay

Run with SymPy from the repository root.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_point.py
~~~

The replay checks the weighted chart, projected numerator, and the nine-column system for ordinary $t$, $M(t)=0$ and $\Delta(t)=0$, using three velocities in each case. The geometric argument needs mathematical review. Prepared with OpenAI Codex assistance.
