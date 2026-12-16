# A single irreducible moving pole suffices

**Criterion for review at $k=5/7$.** Use the [scalar residue correction](cyclic-prym-residues.md) for the negative character. One can require its polynomial $H$ to be irreducible, discard the infinity term, and require the residue to be a **holomorphic two-form on a smooth projective model**. For each $H$ this gives a linear map whose rank is either zero or 26. In the latter case the same $H$ works for all 26 negative labels, including the [quadratic multiplier $vx$](cyclic-prym-dual.md). A single nonzero value of the map is necessary and sufficient for a protected certificate, allowing the choice of $H$.

This is a way to turn a search for arbitrary rational functions into a search for one algebraic point of a curve with a suitable two-form. The final nonvanishing is still open. The criterion uses the [vertical exclusion](cyclic-prym-vertical.md), the [finite traces](cyclic-prym-traces.md) and the [projected rank theorem](cyclic-prym-single.md#the-projected-rank).

## The linear map

Let $K=\mathbb C(r,c,d)$ and retain $b,m,n,\Omega,f,\phi,\mathscr I$ from [the equation](cyclic-prym-residues.md#the-equation). Thus
$$
 Y\colon y^6=f(p)=(p-b)^5(p-m)^4D(p),\qquad
 \phi=dp/y,\qquad \Omega=db\wedge dm\wedge dn .
$$
We mean the proper smooth curve. With $\zeta$ a primitive sixth root, use the action $y\mapsto\zeta y$ and write $\chi=\zeta^{-1}$ for the eigenvalue on $\phi$. Take any monic irreducible polynomial $H\in K[p]$ coprime to $f$. Consider the finite étale $K$-algebra
$$
               K[t,y_t]/(H(t),\ y_t^6-f(t)).
$$
Take a smooth projective threefold model $\Sigma_H$ over $\mathbb C$ of these fields, using a disjoint union if necessary. Its holomorphic forms are birational invariants, with induced deck action. A two-form in the $\chi$ eigenspace has generic expression
$$
     \theta=\sum_{i=b,m,n}\frac{g_i(t)}{y_t}\,\iota_{\partial_i}\Omega ,
                          \qquad g_i(t)\in K[t]/H .
$$
Closedness gives [condition (4)](cyclic-prym-residues.md#what-a-moving-root-contributes). Set $R_i=H'g_i\bmod H$, in degrees less than $\deg H$, and use the correction with zero infinity vector. The map is
$$
 \begin{aligned}
 \mathcal T_H\colon H^{2,0}(\Sigma_H)^\chi
           &\longrightarrow K/\mathscr I,\\
          \theta&\longmapsto [\mathcal R(H,R,0)] .
 \end{aligned}                                                       \tag{1}
$$
The quotient is of complex vector spaces. The image is either zero or **exactly** the span of the 26 classes $[S]$ of the [holomorphic representative table](cyclic-prym-leaves.md#representatives-with-a-holomorphic-last-factor). In particular a nonzero value of (1) always belongs to that span. For a contributing $H$ one necessarily has
$$
       \dim H^{2,0}(\Sigma_H)^\chi\ge26,\qquad
       \dim H^{2,0}(\Sigma_H)^{\chi^{-1}}\ge41 .                     \tag{2}
$$
These inequalities by themselves do not imply nonvanishing.

## The compact part of the quotient

Work over sufficiently small smooth affine opens $B$ of the spatial base. We can spread each proper curve to a smooth projective family and all the correspondences of curves to maps between such families using their smooth normalizations. Shrink $B$ as necessary. Use $\mathcal Q$ as in the [operator consequence](cyclic-prym-vertical.md#consequence-for-the-operators). For the two primitive characters of $Y$ it is the direct limit over $B$ of absolute degree-four de Rham cohomology of the total family $Y_B$ in those characters. Indeed in the spectral sequence for the filtration by base differentials the relative degree-zero and degree-two rows have trivial character. The sole row left computes the connection complex, using affineness and relative de Rham base change. In degree four this gives the indicated cokernel after passage to $K$. The same applies to the two nontrivial characters of the genus-four curve $C$ under $T\mapsto\zeta^2 T$.

On $Y$ the map $S\mapsto S\Omega\otimes[\phi]$ induces an isomorphism
$$
                   K/\mathscr I\ \simeq\ \mathcal Q(Y)^\chi .          \tag{3}
$$
The kernel is the [operator computation (6)–(7)](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move), which applies to any $S\in K$. Surjectivity follows because $\phi,\partial_b\phi,\partial_m\phi$ span relative cohomology in this character. Integration by parts moves each derivative to its coefficient.

By the compact part in filtration step three we mean the image of $F^3 H^4$ of a smooth projective compactification in the indicated limit. This is the limit of $F^3 W_4 H^4$ by strictness and the weight sequence for a normal crossings compactification. We use the same facts as in the [total boundary argument](cyclic-prym-total.md#proof-of-the-two-identities-in-1). In particular no Hodge structure on an unrestricted rational differential operator space is being presumed.

The finite traces in both directions identify these compact parts for $C$ and $Y$, matching the negative sign on $C$ with $\chi$. To see this, the coordinate called $y$ in [the trace formulas](cyclic-prym-traces.md#setting-and-result) is $(m-p)(p-b)D/y$ in the present coordinates. The compositions on holomorphic fiber forms are six in the two characters by those formulas, including the [remaining line](cyclic-prym-traces.md#the-remaining-prym-line). They are therefore six on the corresponding degree-one local systems by complex conjugation, using both characters and the fact that these are algebraic cycles with rational **multiplicities**. Both spaces have rank six in the sum of the two characters. Project to the two signs together on each curve, with rational projectors, if necessary. The maps act on total cohomology by pullback and proper pushforward and on the only surviving row by these same maps of local systems. Hence they are isomorphisms up to the indicated scalar and respect the compact parts. All these operations can also be carried out by closing the correspondences on smooth projective models and then restricting back over $B$.

For $C$, restriction to $C^\circ$ given by $s\ne0$ and $s$ finite loses nothing on the compact part in step three. The omitted points spread out as finite étale multisections after shrinking $B$. Over zero there are six constant points $T^6=-1$. At infinity there are three points distinguished by the limiting value of $T^2/s$, whose cube is $-n$. Indeed $s,T$ have pole orders two and one, and the $T$ action permutes those three values. The fields of the omitted points thus have smooth projective models with $H^{2,0}=0$. For the cubic extension one may even adjoin $\pi^6=n$, then use $r,\pi,c/\pi,d/\pi$ with $(c/\pi)^6+(d/\pi)^6=1$. A product of two projective lines with a curve has no holomorphic two-forms, and finite pullback is injective. By localization the kernel of this restriction on $F^3 W_4$ is a Gysin image from $F^2 W_2$ of the omitted multisections, which is zero. This follows by strictness or by compactifying the pair and using the normal crossings weight sequence.

On $C^\circ$ the étale quotient $w^6=s$ identifies its cohomology with the invariant part upstairs on the corresponding open of $X$. The compact part in step three is therefore the restriction of $F^3 V$ by finite averaging and strictness. Restriction on this space is injective by [the vertical theorem](cyclic-prym-vertical.md). Conversely all of it comes from $C$ by the label calculation there. Here is a check that the proper representatives themselves are compact.

On the generic proper $C$ the kernel of $\mathcal Q(C)\to\mathcal Q(C^\circ)$ need not be estimated by meromorphic primitives. Instead pull back the original ambient residue along the weighted-plane map over $K$
$$
 [w:h:T]\longmapsto [rw^2h:h^3:T:cw^3:dw^3:wh^2],
                    \qquad \operatorname{wt}(w,h,T)=(1,1,3).
$$
It is defined everywhere and its inverse hypersurface maps by $s=w^6,z=h^3,T=T$ to the equation in weights $\operatorname{wt}(s,z,T)=(2,1,1)$,
$$
                T^6+\ell szT^3+z^6+sz^4+ms^2z^2+ns^3=0 .
$$
Here $z$ is a homogenizing variable. Both curves avoid the respective singular points. The second curve is smooth, including at $z=0$ since $n\ne0$. The first is also smooth. On $h=1$ this follows by the étale chart and $T\ne0$ at $w=0$, and at $h=0$ by the nonzero $T$ derivative. On the chart $h=1$ the ambient top form pulls back to the volume of the spatial base times the relative fraction in [the label calculation](cyclic-prym-vertical.md#consequence-for-the-operators), pulled back from the second plane. This holds as a rational identity on the planes. In fact the determinants on the cones with spatial differentials included have absolute signs omitted and values $3w^8h^5$ for the first map and $18w^5h^2$ for the second. Both carry the source Euler field to three times the respective target Euler field. The factor on the label is therefore $w^3h^3/6$ up to sign. On that second plane its numerator $s^iT^j$ homogenizes to weight eight by multiplying by $z^{8-2i-j}$, with $2i+j\le8$ for every label. The ambient weighted volume has weight four and the denominator weight twelve. Thus there is no further polar divisor at infinity. The simple fractions with numerators $1,s,T$ similarly homogenize to weight two, and coefficient differentiation gives the same double-pole fractions globally. For example the variation of the $s$ coefficient uses $sz^4$, that of $\ell$ uses $szT^3$.

Take residue in smooth neighborhoods of the two proper curves. The pullback of the local equation has multiplicity one on the first curve, so the residue maps commute with pullback by the logarithmic sequence. With the spatial volume wedged on, the relative coefficient differentiation used in the vertical proof thus gives the compact pullback already on the proper curve. The first curve maps with degree six to the second by the affine chart. Normalized trace gives exactly the proper representatives, up to the nonzero constant of the volume substitution. All maps here spread over a smaller $B$. This verifies their compactness without an injectivity assertion for noncompact classes.

We conclude that in (3) the compact part in step three has basis the 26 negative $[S]$. The factors $\ell$ in the negative form of the table and $1/\ell$ in the change to $db\wedge dm\wedge dn$ cancel. The opposite sign has dimension 41.

## Identifying the Gysin map and its rank

Take $H$ as above. On the proper $Y_B$ use the [explicit primitive (3)](cyclic-prym-residues.md#producing-the-primitive). In fact it is logarithmic after shrinking $B$, with residue $\theta$ at the multisection $H=0$. At $p=t$ the part with a pole is
$$
 \sum_i (R_i(t)/H'(t))\,(\iota_{\partial_i}\Omega)
             \wedge\frac{d(p-t)}{(p-t)y}
$$
modulo regular forms, by the congruence for $A$. At a branch point $c$, take a local coordinate $v_0$ with $p=c+v_0^e$. The order of $y$ is $e a_c\le e-1$. The term with $dv_0$ is regular. The pure base numerator at $p=c$ vanishes since $\sum_i(L_i(c)-h_i)\partial_i c=(M+Q)(c)$, by the definitions of $h_i,Q$. This supplies at least $e$ orders. At infinity $p^2/y$ is regular and $dp/y$ has regular relative part, so there is no pole for zero infinity vector. With a nonzero infinity vector one gets only the logarithmic residues in the residue calculation.

Thus the connecting homomorphism of the logarithmic residue sequence takes $[\theta]$ to (1) under (3), up to the common Gysin sign and normalization. For holomorphic $\theta$ on a projective model this lies in the compact part in step three by closure and proper pushforward. The description also works for meromorphic closed residues on the open by shrinking $B$.

Use **both** primitive characters together. Gysin from the compact model of $\Sigma_H$ into a projective model of $Y$, the finite traces to $C$ and the pullback to $X$ by the graph all give a rational algebraic correspondence to $X$. Include the rational projection onto the pair of primitive characters and the rational projection to $V$. On the corresponding open of $X$ its action is exactly the composition just described. Indeed the trace correspondences are proper over the common base, and the last pullback is a morphism on this open. The closures can be taken over a common compactification of the spatial base. The isomorphisms on the compact parts and vertical injectivity show that the projected image on $(3,1)$ identifies with the pair of compact Gysin images in the two characters. These maps preserve the matching of signs. The [projected rank theorem](cyclic-prym-single.md#the-projected-rank) makes the image either zero or all 67 dimensions. This proves the rank assertion in (1) and both bounds (2).

## Why a successful polynomial can be taken irreducible

If (1) is nonzero, it gives all 26 labels modulo $\mathscr I$, so the [scalar correction criterion](cyclic-prym-residues.md#the-equation) gives field exactness and hence existence of a certificate. Conversely, existence of a certificate implies a primitive of any one negative test by the [fixed-member theorem](cyclic-prym-fixed.md) and the two traces. Take its squarefree $H$ and possible infinity residues as in the scalar correction criterion. The corresponding nonzero compact class in (3) vanishes on deleting the multisections over $H$ and infinity, on some $Y_B$. This follows from the logarithmic calculation, or directly from the explicit primitive and equality modulo $\mathscr I$ after shrinking.

By localization and strictness, its $F^3W_4$ class comes from $F^2W_2$ on the disjoint multisections, with the Gysin shift. For example take a smooth projective compactification with normal crossings outside the remaining open. The weight sequence expresses the kernel from the compactification by Gysin from the boundary components. Project to $(3,1)$ and restrict to $Y_B$. Components outside $Y_B$ disappear and one is left with holomorphic two-forms from smooth compact models of these multisections. Infinity gives six constant sections with no such forms. Some irreducible factor of $H$ therefore has nonzero (1), after taking the character projection. In particular **any** successful list of poles already includes an irreducible polynomial that works by itself, possibly with changed residues.

The criterion does not assert that the residue of an arbitrary primitive is holomorphic. It allows replacing the residues by compact ones in the indicated problem. No choice of $H$ with nonzero map has yet been found.

## Verification

Use the [vertical replays](cyclic-prym-vertical.md#replay) together with
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_traces.py
python3 -B research/cyclic-triple-residual/cyclic_prym_residues.py
python3 -B research/cyclic-triple-residual/cyclic_prym_one_pole.py
~~~
The [last replay](cyclic_prym_one_pole.py) checks the homogeneous change of volume and all 67 derivatives against the protected coefficients. The argument uses comparison, mixed Hodge structures and the fixed-member arithmetic. It has no Lean verification. Prepared with OpenAI Codex assistance.
