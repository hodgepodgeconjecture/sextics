# Every contributing divisor moves on the genus-four curve

**Theorem for review.** Work over $\mathbb C$ with the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) $X$, $k=5/7$. Use the projection
$$
 (u,v,T,x,y,w)\longmapsto(r,c,d)=(uv/w^2,xv^2/w^3,yv^2/w^3)
$$
on $vw\ne0$. Every prime divisor with nonzero projected Gysin image from holomorphic two-forms in the [67 directions](cyclic-prym-single.md) dominates this three-dimensional base. In particular a denominator depending only on $r,c,d$, with arbitrary poles and powers and with the chart hyperplanes allowed, cannot work.

As a consequence **none** of the [67 tests (1)](cyclic-prym-leaves.md#representatives-with-a-holomorphic-last-factor) has a primitive with zero relative residues, even in nonzero constant combination. This includes the entire [three-variable equation (6)](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move) with all four operators and arbitrary rational inputs. The [extra residue term](cyclic-prym-residues.md) is essential. The theorem uses the fixed-member arithmetic in the single-support result and [uniform connectedness](cyclic-prym-uniform.md). No claim of nonexistence is made with moving poles.

## From a vertical divisor to a two-form

On $v=1$ use $s=w^6$ and the [genus-four equation](cyclic-prym.md#finding-the-curve)
$$
 \begin{aligned}
 F&=T^6+\ell sT^3+M,\qquad M=1+s+ms^2+ns^3,\qquad \Delta=1+s+bs^2+ns^3,\\
 \ell&=k(r^3+rd+cd),\qquad m=r^6+k((r^3+r^2)cd+rd^3),\qquad n=c^6+d^6,\\
 b&=m-\ell^2/4,\qquad D(p)=p^2-4p^3-4n+18np-27n^2.
 \end{aligned}
$$
On $w\ne0$ the passage to $s$ is the étale quotient by the order-six group of weights $(2,0,0,3,3,1)$. The remaining order-three action is $T\mapsto\omega T$ and the **negative** eigenvalue is $\omega^{-1}$.

A vertical divisor meeting this chart lies over a surface $S$ since $F$ is monic in $T$. The chart hyperplanes and the loci $\ell=0,n=0,27n=1$ are already excluded by [Sections 3–4 of the support calculation](cyclic-prym-support.md#3-the-cubic-and-hyperplane-supports-on-the-sextic). In fact the two chart hyperplanes are smooth, the next two loci use equations of degree at most three on each component and the last uses regularity of the specified level. The [single-divisor result](cyclic-prym-single.md#one-irreducible-component) makes the exclusion for one nonzero label enough to exclude contributions to either sign.

Since the [coefficient map](cyclic-prym-sheets.md#degree-and-trace) is finite, the image of $S$ in $(\ell,m,n)$ is still a surface. In particular at its generic point at most one of $D(b),D(m)$ vanishes, and any such vanishing gives just a double root of the corresponding cubic in $s$. Indeed $(b,m,n)$ are also finite coordinates there. A triple root requires $27n=1$. The roots of $M$ and $\Delta$ are disjoint. The quotient equation gives a geometrically integral curve over $S$. The quadratic in $z=T^3$ has nonsquare discriminant $-4\Delta$, and $z$ has a simple zero above at least one root of $M$.

Suppose an upstairs prime over $S$ contributes. By [the projected rank](cyclic-prym-single.md#the-projected-rank) it contributes in particular to the negative sign. Then a smooth proper model of the quotient threefold over $S$ has a **nonzero negative holomorphic two-form**. Here are details of this implication. Take a resolution of the prime, or first trace to it from a generically finite source. Apply the order-six average to the Gysin image. Over a dense smooth open of the quotient threefold this sums, up to a fixed nonzero factor, the pullbacks on all sheets of the trace of the two-form down to the quotient. This trace is holomorphic on a smooth projective model. Resolve the rational map and use proper pushforward in equal dimension on $(2,0)$, which agrees with trace on the étale open. The entire preimage in the chart is used, including translates if the prime splits. Projection to the negative sign then just uses the negative part of this trace. If that part vanished, the averaged and projected Gysin image could only be supported in codimension at least two on $X$, since the discarded parts of the divisors have dimension at most two. Such a class of type $(3,1)$ vanishes, by localization or by the [resolution argument](cyclic-prym-single.md#one-irreducible-component). Equivalently, compute all Gysin images by integrating on the dense smooth loci of the resolved divisors, whose complements there have measure zero.

## The one-dimensional holomorphic eigenspace

Write $C$ for the smooth proper curve obtained by normalization over the generic point of $S$, and use
$$
 \eta_-=\frac{T\,ds}{F_T},\qquad \eta_g=\frac{g(s)\,ds}{F_T}.
$$
On the smooth genus-four locus the negative holomorphic line is spanned by $\eta_-$. Its Kodaira–Spencer map in the three coefficient variables has rank two. Indeed pairing with $\eta_1,\eta_s$ on velocities fixing $n$ gives [the matrix in (5)](cyclic-prym.md#recovering-the-other-character), whose determinant is nonzero for $D(m)D(b)(m-b)(1-27n)\ne0$.

There are two degenerations to check.

* If $D(b)=0$ and $\Delta$ has double root $\sigma$, the normalized quadratic quotient has genus zero. The triple cover branches at three simple zeros of $z$, with no branching at its triple pole at infinity. Thus $C$ has genus one. Its holomorphic form is $\eta_{s-\sigma}$, of **positive** sign. The numerator cancels the simple zero of $2z+\ell s$ on each branch above $\sigma$.
* If $D(m)=0$ and $M$ has double root $\sigma$, the quadratic quotient has genus one. There are a double and a simple zero of $z$, so $C$ has genus three. The two forms $\eta_-,\eta_{s-\sigma}$ are holomorphic, one of each nontrivial sign, and the third form comes from the quadratic quotient. At the double zero, $T,s-\sigma$ have orders $2,3$, so $ds$ has order two and $F_T$ order four. At the other branch points and at infinity the usual [smooth-fiber order checks](cyclic-prym.md#finding-the-curve) apply.

In the second case the Kodaira–Spencer map on the negative line has rank one on the discriminant surface. Vary $b$ at fixed $m,n$. The marked zeros of $M$ do not move, including on normalization. In the local covering chart $s-\sigma=v_0^3$ the map to the line is constant there. Only the roots of $\Delta$ contribute. The same residue calculation as in (5) gives, apart from the common factor $1/(3\ell)$,
$$
 \frac{2(1-3b)-\sigma(9n-b)}{D(b)}
      =\frac{(\sigma-6)(b-m)}{D(b)},\qquad
       n=\frac{\sigma+2}{\sigma^3},\qquad m=-\frac{2\sigma+3}{\sigma^2}.
$$
This is generically nonzero. The value $\sigma=6$ is confined to a curve of coefficient points.

## Transport and closedness

Use the same field as in the [two-moduli calculation](cyclic-prym-leaves.md#transport-along-the-remaining-direction),
$$
 P(p)=4p^2+(36n-1)p-15n,\qquad
 Wm=P(m),\qquad Wn=2n(27n-1),\qquad
 W\ell=\ell(4m-\ell^2/2+18n-1/2).
$$
Then $Wb=P(b)$. The field is tangent to both discriminants. After ordering the three roots of $D$, take the fractional linear map $x$ sending them to $0,1,\infty$. The two quantities $U=x(b),V=x(m)$ are fixed by $W$, including when one is marked. In fact $W+P(p)\partial_p$ moves all five points by the same projective field.

Here is a polynomial lift on the original curve, also valid on $D(m)=0$. Put
$$
 \begin{aligned}
 G&=2ms+6ns^2+18ns-s-1+\ell T^3,\qquad B=(\ell^2-18ns+1)/6,\\
 \widehat W&=W-G\partial_s+BT\partial_T,\qquad
 \alpha=(\ell^2-6m-54n+1)/3 .
 \end{aligned}
$$
Direct calculation gives
$$
 \widehat W F=(1-18ns)F,\qquad
 -G_s+2B-(1-18ns)=\alpha,\qquad
              \nabla_W[\eta_-]=\alpha[\eta_-].                         \tag{1}
$$
For the last equality take the Lie derivative of the relative fraction $T\,ds\wedge dT/F$ and take residue, or restrict to the smooth affine locus and calculate there. A rational lift on the curve computes the connection on differentials of the second kind modulo exact relative differentials. Changing the lift adds a relative exact term. This computation therefore holds also on the proper normalization.

In coordinates $U,V,n$ on the ordered coefficient space the kernel of variation of $U,V$ is exactly $W$ at the generic points in question. These are local coordinates since $\ell\ne0$ and the three roots remain distinct, using a local parameter at any infinite marked value. On $D(m)=0$ use just $U,n$ with $V$ marked. By the ranks already shown and (1), the Kodaira–Spencer map on the negative line has the same kernel.

Pass to a finite cover ordering the roots on $S$ and take any component. The mixed part of a negative holomorphic two-form on the total threefold is
$$
                            \beta\otimes\eta_- ,
$$
where $\beta$ is a rational one-form on this surface. In fact restrict the exact cotangent sequence and its second exterior power to the smooth proper generic fiber, after resolving the projection. The mixed part is a base one-form times a regular fiber differential. Its kernel consists of two-forms from the base since regular functions on the fiber are constant. That kernel has trivial character. In the $D(b)=0$ case the lack of any negative holomorphic differential thus already gives a contradiction.

Holomorphic forms on a smooth projective variety are closed. Taking the coefficient with two base differentials modulo relative exact forms gives
$$
              d\beta\otimes[\eta_-]-\beta\wedge\nabla[\eta_-]=0.         \tag{2}
$$
One can calculate in the field with any lift of $\eta_-$. The pure base part with a rational fiber coefficient contributes only a relative derivative, and the mixed derivative is the connection on second-kind classes. Reducing (2) modulo holomorphic fiber classes gives the wedge of $\beta$ with the Kodaira–Spencer map. If the image in $(U,V)$ is two-dimensional this forces $\beta=0$. The image cannot be a point because the surface maps generically finitely to its coefficient image and the fibers of $(U,V)$ have dimension one.

It remains that $(U,V)$ range in a curve. Let $t_0$ be a nonconstant parameter on that curve. The rank-one wedge condition gives $\beta=h\,dt_0$. The coefficient surface is swept out by the curves with fixed $U,V$. Indeed over the generic moduli point, $n$ is transcendental, the roots are ordered and only the quadratic choice of $\ell$ remains. The derivation $W$ thus lifts to the surface by separability, killing $t_0$. From (1) and (2),
$$
                          Wh/h=-\alpha                                 \tag{3}
$$
if $h\ne0$.

## The obstruction on every leaf

Extend the constants to the algebraic closure of the function field of the moduli curve. By [uniform connectedness](cyclic-prym-uniform.md) the ordered coefficient curve with $\ell$ and all the spatial equations is integral at its generic point. This applies to **every** such moduli curve, including the marked case $D(m)=0$. Thus the function $h$ on our component can be tested on the particular spatial branches over $(\ell,m,n)=(0,0,0)$ exhibited there. Relabel so $U,V$ are finite, placing a marked value at zero. At $t=0$ of [the ordered-root formula](cyclic-prym-uniform.md#ordered-roots-and-the-quadratic-extension), $m,b$ vanish, $\ell^2$ has a simple zero on the $t$-line, and $n$ vanishes to order two. There are twelve nonzero simple inverse points of the spatial equations at the origin. On any of these lifts $\ell$ is a uniformizer.

In the completed local field $W$ kills constants and $W\ell/\ell$ has value $-1/2$ at the point. Therefore $Wh/h$ has value $-\operatorname{ord}_\ell(h)/2$. But $-\alpha$ has value $-1/3$. This would require the integer order $2/3$. This contradiction proves the theorem about vertical divisors.

## Consequence for the operators

Let $K=\mathbb C(r,c,d)$, $\Omega_K^j=\Omega^j_{K/\mathbb C}$. For a smooth proper curve $C/K$ and its affine open $C^\circ$ write
$$
 \mathcal Q(C)=
 \frac{\Omega_K^3\otimes_K H^1_{\rm dR}(C/K)}
 {\nabla\big(\Omega_K^2\otimes_K H^1_{\rm dR}(C/K)\big)}
$$
and likewise for $C^\circ$. The quotient is over $\mathbb C$. For an affine curve there is a natural identification $\mathcal Q(C^\circ)=H^4_{\rm dR}(C^\circ/\mathbb C)$, using absolute forms on this essentially smooth affine scheme. Indeed every four-form has three base factors and one relative factor. Modding out by derivatives of forms with three base factors first kills relative exacts. The other three-forms, with two base factors, then contribute exactly the connection in the denominator. This argument also gives the meaning of a zero-residue primitive for a proper curve in its field. The relative components of such a primitive have classes in proper $H^1$, and after quotienting by relative exacts its derivative is precisely in the displayed image.

Use $C^\circ$ given by $F=0$, $s\ne0$. The restriction of each double-pole class on the original chart is pulled back from $\mathcal Q(C^\circ)$ by $w^6=s$, and comes from $\mathcal Q(C)$ with the same coefficient derivative as in the [positive](cyclic-prym-graphs.md#derivation) and [negative](cyclic-prym-dual.md#a-reciprocal-graph-equation) tables. To check this before allowing any other poles on the curve, use relative residue on $\operatorname{Spec}K[s,s^{-1},T]$ along $F=0$. It sends degree two on the complement to degree one on $C^\circ$. The base volume times relative residue calculates the absolute residue after passage to $\mathcal Q(C^\circ)$, by the logarithmic residue sequence filtered by base differentials. More explicitly one can reduce higher normal poles relatively, wedging each step with the base volume so that all extra base derivatives vanish. Differentiating the simple pole in the independent coefficients gives precisely the required double pole. Relative residue commutes with this connection by the same filtered logarithmic sequence, or by differentiating in a local coordinate normal to the moving curve. The simple-pole numerators are $1,s,T$ and give the restrictions of holomorphic differentials on the proper curve. Their derivatives are thus the restrictions of the proper Gauss–Manin classes. Integration by parts in the base is exactly the quotient by $\nabla$.

Consequently the [representatives (1)](cyclic-prym-leaves.md#representatives-with-a-holomorphic-last-factor) on the sixth-root curve correspond already in $\mathcal Q$ to these proper-curve representatives. Indeed the [Prym isomorphisms](cyclic-prym.md#recovering-the-other-character) commute with the connection. A zero-residue primitive for any nonzero combination would give zero in $\mathcal Q(C)$, hence zero in $\mathcal Q(C^\circ)$ and vanishing upstairs over some dense open of the spatial base by clearing spatial denominators. The omitted locus consists only of vertical and chart divisors and possibly sets of codimension at least two. This contradicts the theorem and the [support argument](cyclic-prym-single.md#one-irreducible-component). Conversely the same nonvanishing applies after a finite algebraic base extension by normalized trace. This proves the assertion about the operators.

## Formal cancellation is still possible

There is a local reason that the previous residue obstruction could disappear in low-order searches with all the operators. At $m=n=0$, $b\ne0$ in the coordinates $b,m,n$ of (6), assign weights $1,2$ to $m,n$. The operator $3P_m^*-2T_0$ preserves the order filtration. Its leading part is
$$
              7+3(m^2-4n)\partial_m^2+9m\partial_m+4n\partial_n .
$$
This is triangular on each weighted degree with diagonal $7+3i(i+2)+4j$ on $m^i n^j$. Hence every regular formal right side has a unique regular formal solution there, with coefficients in an étale sheet field over $\mathbb C(b)$. This applies on the simple inverse branches used for the [residue ranks](cyclic-prym-leaves.md#a-full-rank-obstruction-to-5). The vertical theorem shows why solving to arbitrarily high formal order here cannot by itself produce a rational solution.

## Replay

From the repository root, with the dependencies of the linked replays, run

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in single support sheets dual graphs leaves uniform vertical; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The [new check](cyclic_prym_vertical.py) verifies the lift, the discriminant and differential identities, and the filtered operator. The geometric arguments need mathematical review. Prepared with OpenAI Codex assistance. No protected primitive or Lean certificate is given.
