# A surface obstruction for any relation between shape and twist

**Proof for review.** At $k=5/7$ consider the [moving coordinates](cyclic-prym-moving.md)
$$
 C^6+B^6=1,\quad c=tC,\quad d=tB,\quad n=t^6,
 \qquad \xi^6=a^2(a+1/4),\qquad z^6=D(p,t^6)
$$
where $t$ denotes the sixth root called $\pi$ there. Take **any curve** with generic point in the displayed affine coordinates $(C,B,a,\xi)$, including any finite curve cover and arbitrary translations in an elliptic relation between shape and twist. Assume $1+k^2a\ne 0$ generically. Over this curve take the threefold given by free $r,t$ and
$$
 \begin{aligned}
  p=P(r,t)&=r^6+k\big((r^3+r^2)t^2CB+rt^3 B^3\big)
                    +ak^2(r^3+rtB+t^2CB)^2,\\
  D(p,n)&=p^2-4p^3-4n+18pn-27n^2 .
 \end{aligned}                                                     \tag{1}
$$
On a smooth projective model of this threefold **every algebraic correspondence** to the protected $X$ of bidegree $(1,1)$ has zero image from holomorphic two-forms after projection to $V$. This includes correspondences obtained by passing through other varieties. The same holds for any threefold dominated generically finitely by one of these models, by pullback and trace.

In particular this treats $e_\xi=\delta-e_N$ for arbitrary translates, even choosing $\delta$ to make $1+k^2a$ vanish at the Fermat points at infinity. Such a choice can change growth of the inverse $r$ sheets at those points. The argument uses a general shape instead. It does not bound an incidence involving the remaining variables through the elliptic endpoints or the $r$ sheet itself. It also does not exclude arbitrary additional poles in a primitive.

## A uniform surface calculation

In fact the following argument works over $\mathbb C$ for **any** $P\in\mathbb C[r,t]$ of weight at most 12 for weights $(2,3)$, with nonzero $[r^6]P$ and squarefree $D(P,t^6)$. For (1), let $A=1+k^2a\ne 0$. Then $P(r,0)=Ar^6$. The cubic $D(p,t^6)$ in $p$ is irreducible over $\mathbb C(t)$. Indeed the locus with a repeated root $s$ of $1+s+ps^2+t^6s^3$ is given by
$$
              t^6=(s+2)/s^3,\qquad p=-(2s+3)/s^2 .
$$
It is integral by the simple zero at $s=-2$ and has degree three over the $t$-line. A general cubic on the discriminant has only one repeated root, so the displayed map has degree one onto the discriminant. For a general root $p$ of $D$, the polynomial $P(r,t)-p$ is separable. Its discriminant is nonzero at $(t,p)=(0,1/4)$, and the leading coefficient in $r$ is constant. This proves squarefreeness over $\mathbb C(t)$ and hence over $\mathbb C[t]$ since $D(P,t^6)$ has constant leading coefficient in $r$.

Let $S$ be a smooth projective model of $z^6=D(P,t^6)$ and use pullbacks under $z\mapsto\zeta z$ for a primitive sixth root $\zeta$. The cover is integral by the simple zeros. Use equivariant smooth models, or birational invariance of the holomorphic forms. We claim the following bounds.
$$
 \begin{array}{c|rrr}
  \text{eigenvalue } \zeta^{-j} &j=1&j=2&j=3\\ \hline
  h^{1,0}&0&0&0\\
  h^{2,0}\ \text{at most}&1&7&19
 \end{array}                                                       \tag{2}
$$

A holomorphic one- or two-form of this character is respectively
$$
             \frac{f\,dr+g\,dt}{z^j},\qquad
             \frac{h\,dr\wedge dt}{z^j}
$$
for polynomials $f,g,h$. Indeed away from the branch divisors this follows by étaleness. At a general point of each such divisor use $D$ and a transverse parameter as coordinates on the plane. At worst a $dD$ contributes five orders in $z$ and a pole of a coefficient costs at least six. Neither coefficient in these coordinates can have a pole. This checks every affine prime divisor.

At infinity put
$$
 r=R/v^2,\quad t=v^{-3},\quad w=v^6z,\quad W=v^{12}P(R/v^2,v^{-3}),
 \quad Q=W(R,0).
$$
Then $\deg_R Q=6$ and
$$
 w^6=L=-4 W^3-27+18v^6W+v^{12}W^2-4v^{18},\qquad L_0=-4Q^3-27.
                                                                    \tag{3}
$$
The test at $v=0$ with $R$ generic is valid since $L_0$ is nonzero, so the new sixth root is étale there. Pullbacks of the forms are regular at this valuation, by properness of the smooth model. The two-form now has numerator $-3v^{6j-6}h\,dR\wedge dv$, with denominator $w^j$. Thus $h$ has weight at most $6j-6$. Counting the monomials gives (2) for two-forms.

## Closed one-forms at infinity

Write the transformed one-form as $(F\,dR+G\,dv)/w^j$, so
$$
 F=v^{6j-2} f,\qquad G=-2R v^{6j-3} f-3v^{6j-4} g
$$
with the same substitution. These are both polynomials. The only possible weight $6j-2$ terms of $f$ must have a factor $t$. Indeed regularity of $F$ bounds the weight by $6j-2$, and the coefficient of $v^{-1}$ in $G$ has to vanish. A pure $r^{3j-1}$ in $f$ gives $R^{3j}$ there, which cannot cancel against the weight $6j-3$ part of $g$. Thus
$$
 \deg_R F_0\le5,
$$
where subscripts denote coefficients of powers of $v$. The largest possible $R$ exponents of $F_0$ for $j=1,2,3$ are respectively absent, 2 and 5.

Since holomorphic forms on a smooth projective complex variety are closed, put
$$
    K=F_v-G_R,\qquad H=F W_v-G W_R
$$
using letter subscripts for partials. Equation (3) gives
$$
 L K=\frac j6\left[
    \big(-12W^2+18v^6+2v^{12}W\big) H+
    \big(108v^5W+12v^{11}W^2-72v^{17}\big) F\right].                  \tag{4}
$$
Throughout,
$$
 \deg_R F_i\le(6j-2-i)/2,\quad
 \deg_R G_i\le(6j-1-i)/2,\quad \deg_R W_i\le(12-i)/2 .
$$
In particular $\deg_R H_i\le(6j+9-i)/2<18$ and $\deg_R K_5\le 5$.

For $i=0,\ldots,4$ the coefficient equation successively reads
$$
                       L_0 K_i=-2j Q^2 H_i.
$$
As $L_0$ has degree 18 and is coprime to $Q$, we get $H_i=K_i=0$ each time. Now at order five
$$
             L_0 K_5=-2j Q^2 H_5+18j F_0 Q.
$$
It follows first that $Q$ divides $K_5$, so $K_5=0$. Then $Q$ divides $F_0$. The degree bound gives $F_0=0$.

Finally suppose $F_0,\dots,F_i$ and $G_0,\dots,G_{i-1}$ vanish. At order $i$ in (4) one has $L_0 K_i=-2jQ^2 H_i$ since all lower terms vanish. Again $H_i=K_i=0$. As $H_i=-G_i Q'$ and $K_i=(i+1)F_{i+1}-G_i'$, we have $G_i=F_{i+1}=0$. Induction proves the one-form assertion in (2). No smoothness of a weighted projective closure or condition on multiple roots of $L_0$ is needed.

## From a surface to a threefold

For any such family over a smooth projective curve let $Y$ be an equivariant resolution with a morphism to the curve. Use the general bounds (2) over the smooth locus. On each of these three characters restriction of holomorphic two-forms from $Y$ to **one** general surface is injective. Indeed they are closed, so the restricted cohomology classes are flat over the smooth locus. If zero on one fiber they are zero as holomorphic two-forms on every smooth fiber there. A form restricting to zero is locally a base differential wedged with a relative holomorphic one-form, by the exact differential sequence for a smooth morphism to a curve. The latter vanishes by (2). This proves injectivity. On the trivial character all holomorphic two-forms vanish, since the quotient has function field of the base curve times a rational plane. Invariant holomorphic forms descend to a smooth quotient model here. To see regularity, a pole at any divisor on that model would persist under finite extension of its valuation, since a normal differential gains only the ramification index minus one orders. Use local coordinates at a general point of the divisor and properness on the covering side.

Use the [projected rank theorem](cyclic-prym-single.md#the-projected-rank) and the rational character averaging of the [CM test](cyclic-prym-cm.md). By linearity take rational algebraic correspondences. Precompose with the rational projectors for the deck characters up to inversion, and project the output to $V$. Each projected image on holomorphic two-forms must be zero or all 67 dimensions. The self-inverse characters are excluded by the bounds just proved. On a remaining pair let $A_0$ denote the correspondence after projection, $b$ the square of the deck action on $Y$ and $g$ the order-three $T$ action on $X$, using cohomological pullbacks. The maps
$$
         \frac13\sum_{n=0}^2 g^{-\epsilon n} A_0 b^n,
                       \qquad \epsilon=\pm1
$$
are again rational algebraic correspondences and add up to $A_0$. Each takes the two input characters to different output characters. One of its inputs has dimension at most seven, whereas the output dimensions required for surjectivity are 41 and 26. Therefore both maps vanish on holomorphic two-forms. This proves the claim for (1) and the same statement for any family satisfying the general polynomial hypotheses.

## Verification

From the repository root run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_shape.py
~~~

The [replay](cyclic_prym_shape.py) verifies the substitutions, degree counts and coefficient bounds, and tests the closedness equation by exact ranks for examples. The argument above establishes the uniform statement. It and the replay were prepared with OpenAI Codex assistance. No protected certificate or Lean verification is claimed.
