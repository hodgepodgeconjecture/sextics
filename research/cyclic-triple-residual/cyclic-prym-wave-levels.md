# Closed residues from a split level

**Construction and comparison for review.** In the [nonic projection](cyclic-prym-wave-nonic.md) a factor of a suitable level gives a rational vector field with a closed residue. In a family with nine moving positions this gives **seven independent compact contributions modulo the proper connection**, six of fiber degree at most six. A specialization argument proves independence for generic deformations of the positions without bounding denominators.

On the protected polynomial the top weighted part of $x^3\partial_n p$ has a simple construction using six of the positions at infinity. Two further coefficients of those positions explain why the same construction does not extend by using constant levels in the same two variables. The more general identity below allows the sixth power in the level to vary. There is no solution of the full protected equation here.

The use of a moving relation before specializing was suggested by the [off-paired proof](https://github.com/hodge-computer/sextics/pull/325) by `fqlx`. The [replay](cyclic_prym_wave_levels.py) checks polynomial identities and the finite calculation of the branches. Prepared with OpenAI Codex assistance.

## A determinant identity

Use two base variables $u,v$ and two remaining variables $r,w$. Write
$$
            Z_G=G_w\partial_r-G_r\partial_w,\qquad C=C(u,v).
$$
Suppose we have a presentation by rational functions
$$
                   B=GH+C R^6,\qquad G\ne0 .
$$
Then
$$
 \boxed{\displaystyle
 U=\frac R G Z_G,\qquad U(B)-6B\,\operatorname{div} U
                      =R Z_G H-6H Z_G R .}                            \tag{1}
$$
Indeed $Z_G$ kills $G,C$ and has zero divergence. This makes the two terms with $C$ cancel. With $\omega=du\wedge dv\wedge dr\wedge dw$, the primitive is
$$
    \iota_U(\omega/B^{1/6})
                =\frac R {B^{1/6}}\,du\wedge dv\wedge\frac{dG}{G}.
$$
At a simple zero of $G$ where $H$ is regular and $C,R$ are units, its residue is $du\wedge dv/C^{1/6}$ with the compatible root. This gives closedness, including for a nonconstant $R$. For the field identity it suffices to verify (1). A pullback from a surface in other rational coordinates is possible too, using the Jacobian in the volume.

For $R=1$ and monic polynomials in $w$ with $B=GH+C$, a simple root $s$ of $G$ gives the local term
$$
                \frac{\partial_r+s_r\partial_w}{w-s} .
$$
In particular the velocity is automatic. Taking $G=B-C$ itself gives zero output. The distinction between components of a level is important. More generally, summing the terms of (1) over the factors of $B-C R^6$ in $r,w$ with their signed multiplicities gives $R Z_{B-C R^6}/(B-C R^6)$ and output $-6Z_B R$. The latter already comes from $R Z_B$.

## A family with compact contributions

In this model take $(u,v,r,w)=(x,A,t,w)$, $C=1+x^{18}+A^{18}$, and one polynomial $Q_\lambda(x,A)$ of degree at most two for each ninth root of unity. Let
$$
 s_\lambda=\lambda t+Q_\lambda,\qquad
 B=C+\prod_{\lambda^9=1}(w-s_\lambda),\qquad Y^6=B .
$$
The curve in $w$ is smooth on a dense open of the base for the zero shifts and for generic shifts. Use the rank-eight proper connection in the character of $dw/Y$, with basis
$$
             T(h)=\left[-\frac{h}{6B}\frac{dw}{Y}\right],
                            \qquad\deg_w h\le7 ,
$$
as in the [nonic calculation](cyclic-prym-wave-nonic.md#proper-classes-and-moving-poles). Let
$$
 m_\lambda=\frac{B_t+\lambda B_w}{w-s_\lambda},\qquad
 M_j=\frac1{81}\sum_{\lambda^9=1}\lambda^{-(j+1)}m_\lambda,
                    \qquad 0\le j\le6 .                               \tag{2}
$$
These are polynomials. Each $m_\lambda$ has leading term $9\lambda w^7$, since the coefficient of $w^8$ in $B$ is independent of $t$. Hence $\deg_w M_j\le6$ for $1\le j\le6$. At zero shifts $B=C+w^9-t^9$ and
$$
             m_\lambda=9\sum_{j=0}^7\lambda^{j+1}w^{7-j}t^j,\qquad
             M_j=w^{7-j}t^j .
$$

Each (2) is supplied by (1) with the indicated linear factors. In particular all seven give exact field forms. Their images in
$$
            \frac{\Omega^3_K\otimes T}{\nabla(\Omega^2_K\otimes T)},
               \qquad K=\overline{\mathbb C(x,A,t)} ,                 \tag{3}
$$
are represented by $dx\wedge dA\wedge dt\otimes T(M_j)$. They come from holomorphic two-forms on projective models of the pole fields. In fact $dx\wedge dA/C^{1/6}$ is holomorphic by the cyclic cover formula on the plane, since the branch curve is smooth of degree eighteen and the sixth-root line bundle has degree three. Equivalently use $s^{18}=C$ and the regular differential $s^{14}dx\wedge dA/s^{17}$ there. Holomorphy descends under the finite cover on smooth models, by the trace. Add the free variable $t$ and take the graph with $w=s_\lambda$ and $Y=C^{1/6}$. By [the residue sequence on the proper curves](cyclic-prym-wave-descent.md#from-the-moving-formula-to-compact-cohomology), these are compact Gysin contributions in (3). Explicitly the relative lift is $C^{1/6}dw/((w-s_\lambda)Y)$ and the closed coefficient two-form is the one above. The $t$ component of its connection gives precisely $T(m_\lambda)$ after multiplication by the coefficient.

### Independence without a pole bound

At zero shifts, adjoin $z^{18}=C-t^9$ and put $w=z^2 b,\ Y=z^3 y$. The curve becomes constant, $y^6=1+b^9$. In (3) the seven terms are the corresponding seven distinct constant basis elements times
$$
                 \frac{t^j\,dx\wedge dA\wedge dt}{z^{5+2j}}.
$$
None of these three-forms is exact over $K$. Indeed after $t=h^2$ they extend to nonzero holomorphic three-forms on the smooth projective Fermat hypersurface with affine equation
$$
              z^{18}=1+x^{18}+A^{18}-h^{18}.
$$
The numerators over $z^{17}$ are $2h^{2j+1} z^{12-2j}$, homogeneous of degree thirteen as required by adjunction. A nonzero holomorphic top form on a smooth projective model survives on every dense open by Hodge type and localization. It also survives finite extension by normalized trace. The constant basis thus proves independence.

This persists over the geometric generic point of the space of the nine shifts. To see this, replace all their coefficients by independent indeterminates times one parameter $\epsilon$. They remain algebraically independent with $\epsilon$ invertible. If there were a relation with coefficients constant in $x,A,t$, choose one coefficient equal to one. All the connection matrices are defined over the rational field by use of the polynomial basis. By normalized trace a relation can be taken over the rational field too, keeping that coefficient one. This applies to a finite coefficient extension as well as to the primitives. Rescale the relation so its coefficients are regular at $\epsilon=0$ with at least one a unit.

The connection also acts in $\epsilon$, commutes with the three spatial covariant derivatives and is regular in this basis at $\epsilon=0$. Indeed the family of proper curves has good reduction there over the generic spatial point. At infinity the ramification is constant by monicity and degree. The displayed basis stays a basis by the same pole calculation. Multiply the identity by $\epsilon^a$ to clear any poles of its primitive at zero. Applying $\nabla_\epsilon^a$ to both sides and specializing now gives the nonzero combination at zero multiplied by $a!$ as a connection derivative. This contradicts independence there. This argument also applies to algebraically independent complex coefficients by descending the finite rational identity, with its nonvanishings, to the algebraic closure of the field generated by the coefficients over the algebraic numbers.

## Six leading poles for the protected target

Return to (1) of the [protected nonic test](cyclic-prym-wave-nonic.md#the-polynomials-and-the-test), including $k=5/7$ and $n=1+x^6$. Here take $(u,v,r,w)=(A,t,x,w)$. The multiplier $g_0$ is constant in $x,w$, so for fields in those two directions we may work with $p$ alone. Assign weights $1,2$ to $x,w$. Define
$$
 b=-\frac{A+36t^6-1}{t^6(A-1)},\qquad
 c=\frac{27(A+4t^6-1)^2}{t^6(A-1)^3},\qquad
 K_6=w^6+b x^6 w^3+c x^{12}.
$$
Taking the top weighted parts gives
$$
          p_{18}=w^3 K_6,\qquad
          (x^3\partial_n p)_{15}=x^3 w^3(bw^3+2c x^6)=m_{15}.          \tag{4}
$$
The subscripts here indicate weights. In the second formula differentiate before substituting $n$.

Let $C=C(A,t)$ be arbitrary. The model $p_{18}+C$ admits the exact identity
$$
 \begin{aligned}
    U&=\frac{x^3(b w^3+2c x^6)}{18 K_6}
                  (x\partial_x+2w\partial_w)\\
     &=-\frac1{54}\sum_{\alpha^6+b\alpha^3+c=0}
              \frac{\alpha}{w-\alpha x^2}
              (\partial_x+2\alpha x\partial_w),\\
    U(p_{18}+C)-6(p_{18}+C)\operatorname{div} U&=m_{15}.             \tag{5}
 \end{aligned}
$$
Indeed the scalar of the Euler field has weight $-3$, so the divergence is zero. Euler's identity gives the output. The six roots are simple and nonzero, as verified below. Partial fractions in $w$ give the second expression since $b\alpha^3+2c=-\alpha^3(2\alpha^3+b)$. Both entries vanish at infinity. For nonzero $C$ this is the closed residue construction with six positions.

In particular we can move those positions to $s_\alpha=\alpha x^2+\ell_\alpha x+q_\alpha$ over the algebraic closure of the base field. Use
$$
                  C+J(w,x)\prod_\alpha(w-s_\alpha)
$$
with $J$ monic of degree three in $w$ and top weighted part $w^3$. Take the six residues $-\alpha/54$ and the new velocities $\partial_x s_\alpha$. The output from (1) is polynomial with the same top part $m_{15}$, by taking the leading terms in each polynomial division. For example, one may choose the positions by truncating the six actual expansions below. This retains the leading identity. Matching the lower terms would require more.

## What changes at lower weights

Here is a limitation specific to the choice of two base variables and constant levels in (5). In fact for **every** $C\in\overline{\mathbb C(A,t)}$ the polynomial $p(w,x)-C$ is irreducible in $\overline{\mathbb C(A,t)}[x,w]$. Thus using just factors of such levels in (1) with $R=1$ gives zero. In particular one cannot continue (5) by keeping its positions in separate components of constant levels.

Put $e=1/x$. The six branches going to infinity are obtained from the simple nonzero roots of $e^{18}(p(z/e^2,1/e)-C)$ at $e=0$. The first five coefficients of $z$ are independent of $C$. The replay gives the following table at $(A,t)=(38,3)$ modulo $1009$, where $b=699,c=605$.
$$
\begin{array}{c|rrrr}
 [1]z &[e]z &[e^2]z &[e^3]z &[e^4]z\\\hline
 393&650&454&131&552\\
 477&650&849&270&995\\
 677&650&479&316&823\\
 727&650&988&80&399\\
 814&650&506&659&695\\
 948&650&185&562&572
\end{array}
$$
Among the 62 nonempty proper subsets of the six rows, two have zero sum in column $[e^3]$, and neither has zero sum also in $[e^4]$. The same conclusion that **each proper nonempty subset has at least one nonzero sum** holds in characteristic zero at the generic base point. Indeed the expansions are regular on the finite étale ordering cover where the initial six roots are distinct and nonzero and the denominators are units. Equivalently take the product over the 62 subsets of the linear polynomials with those two sums as coefficients. It is symmetric and specializes to a nonzero polynomial.

For the other three roots use $e^{12}(p(w,1/e)-C)$ at bounded $w$. The constant term and first corrections have the form
$$
          -432 w\big[(1-A-4t^6)w-A^2\big]^2/L
                           +e^3 q(w)+O(e^4),\qquad L=16(1-A)^3t^6 .
$$
The values of $q$ at the simple and double roots are $790,496$ respectively at the test point. Thus both are nonzero generically. The simple root changes by order three. The two roots near the double root are interchanged by local monodromy, with first displacement of order $3/2$. Their sum changes by order at least three. For instance, factor off the monic quadratic by Hensel lifting at that double root. Its coefficients are constant modulo $e^3$ and its discriminant has order three.

A monic factor over the polynomial ring must take both or neither of this last pair. Its sum of roots is polynomial in $x$, so both the $e$ and $e^2$ coefficients vanish. The bounded roots give zero in those slots, leaving exactly the two subset sums above since $w=z/e^2$. Hence all six unbounded roots belong to the same irreducible factor. Any further factor would have only bounded roots, forcing its polynomial coefficients to be constant in $x$. Neither possible constant root persists by the nonvanishing of $q$. This proves irreducibility.

The weighted calculation leaves (1) with varying $R$, changes of the two base coordinates and the full [three-direction system](cyclic-prym-wave-nonic.md#two-algebraic-congruences-and-one-differential-congruence) available. The model supplies nonzero compact classes of its own. Transferring such a class to the protected coefficients remains open.
