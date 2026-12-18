# A first-order test using only moving poles

**Theorem for review, at the fixed member.** The [reflected equation (5)](cyclic-prym-wave-reflection.md#two-equivalent-tests) is equivalent to adding the outputs of finitely many solutions of two first-order equations. Each solution uses a **single moving pole**. There are just two target coefficients. One can prescribe both pointwise with one pole and solve locally by a noncharacteristic evolution. Algebraicity of the data is essential and remains open for this prescription. We give a family of **algebraic** solutions for other right-hand sides, including examples with nonzero holomorphic residue classes.

The [nine-graph lemma](cyclic-prym-wave-nine.md) absorbs the entire contribution with zero relative residues into this same form. Thus this test retains the scope of [wave equation (8)](cyclic-prym-wave.md#the-moving-term), including the seven third-order adjoints and unrestricted moving contributions, via the fixed-member and reflection theorems. It need not match the old operators separately. It differs from the [two-point cancellation](cyclic-prym-wave-poles.md), which imposes conditions on the leading terms before the adjoints are used.

The [protected certificate](../../data/cyclic-triple-residual/instance.rec) is still open. Prepared with OpenAI Codex assistance.

## Two shapes and two coefficients

Work over $\mathbb C$ with $k=5/7$. Keep $s,h,z,w,A,\xi,P,D,E,t,\delta_*,K_*$ from the [reflection](cyclic-prym-wave-reflection.md). The translation parameter is $\xi$. Put
$$
 \lambda=\frac{k^2}{4A},\qquad u=\frac{t}{t+\lambda},\qquad
 \sum_{i=0}^3 q_i u^i=(1-u)^3\delta_*\left(\frac{\lambda u}{1-u}\right).
$$
Use the following normalization on the generic open,
$$
 \begin{gathered}
 \nu=q_0/q_1,\qquad p=u/\nu,\qquad I=q_0 q_2/q_1^2,\qquad
 J=q_0^2 q_3/q_1^3,\qquad Q(p)=1+p+Ip^2+Jp^3,\\
 S^6=\frac{\lambda^4\nu^4}{w^3q_0^5},\qquad
 Y^6=p^2 Q(p)^5,\qquad \Omega=dI\wedge dJ\wedge dz.
 \end{gathered}
$$
Choose compatible sixth roots. Define $K_0,K_1$ by
$$
 K_0+K_1 p=
 \det\frac{\partial(s,h)}{\partial(I,J)}(1-u)
 K_*\left(\frac{\lambda u}{1-u}\right),\qquad u=\nu p ,
$$
with $z,\xi$ fixed. The right side is affine in $p$ since $K_*$ is affine in $t$. The two required coefficients are
$$
       \boxed{\quad (F,G)=\left.\partial_\xi\big(S(K_0,K_1)\big)\right|_{\xi=0}
                       \quad\text{at fixed } I,J,z .\quad}                         \tag{1}
$$
In particular $s,h$ move in this derivative.

Indeed $Z_*=w^3\lambda^2 u^2(\sum q_i u^i)^5/(1-u)^{18}$ and the relative derivative of $t$ in $u$ is $\lambda/(1-u)^2$. The four-form before differentiation becomes $S(K_0+K_1p)\,\Omega\wedge dp/Y$. Changing the lift of differentiation adds an exact form. Thus the test is exactness of
$$
                    (F+Gp)\,\Omega\wedge dp/Y .                                      \tag{2}
$$
Let $K=\overline{\mathbb C(I,J,z)}$. The coefficients are in this field. The two seeds below check the coordinate change. Testing on $K(p,Y)$ is equivalent to testing before any finite extensions by normalized trace. Every single calculation uses only finitely many algebraic elements. All derivations are over $\mathbb C$ and we use separability throughout.

### Values at the two lifts

Use the two simple lifts of the reflection. The [source replay](cyclic_prym_wave_moving.py) gives the following reductions. The table divides (1) by $S$ **after** differentiation. This removes the choice of a reduced sixth root.

| prime | $(I,J)$ | $(K_0,K_1)$ | $(F,G)/S$ | $(e,d)/S$ at $r=1$ | $P_1(1)/S$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | $(2,30)$ | $(22,2)$ | $(3,9)$ | $(19,14)$ | $30$ |
| 67 | $(28,64)$ | $(36,11)$ | $(65,42)$ | $(49,30)$ | $2$ |

The six equations use the four reflection conditions and the two shapes. The derivative in $s,h,c,d,l,r$ of the reflection notation is invertible at each seed. For the mixed derivatives solve the same matrix with the polarized quadratic coefficients as forcing terms. The replay takes the spatial determinant directly in the $I,J$ variables. Its odd part is $j_3 U^3+j_1 U$. Thus $j_3 V+j_1$ includes the determinant multiplying $K_*$, by linearity in the last input of the polarized Hessian. Interpolations in $U,t$ use the degree bounds six and three for $C,\delta_*$ respectively. In particular all the indicated coordinate and nonvanishing checks lift to the characteristic-zero components. The last two columns refer to the construction below.

## The equations

Use either of two charts with coordinate $x$. The direct chart uses $x=p$, $Y_x=Y$. The reciprocal chart uses $x=1/p$, $Y_x=x^3Y$. The two equations are respectively
$$
       Y_x^6=x^2(1+x+Ix^2+Jx^3)^5,\qquad
       Y_x^6=x(x^3+x^2+Ix+J)^5 .
$$
Write these as $Y_x^6=x^m Q_x^5$. All pole data belong to $K$. Take $r$ with $r Q_r\ne0$, where $Q_r$ denotes evaluation at $x=r$, and require $r_z\ne0$. Choose three scalars, two from the chart and a common $z$ velocity $C$. The formulas specify a vector field
$$
             R=A_1\partial_I+B_1\partial_J+C\partial_z,\qquad
             X=R+P_1(x)\partial_x .
$$
All partials in $R$ keep $x$ fixed. For both charts $P_1=x(e+fx+dx^2)$ and $XQ_x=b(x)Q_x$.

* **Direct.** Choose $e,d$, and use
  $$
   f=(e+Id/J)/3,\quad A_1=(1-2I)e-f+3d,\quad
   B_1=(I-3J)e-2If+2d,\qquad b(x)=ex+3dx^2.
  $$
  The output in the $p$ frame is
  $$
             \boxed{\left(\frac{4f-5e-11rd}{6},-\frac{5d}{6}\right).}                 \tag{3}
  $$
* **Reciprocal.** Choose $f,d$, and use
  $$
   \begin{aligned}
    e&=(1-2I)f+(3I-1-3J)d,\qquad b_0=3e-f+(1-2I)d,\quad b_1=3f-d,\\
    A_1&=I(b_0-e)+J b_1,\quad B_1=J b_0,\qquad b(x)=b_0+b_1x+3dx^2 .
   \end{aligned}
  $$
  The output in the $p$ frame is
  $$
             \boxed{\left(\frac{2d}{3},\frac{10f-(5-10r)d}{6}\right).}                \tag{4}
  $$

In either chart set $\ell(x)=(mP_1(x)/x+5b(x))/6$. Thus the lift to the curve has $X(Y_x)=\ell(x)Y_x$. The two first-order conditions are
$$
            \boxed{\quad Rr=P_1(r),\qquad
             \partial_I A_1+\partial_J B_1+\partial_z C=\ell(r).\quad}                 \tag{5}
$$
**Test.** Obtain (1) as a finite sum of (3) and (4) subject to (5). It suffices to allow arbitrary moving positions in the direct chart and just $r=z+1,\ldots,z+4$ in the reciprocal chart.

For sufficiency take the three-form
$$
          \frac{\iota_X(\Omega\wedge dx)}{(x-r)Y_x}.                                \tag{6}
$$
Its differential has coefficient relative to $\Omega\wedge dx/Y_x$ equal to
$$
       \frac{\ell(r)+P_1'(x)-\ell(x)}{x-r}
                     -\frac{P_1(x)-P_1(r)}{(x-r)^2}.
$$
This is affine. The first chart gives (3). In the second, coefficients $(a,b)$ become $(-b,-a)$ since $dx/Y_x=-p\,dp/Y$. This gives (4). The [symbolic replay](cyclic_prym_wave_nine.py) checks both identities.

## Actual algebraic motions

Here is a family in the direct chart. Take
$$
      \rho^2=I-1/3,\qquad B=(J-I/3+2/27)/\rho^3,\qquad
      r=\frac{1}{\rho v-1/3}
$$
for **any** algebraic function $v$ with $v_z\ne0$, away from the branch points. Let $g$ be algebraic over $\mathbb C(B,v)$ and choose a sixth root $Y_r$ at the point. Set
$$
      d=0,\qquad e=Y_r \rho^{-5} v_z\, g,\qquad
      C=-e\,\frac{(2/3-2I)v_I+(I/3-3J)v_J}{v_z}.
$$
These solve (5) and produce $(-11e/18,0)$. In fact $R$ is $-e\rho\partial_\rho$ at fixed $B,v$, which gives the first equation. The second means $\operatorname{div}(R/Y_r)=0$ by the first. It holds since
$$
                \iota_{R/Y_r}\Omega=-2g\,dB\wedge dv .                              \tag{7}
$$
This is the residue of (6) at the chosen sheet. For example take $g=1/\sqrt{H(B,v)}$ with $H$ the dehomogenization of a smooth plane form of degree 28. The double plane has canonical bundle pulled back from $\mathcal O(11)$ by the double cover formula. Thus (7) is a nonzero holomorphic two-form there, given by the degree-eleven power of the homogenizing coordinate in the canonical system. It remains holomorphic on a resolution of the pullback. It is nonexact in the corresponding three-dimensional field by injectivity on holomorphic forms on passage to an open, as in the [wedge proof](cyclic-prym-wedge.md#necessity-and-arbitrary-poles). This assertion is on the extended field. A trace to the specific protected character can vanish. We do not know a choice with a nonzero supported image there.

## Prescribing the protected output locally

For a single direct pole (3) prescribes
$$
          d=-6G/5,\qquad e=-18F/11+4Id/(11J)-3rd .
$$
Thus (5) is a determined first-order system in $r,C$,
$$
       r_z=(P_1(r)-A_1r_I-B_1r_J)/C,\qquad
       C_z=\ell(r)-\partial_I A_1-\partial_J B_1 .                                  \tag{8}
$$
On the right use the indicated functions of $r$ with their total $I,J$ derivatives. In particular neither right side uses a $z$ derivative of either unknown.

Take initial functions $r=1$ and $C=S|_{\xi=0}$ on the slice through either lift with $z$ fixed at its indicated value. The table gives $r_z\ne0$ there. This proves local holomorphic solvability with genuine motion by the Cauchy–Kowalevskaya theorem, and the formal coefficients are obtained by successive divisions by positive integers. The calculation does not control algebraicity of that solution. One can also vary the initial functions or split the output before solving. The freedom to use (7) and [nine prescribed graphs](cyclic-prym-wave-nine.md) gives particular algebraic changes of the right side to use in this search.

## Why moving poles suffice

We prove necessity for any $F,G\in K$. Project a field primitive for (2) to the character of $1/Y$. At a finite nonbranch pole on the curve let $\sigma$ be its residue two-form on $K$, using the coefficient of $d(p-r)/(p-r)$ with this logarithmic differential first. Higher poles are allowed. The derivative of the primitive has zero residue, so $d\sigma=0$, as is also seen by differentiating in the local variable $p-r$. Relative residues of the three components with one fiber differential give exactly this two-form. At a branch, inertia is nontrivial and the character is faithful, so these residues vanish. This includes infinity.

### Moving off stationary positions

If $r_z=0$, both $r$ and the chosen $Y_r$ are algebraic over $\mathbb C(I,J)$. Indeed partial differentiation in $z$ extends uniquely through algebraic extensions, and a further transcendental constant would contradict transcendence degree one over the algebraic closure of this two-variable field. The function
$$
              h=\frac{\sum_{j=0}^5 Y^j Y_r^{5-j}}{p-r}
$$
has a simple pole at this point, is regular at the other five points over $r$ and has no further finite poles. Add a multiple of the **closed** form $\sigma\wedge d\log(h-z)$, projecting to the same character. This cancels the chosen residue and its five translates. Indeed the unprojected residue there is $-\sigma$ with none on the other sheets, so use multiplier six with the normalized projection. The zeros of $h-z$ are nonbranch, simple, and their $p$ coordinates have nonzero $z$ derivative. Here $z$ is transcendental over the coefficient field of the nonconstant function $h$ on the curve, so it avoids the critical values and the images of the finitely many branch points. Differentiate $h=z$ at a zero. This operation therefore uses only moving positions for replacements.

### Adjusting the residue at a moving position

In the direct chart the first two parameters $e,d$ give arbitrary $(A_1,B_1)$ since their determinant is
$$
                   \Delta/(3J),\qquad
                \Delta=4I^3-I^2-18IJ+27J^2+4J .
$$
Define $\psi_I(x),\psi_J(x)$ by $P_1(x)=\psi_I(x)A_1+\psi_J(x)B_1$. Put
$$
       \vartheta=dr-\psi_I(r)dI-\psi_J(r)dJ .
$$
The curvature identity of the [nine-graph calculation](cyclic-prym-wave-nine.md#the-contact-calculation) gives
$$
          \vartheta\wedge d\vartheta
             =-\frac{r Q(r)}{\Delta}\,dI\wedge dJ\wedge dr\ne0 .
$$
Replace $\sigma$ by
$$
           \sigma'=\sigma-d(h\vartheta),\qquad
           h=\frac{\vartheta\wedge\sigma}{\vartheta\wedge d\vartheta}.
$$
This is closed and satisfies $\vartheta\wedge\sigma'=0$. Such a change by an exact form is allowed. For any base one-form $\tau$ subtract the exact three-form
$$
                   d\left(\tau\wedge\frac{Y_r}{Y}d\log(p-r)\right).
$$
This subtracts $d\tau$ at the point, the corresponding character multiples at its translates and introduces no other nonbranch pole. Take $\tau=h\vartheta$.

Now define $R$ by $\iota_R\Omega=Y_r\sigma'$. Choose $e,d$ from its $I,J$ components. The condition $\vartheta\wedge\sigma'=0$ gives the first equation of (5), and closedness of $\sigma'$ gives the second since $R(Y_r)/Y_r=\ell(r)$. Thus (6) realizes precisely these residues. Subtract one such primitive per orbit. The resulting derivative is still of type (2), with the outputs subtracted, and the remaining primitive has **zero relative residues**. The [nine-graph lemma](cyclic-prym-wave-nine.md) realizes its entire output by (3) and (4) with prescribed moving graphs. This proves necessity.

## Replay

~~~sh
d=research/cyclic-triple-residual
for t in reflection moving nine; do
    python3 -B "$d/cyclic_prym_wave_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect the two rows above and a nonzero rational minor of size 17. The equivalence, residue arguments and analytic existence statement are mathematical proofs for review.
