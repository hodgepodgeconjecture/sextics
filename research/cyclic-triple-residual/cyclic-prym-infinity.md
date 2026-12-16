# An obstruction from the limit at shape infinity

**Result for review.** The [moving Fermat graph](cyclic-prym-moving.md) $e_\xi=e_\infty-e_N$ gives a nonzero pairing against the dual test for $T^3x^2y$. No holomorphic two-form with **any nonzero value of this pairing** on the central product lifts even to first order with regularity on the charts below. Here we allow mixing with all the other holomorphic two-forms on the central product. This is stronger than the [second-order condition](cyclic-prym-second.md) but uses a further chart. No closedness assumption on the first-order coefficient is needed.

The same local obstruction holds for a graph deformation with the same first-order charts. The direct implication for a family requires those regularity hypotheses. In particular a smoothing of several branches together can change the charts. The argument does not settle the single protected member. The calculation and [replay](cyclic_prym_infinity.py) were prepared with OpenAI Codex assistance.

## The additional chart

Use the notation of the [second-order test](cyclic-prym-second.md#the-variables-and-the-charts). On the Fermat member take smooth projective models $S,\Sigma$ of the surface of $r,\pi,z$ and the shape curve, respectively. Use the first two charts of that test, with the whole smooth curve over a general $e_\infty=(U,V)$ and general shape. Now also take $C$ to infinity with $c=\pi C$ fixed and generic. Write
$$
       \epsilon=1/C=\pi/c,\quad \lambda=B/C,\quad
       \lambda^6=\epsilon^6-1,\qquad d=\lambda c .
$$
At $\pi=0$ let $r,z$ be units with $r$ general, so $z^6=p^2(1-4p)$ there. Both $e_\infty$ and $e_N$ tend to the origin of the elliptic curve by clearing their projective coordinates. Thus $a$ is regular since $-x_E^3/y_E^2$ is regular at the origin. One may keep $p,\pi,z$ fixed and use $r,c,\pi$ as local coordinates with $p=r^6$, solving for $\widehat r$ near $r$. All branches of $\lambda$ are included.

We test first-order regularity of a relative form on these smooth charts, keeping $\alpha$ fixed when differentiating. For a holomorphic form on a smooth projective model of the generic graph with the prescribed central leading value, this regularity is necessary. On a smooth chart the pullback is regular away from the central fiber in codimension one by properness, using the generic rational map and the valuative criterion. At the generic point of the indicated central component it is regular by the given expansion. A section of a locally free sheaf extends across codimension at least two on the chart. The test of the coefficient of $\alpha$ also applies after $\alpha=t^m$, using the coefficient of $t^m$, since changes of chart from the displayed family are constant up to order $m-1$.

## Which leading forms can interact

Use five exponents modulo six, in the order $r,\pi,z,C,B$, with all five rotations independent on the central product. Differentials count with the same exponents as their coordinates. Use the associated pullbacks on holomorphic forms, which are well defined birationally on smooth projective models. We need the following facts on $S$.

1. In weights $(1,5,1)$ the holomorphic two-forms are spanned by $\sigma$ of the [Fermat calculation](cyclic-prym-moving.md#the-fermat-pairing). In $(0,5,1)$ there are none.
2. There is no holomorphic one-form of weight $(2,4,1)$ or with trivial $z$ character.

Here are details. For $z$ character $j=1,2$ write a holomorphic two-form as
$$
                  h(r,\pi)\,\frac{dr\wedge d\pi}{z^{6-j}} .
$$
Then $h$ is polynomial. It has no finite poles away from the branch, and at a general branch point the differential numerator vanishes to order five while $z$ is a parameter. A pole in $h$ there would cost at least six orders. The branch polynomial is squarefree by the simple discriminant locus on the torus and the absence of coordinate factors. With weights $2,3$ for $r,\pi$ the weighted degree of $h$ is at most $6(6-j)-6$. Indeed at a general point at infinity substitute $r=t^{-2},\ \pi=s t^{-3}$, with $z$ of order $-6$ and $dr\wedge d\pi$ of order $-6$. This valuation can be tested after finite extension.

For $j=1$ the numerator must also vanish at $r^6=1/3,\ \pi^6=1/27$. At that cusp take $1-3p=z^2 u,\ 2-9p+27n=z^3 v$ with $4u^3-v^2=27$. The two left sides are local coordinates in the $r,\pi$ plane. Their differential wedge has order four at a general point of $z=0$ on this model. Thus a nonvanishing numerator would give a pole. The possible numerators in the two weights in part 1 are $\pi^4$ times a linear polynomial in $r^6$, and $r^5\pi^4$ times a constant. The cusp condition and the holomorphicity of $\sigma$ prove part 1.

A $z$-invariant one-form descends by trace to a holomorphic one-form on a rational surface, hence is zero. For a holomorphic $\gamma$ of weight $(2,4,1)$, wedge with $\eta_0$ and $\eta_\infty$, of weights $(0,0,1),(0,2,1)$ respectively. The bounds for $j=2$ allow only the numerators $r\pi^3$ and $r\pi^5$ for the two wedges. Since
$$
                  \eta_0\wedge\eta_\infty=
                       \frac{4r^5\pi}{z^4}\,dr\wedge d\pi
$$
by the [elliptic differential calculation](cyclic-prym-elliptic.md#the-fourfold-and-its-differential), $\gamma$ is a constant linear combination of $\pi^4\eta_0/r^4,\ \pi^2\eta_\infty/r^4$. Their exterior derivatives have coefficients
$$
 8r^7\pi^3-24r\pi^9-16\pi^9/r^5,\qquad
 -8r^7\pi^3+24\pi^9/r^5
$$
in $dr\wedge d\pi/z^5$. They are independent. Holomorphic forms on a smooth projective variety are closed, proving part 2.

Let $\theta_0$ be a central holomorphic two-form with the stated nonzero pairing. In the integral against $\bar\sigma\wedge\bar\eta_N\wedge(\eta_\infty-\eta_N)$, a mixed term of $\theta_0$ would need a $z$-invariant one-form on $S$, impossible. Among pure surface terms only weight $(1,5,1)$ contributes by character orthogonality. Hence we can scale $\theta_0$ to have $(1,5,1,0,0)$ component $2\sigma$.

## Isolating a mixed one-form

Suppose $\theta$ is a first-order regular lift. Subtract $\Theta$ of [equation (2)](cyclic-prym-second.md#the-variables-and-the-charts) and let $\Psi$ be the coefficient of $\alpha$ in $\theta-\Theta$ at fixed $p,\pi,z$ and shape. Project it to the weight
$$
                                (3,1,1,1,1).                              \tag{1}
$$
We claim this projected coefficient is regular along the complete generic curve of $S$ over $e_\infty$, with the base differential included. Away from $X=0$ this follows from the chart and [first-order regularity](cyclic-prym-second.md#formal-closing-and-a-rational-correction). The five rotations preserve the charts or carry them to charts over other general elliptic and shape points.

At $X=0$ change to the $\widehat r$ chart at fixed elliptic base and shape. The change in the first coefficient is, up to sign, the Lie derivative of $\theta_0-2\sigma$ by
$$
                -\frac{K}{6r^5}\partial_r .
$$
Indeed $\widehat r=r-\alpha K/(6r^5)$ at first order, and $\partial_r$ here fixes the elliptic point and shape. The operator $r^{-5}\partial_r$ is invariant since the rotations act on the base too by fixed automorphisms. The three summands of $K$ therefore require the following respective weights of $\theta_0-2\sigma$ to reach (1),
$$
                  (0,5,1,0,0),\qquad(1,5,1,0,0),\qquad(2,4,1,1,4).
$$
The first two vanish by part 1 and the normalization, using that there is no holomorphic one-form on $\Sigma$ invariant under both rotations. The third vanishes by part 2, since a shape character other than the trivial one requires a mixed term. This proves the claim. In particular no equivariance of the deformed family under these five rotations has been assumed.

Write the mixed part of the projected coefficient as $\beta\wedge dC$. Under the two surface rotations fixing $e_\infty$ it has character $(3,5)$ since the second exponent becomes $1-2$ modulo six. The [absolute one-form calculation](cyclic-prym-second.md#absolute-one-forms-along-the-generic-curve) shows that it belongs to a two-dimensional space over $k=\mathbb C(E_\infty\times\Sigma)$.

## Solving for the two coefficients

In detail
$$
 \beta=r^{-3}\pi^5\frac{M}{N^2}
                 (A(X)dX+Xb(X)\eta_\infty),\qquad
                \deg A\le2,\quad\deg b\le3 ,
$$
with $XbP_X-A P_g=0\bmod P$ for $P=N,M$ in the notation of the absolute one-form calculation. The five remainder rows in increasing degree for $N$ then $M$, on the columns $A_1,A_2,b_1,b_2,b_3$, have determinant $-27UV^2(4U^3-V^2)^2$. Subscripts here denote coefficients.

Put
$$
 \Lambda=-\frac{dM+XM\eta_\infty}{N}
        =-\frac{(9n-p)\,dn+2(p^2-3n)\,dp}{9\pi^4 z^5}.
$$
A basis of the two dimensions is
$$
 \beta_d=\frac{r^3}{9\pi V}\Lambda,\qquad
 \beta_*=-\frac{(V-2UX)^2}{2X^2V}\beta_d-\frac{\pi^5}{6Ur^9}\eta_\infty .
$$
Indeed the first pair $(A,X b)$ is
$$
              \big(-2X^2/V,\ X(V+UX-X^3)/V\big).
$$
The second is this pair multiplied by $-(V-2UX)^2/(2X^2V)$ with $MN/(2UX)$ subtracted from its second entry. The apparent poles at zero cancel, the two divisibilities follow by substitution, and the constant coefficients $(A_0,b_0)$ are $(0,1)$ and $(1,-V/(2U))$ respectively.

## The contradiction at shape infinity

Write $\beta=Q\,dr+J\,d\pi$. In the new chart a regular two-form has coefficients $O(\pi)$ against $dr\wedge dC,d\pi\wedge dC$, by $dc=\pi\,dC+C\,d\pi$. The same holds after projecting in the fixed $p,\pi,z$ chart, since the rotations preserve the list of branches at issue. At first order there the selected mixed part of $\Theta$ is
$$
             \frac{r^2\pi^2(CB)'}{12r^5\pi}\eta_0\wedge dC .
$$
Indeed the mixed coefficient comes from $-R_C\eta_0/(2\pi)$, writing the shape differential last. Only the term $r^2\pi^2 CB$ in $K$ contributes, and the prime denotes differentiation along $\Sigma$ in $C$. Since $(CB)'=2\lambda C+O(C^{-5})$ and $\eta_0=2r^5 f\,dr+2\pi^5 g\,d\pi$, subtraction from the regular coefficient of $\theta$ requires
$$
             Q=\frac{p r^2 c\lambda}{3z^5}+O(\pi),\qquad
             J=O(\pi).                                                 \tag{2}
$$

On the other hand write $\beta=D_0\beta_d+H_0\beta_*$ with $D_0,H_0\in k$. The coefficients of the basis in these coordinates satisfy
$$
\begin{array}{c|cc}
    & dr & d\pi \\ \hline
 \beta_d & -2r^2\pi/(27z^2)+O(\pi^7) & O(\pi^6)\\
 \beta_* & O(\pi^{11}) & \pi^{10}z^3/(3r^9p^3)+O(\pi^{16}).
\end{array}
$$
For the second row use $V-2UX=N-XM=O(1)$ and $\partial_\pi U/V=-2\pi z/p+O(\pi^7)$. Solving this two-by-two system using (2) gives
$$
                 \left.\epsilon D_0\right|_{\epsilon=0}
                       =-\frac{9\lambda p}{2z^3} .                     \tag{3}
$$
This is impossible for a function in $k$. At the point of $E_\infty\times\Sigma$ in question use local parameters $t=2U/V,\epsilon$. The residue of $t/\epsilon^2$ is $c^2 z/p$, transcendental even over $\mathbb C(p,z)$ because $c$ is generic. Every nonzero rational function on this product is a quotient of two regular germs. In each germ the terms of lowest weight for weights $(2,1)$ have a nonzero evaluation after setting $t/\epsilon^2=c^2z/p$ and removing the common power of $\epsilon$. Therefore a finite nonzero residue of $\epsilon D_0$ must lie in $\mathbb C(c^2z/p)$. This field intersects $\mathbb C(p,z)$ only in the constants. The right side of (3) is nonconstant since $\lambda^6=-1$ and $(p/z^3)^2=1/(1-4p)$ on the boundary. This proves the obstruction.

## How the chart can fail

In the obstruction only the central pairing uses the precise elliptic difference. The first-order comparison uses $K$ and regularity in the chosen charts. If one changes the graph equation to
$$
                          e_\xi=T+e_\infty-e_N
$$
for a nonzero two-torsion point $T$, the central pairing is unchanged. But $e_\xi$ now tends to $T$ at shape infinity, so $a$ has a pole. One must analyze a different chart there. This gives a concrete way to change the calculation, without any implication of a successful lift.

## Replay

From the repository root run with Python 3.10 or later and SymPy.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_second.py"
python3 -B "$d/cyclic_prym_infinity.py"
~~~

The checks include the monomial bounds and derivative numerators, the two basis pairs, both leading coefficients and the limiting elliptic parameter. The geometry and the character argument require mathematical review.
