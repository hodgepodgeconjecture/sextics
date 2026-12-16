# A necessary change to the first-order Fermat lift

**Result for review.** Keep the [moving graph](cyclic-prym-moving.md) $e_\xi=e_\infty-e_N$ and the leading two-form $2\sigma$ there. The explicit first-order choice (3) in that note **does not extend regularly through second order** on the charts specified here. A closed lift with a different first-order term must change one particular component involving the shape curve. Its row has just two coefficients over the remaining base. We describe the component and its basis below.

The issue is regularity. There is a closed lift to every order on the dense chart. Correcting it along the sextic ramification forces a third-order pole elsewhere if its first-order term stays fixed. This calculation does not exclude a different lift, a different leading term, or a construction on the single protected member. The proof and [replay](cyclic_prym_second.py) were prepared with OpenAI Codex assistance.

## The variables and the charts

Use $C^6+B^6=1$ for the shape curve $\Sigma$ and
$$
 \begin{aligned}
 n&=\pi^6,\quad c=\pi C,\quad d=\pi B,\qquad
 D=p^2-4p^3-4n+18pn-27n^2,\quad z^6=D,\\
 f&=(9n-p)/z^5,\qquad g=2(1-3p)/z^5,\qquad
 3\eta_0=f\,dp+g\,dn,\\
 K(r)&=(r^3+r^2)\pi^2 CB+r\pi^3 B^3,\qquad L(r)=r^3+r\pi B+\pi^2 CB .
 \end{aligned}
$$
Here $\eta_0$ is the differential of $e_0$. Use the [two elliptic points](cyclic-prym-moving.md#two-elliptic-points-and-a-fermat-curve) $e_\infty=(U,V)$ and $e_N$, and write $\eta_\infty=dU/V$. Set $a=-x_E(e_\xi)^3/y_E(e_\xi)^2$. The family, with moving coordinate $\widehat r$, is
$$
        p=\widehat r^6+H,\qquad H=\alpha K(\widehat r)+\alpha^2 a L(\widehat r)^2 .
$$
On the central fiber write $r=\widehat r|_{\alpha=0}$, so $p=r^6$. We work with the equations themselves near this fiber. All differentials keep $\alpha$ fixed.

View the central surface $S$ of $(r,\pi,z)$ as fibered over $e_\infty$. Use
$$
       X=\frac p{\pi^2 z},\quad Y=\frac{3\pi^2}{z},\quad
       N=X^3-3UX+V,\quad M=X^2-U .
$$
Then $Y^3=N,\ M=3\pi^2/z^2$ and
$$
                 r^6=\frac{XN}{3M^2},\qquad
                 \pi^6=\frac{N^2}{27M^3},\qquad z=\frac{N}{3\pi^2 M^2}.       \tag{1}
$$
These identities follow by substitution in both directions. Work over a general elliptic point and a general shape point unless a different divisor is specified. The cover of the $X$-line in (1) has group $\mu_6^2$, by the order one of $r^6$ at zero and the relatively prime orders $2,-3$ of $\pi^6$ at the roots of $N,M$. Write $(i,j)$ for the powers of the rotations of $r,\pi$ with $X,U,V$ fixed. The latter rotation acts on $z$ by exponent $-2$. A second pair $(b,c_0)$ denotes the independent rotations of $C,B$ on $\Sigma$. These labels refer only to the central product.

The following regularity conditions for a lift refer to ordinary differential forms on smooth charts, including coefficients in the direction of the elliptic base. Work through $\alpha^2$, i.e. modulo $\alpha^3$.

* At all points of the smooth generic curve (1) except those over $X=0$, keep $p,\pi,z$ fixed and solve for $\widehat r/r$ near one. This is an étale chart. At the roots of $N$ the orders of $r,\pi,z$ are $1,2,2$, and at roots of $M$ they are $-2,-3,-6$. Thus $K(rq)/r^6,L(rq)/r^3$ are regular for $q$ near one. At $X=\infty$ both $r,\pi$ are units. One uses local parameters on the normalized curve, allowing the base to vary.
* Over $X=0$ take $\widehat r$, the elliptic base and the shape as coordinates. Use the implicit equation for $X$ since $p$ has a simple zero in $X$, and the other parameters in (1) are units there except $r$.
* Also require regularity at the generic point of $\pi=0$ for $r$ general and $z$ a unit. Here $\widehat r,\pi$ and the shape work as coordinates. In fact $e_\infty$ extends to the origin of the elliptic curve by the functions $U/V,1/V$, and $a$ is finite for general shape. One may equivalently keep $p,\pi,z$ fixed in this chart.

For a closed two-form $\theta$ on these charts with central value $2\sigma$, define $\Psi$ by taking the first-order difference
$$
 \theta-\Theta=\alpha\Psi\bmod\alpha^2,\qquad
 \Theta=d\widehat r\wedge\left(\pi^4 g\,d\pi+\frac f6\,d(H/\pi)\right)
       =\frac{d\widehat r\wedge\eta_0}{2\pi}
                     -\frac{H f}{6\pi^2}\,d\widehat r\wedge d\pi .          \tag{2}
$$
The difference at this order is intrinsic on the central fiber. We will prove that
$$
     \boxed{\quad \Psi_{(3,5),(1,1)}
               \text{ has a nonzero component with one shape differential.}\quad}     \tag{3}
$$
Thus $\Psi=0$ cannot work. No extension over the omitted compactification strata is assumed in proving this necessary condition.

## Formal closing and a rational correction

First, on the dense chart define the series
$$
       I=\sum_{j\ge1}\frac{(-1)^{j-1} H^j}{j!}\,\partial_p^{\,j-1} f
$$
using the derivative at fixed $n$, with $z^6=D$. It is the formal integral from $\widehat r^6$ to $p$. Replacing $Hf$ by $I$ in (2) gives a closed two-form. Indeed $f_n=g_p$, and termwise differentiation gives
$$
       dI= f\,dp+g\,dn-(f\,dp+g\,dn)|_{p=\widehat r^6}
$$
where the last term means pullback on the nearby branch of the root. Thus the resulting form is $d\widehat r$ wedged with the central one-form at $\widehat r$ plus $d(I/(6\pi))$ inside that wedge. This proves formal closedness. A rational antiderivative in $p$ at fixed $n$ would require exactness of $f\,dp$ on the curve of $z$, impossible since it pulls back a nonzero holomorphic elliptic differential up to a constant. The formal integral does not furnish a rational primitive.

Through second order use the closed expression
$$
     \Theta_2=\Theta+\frac{H^2 f_p}{12\pi^2}d\widehat r\wedge d\pi
                          -\alpha^2 d\mu,\qquad
     \mu=-\frac{2K^2(p^2-3n)}{72\pi^7 z^5}\,dr,                         \tag{4}
$$
where $K=K(r)$ and only the central value of $\mu$ is needed. To explain the correction, the following identities hold on $S$.
$$
 \begin{aligned}
 \Lambda&=\frac{-2X\,dX+(V+UX-X^3)\eta_\infty}{N}
       =-\frac{dM+XM\eta_\infty}{N}
       =\eta_\infty+\frac{2p}{3\pi^4}\eta_0 ,\\
 \mu&=\frac{K^2}{72\pi^2r^5}
             \left(f\,d\pi+\frac{3}{2\pi}\Lambda\right).               \tag{5}
 \end{aligned}
$$
For instance these follow from (1) and the [elliptic differential matrix](cyclic-prym-elliptic.md#the-fourfold-and-its-differential).

At fixed $p,\pi,z$ write
$$
     \widehat r=r+\alpha R+\alpha^2 R_2,\qquad R=-K/(6r^5).
$$
Here $R/r,R_2/r$ are regular away from $X=0$ on the generic curve by the unit calculation above. Let a subscript $C$ denote the shape derivative at fixed central surface point. Contract the coefficient of $\alpha^2$ in (4) with $\partial_C$. The result is
$$
            (R_2)_C\,\frac{\eta_0}{2\pi}
                      -\frac{K K_C}{24\pi^3r^5}\Lambda .             \tag{6}
$$
Indeed the term $KK_C f\,d\pi/(36\pi^2r^5)$ from (2) cancels by (5). The $f_p$ correction in (4) has no shape differential at this order.

Expression (6) is regular on the generic curve away from $X=0$ as an **absolute one-form on the surface**, with the shape serving as coefficient. At a root of $M$, the coefficient of $\Lambda$ has pole order at most five and $\Lambda$ vanishes to order at least five by the $dM$ formula. At a root of $N$, $\eta_0$ has order at least one since the local parameter of $e_0$ has order two. Thus $\Lambda$ has at worst a simple pole by the last formula in (5), and its coefficient vanishes. At infinity in $X$ both elliptic differentials are regular and $p,\pi$ are units. Over $X=0$ use (4) directly in the $\widehat r$ chart, where it is regular.

Also $\Theta$ through first order is regular on all these charts. For the first chart the new terms are $dR\wedge\eta_0/(2\pi)$ and $-K f\,dr\wedge d\pi/(6\pi^2)$. At $N=0$ with local parameter $t$, both $R$ and the parameter of $e_0$ are of orders at least one and two respectively, so the first wedge before division has order at least two. The second uses $\operatorname{ord}(f)\ge-4$ and $\operatorname{ord}(dr\wedge d\pi)\ge2$. At $M=0$ the same terms are regular using $\operatorname{ord}(f)\ge12$ and $\operatorname{ord}(dr\wedge d\pi)\ge-6$. At $X=\infty$ with $t=1/X$, $p-1/3,n-1/27=O(t^2)$ and $z$ has order one. Hence $f$ has at worst a triple pole while $dr\wedge d\pi$ vanishes to order at least three. In the chart $\pi=0$ use $K=O(\pi^2)$ in (2).

## Absolute one-forms along the generic curve

For a one-form on $S$ to be regular along the complete generic curve of (1), both the curve and base coefficients must be regular in a local system of parameters. We impose no conditions in this step on poles over special points of the elliptic base. Shape coefficients are allowed. For a character $(i,j)$ write the form as
$$
             r^{i-6}\pi^j\big(A(X)dX+B_*(X)\eta_\infty\big)             \tag{7}
$$
with $A,B_*$ rational in $X$ over the function field of the base and shape. We need just four characters, each with $0<i<6$.

Over $X=0$ the factor has order $i-6$ and $dX$ order five. Thus $A$ is regular there and $B_*(0)=0$. Elsewhere, except at roots of $N,M$, both coefficients are regular at finite $X$. At infinity $A=O(X^{-2})$ and $B_*=O(1)$. At a simple root of $P=N,M$ let $w$ be the order of the prefactor in (7) upstairs. They are respectively
$$
               w_N=i-6+2j,\qquad w_M=-2(i-6)-3j.
$$
Write $P_g=V P_U+6U^2 P_V$, so $dP=P_XdX+P_g\eta_\infty$. At such a root $P_X$ is a unit and $dP$ has order five in a sheet parameter. Thus the respective allowed pole orders downstairs for $A,\ B_*-A P_g/P_X$ are
$$
                   \left\lfloor\frac{w+5}6\right\rfloor,\qquad
                   \left\lfloor\frac w6\right\rfloor.
$$
Negative bounds require zeros. This follows by using the coordinates $t$ and an elliptic parameter with $P=t^6$ étale locally, including a unit change if needed.

* For $(5,1)$ the orders are $1,-1$. Consequently $A=a/N,\ B_*=b/N$ with $\deg a\le1,\deg b\le3$. There are six linear conditions on six coefficients,
$$
           b(0)=0,\qquad bP_X-aP_g\equiv0\bmod P\quad(P=N,M).
$$
The determinant up to sign is $27V(4U^3-V^2)^2$, nonzero since $4U^3-V^2=27$.
* For $(2,5)$ and $(4,4)$ the orders are $(6,-7)$ and $(6,-8)$. The bounds force $A$ divisible by $M$ with at most a simple denominator $N$, so $A=0$ by the decay at infinity. Now $B_*$ needs a double zero at both roots of $M$ and has at most the denominator $N$, again impossible unless zero.
* For $(3,5)$ the orders are $7,-9$. Thus $A=Ma/N^2,\ B_*=Mb/N^2$ with $\deg a\le2,\deg b\le4$. The six conditions are again $b(0)=0$ and the two congruences above. They have rank six, since the preceding nonsingular six columns are present. This gives the promised two coefficients. One can freely prescribe $[X^2]a,[X^4]b$ and solve for the rest.

## The forced pole

Use the fixed $p,\pi,z$ chart to define the second difference on the central product by
$$
                 \theta-\Theta_2=\alpha\Psi+\alpha^2\Omega .
$$
First suppose $\Psi=0$. Then the second difference is intrinsic. Its contraction with the shape derivative is regular as an absolute one-form along the generic curve by (6) and the $\widehat r$ chart at zero. Thus by (7) its $(5,1)$ part vanishes.

But examine the $\pi=0$ chart. There, at fixed $\widehat r,\pi$, the shape contraction of the second coefficient of (2) has at most a simple pole since $z$ is a unit and $H$ regular. The $f_p$ term in (4) has no shape contraction at this order. In $-d\mu$ the term of character $(5,1)$ and shape character $(2,2)$ is the derivative of
$$
                \frac{r^4(CB)^2(p^2-3n)}{36\pi^3 z^5}\,dr .            \tag{8}
$$
Indeed in $K^2$ it comes from $(r^2\pi^2CB)^2$. Its mixed part has an actual third-order pole, since $d(CB)^2\ne0$ and $p=r^6$ is a unit there. Hence no regular $\theta$ can have the prescribed first-order term.

For the general case suppose the component in (3) has no shape differential. The first difference $\Psi$ is closed and regular along the generic curve. A component of $\Psi$ with no shape differential is constant in the shape by closedness and hence has trivial shape character. In particular the specified component in (3) must vanish. The same reasoning applies to all components with nontrivial shape character in the surface characters $(2,5),(4,4)$, since their mixed parts vanish by (7). Here one can project the full mixed form before contracting, or use the invariant derivation $C\partial_C$ on the shape.

Away from $X=0$, contraction of $\Omega$ with this derivation is still regular along the generic curve by (6). At zero pass from the chart using $\widehat r$ and the elliptic and shape coordinates to the one keeping $p,\pi,z$ fixed. The possible additional term in $\Omega$ from the first difference is the Lie derivative of $\Psi$ by the first chart displacement
$$
                      -\frac{K}{6r^5}\,\partial_r ,
$$
where the elliptic base and shape are fixed in $\partial_r$. This is the first-order pullback formula on the overlap, using $\widehat r=r+\alpha R+O(\alpha^2)$. Since $X$ near zero is determined by $r^6$ and the base, the three summands of this vector field have the same characters as the three terms of $K$. To contribute to $((5,1),(2,2))$, the required characters of $\Psi$ are
$$
               ((2,5),(1,1)),\qquad ((3,5),(1,1)),\qquad
               ((4,4),(2,5)).
$$
All three have just been seen to vanish under the supposition. Thus in this component the mixed part of $\Omega$ is regular on the entire generic curve and must again vanish by (7). In the $\pi=0$ chart the coordinate change is regular, so the first difference contributes no poles there. Formula (8) gives the same contradiction. This proves (3).

The [further chart at shape infinity](cyclic-prym-infinity.md) obstructs even this freedom on the original graph. For an interpolation that changes this chart one can start with a row (7) in $(3,5)$ and shape character $(1,1)$ for the mixed form. It still has to satisfy closedness with the pure surface term, regularity over the special elliptic points and higher-order compatibility. This is a necessary condition for the specified Fermat deformation only.

## Replay

Run with Python 3.10 or later and SymPy from the repository root.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_moving.py"
python3 -B "$d/cyclic_prym_second.py"
~~~

The second script checks the change of variables, the differential identities used for the correction, the six conditions, the character shifts and the coefficient of the forced pole. Regularity and the extension argument require mathematical review.
