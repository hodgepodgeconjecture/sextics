# A nonzero moving graph at Fermat

**Construction for review.** On the [original line](cyclic-prym-line.md) write $\alpha$ for the deformation coefficient. At $\alpha=0$ a graph moving in the elliptic target gives a nonzero value of the [total Gysin map](cyclic-prym-total.md#two-ways-to-use-the-test). It detects the $T^3x^2y$ direction. Six such graphs also have an explicit matching of holomorphic two-forms on a chart of the adjacent component at each of the three poles of $a$. A smoothing carrying these classes has not been constructed. Neither the nonzero pairing on this special fiber nor the matching proves nonvanishing for generic $\alpha$.

In particular there is no new protected certificate or Lean proof here. The [replay](cyclic_prym_moving.py) checks the elliptic identities. The period and Gysin arguments are mathematical proofs for review.

## Two elliptic points and a Fermat curve

Use the variables of the [original line](cyclic-prym-line.md). Write
$$
 L_*=r^3+rd+cd,\qquad M_*=r^3cd+r^2cd+rd^3,\qquad
 \ell=\alpha L_*,\quad p=r^6+\alpha M_*+a\ell^2,\quad n=c^6+d^6,
$$
$$
 D=p^2-4p^3-4n+18pn-27n^2,\qquad z^6=D,\qquad \xi^6=a^2(a+1/4).
$$
Take the spatial cover $\pi^6=n$, $c=\pi C,d=\pi B$. The fixed Fermat curve is $\mathcal F\colon C^6+B^6=1$, with holomorphic differential $\omega=dC/B^5$. Here $\pi$ is a function, distinct from the curve projection used in the total test.

On the elliptic curve $E\colon 4x_E^3-y_E^2=27$ put $\eta=dx_E/y_E$. The automorphism $[\zeta]$ acts by $(\zeta^{-2}x_E,\zeta^{-3}y_E)$ for a primitive sixth root $\zeta$. Use the two points
$$
 e_0=\left(\frac{1-3p}{z^2},\frac{2-9p+27n}{z^3}\right),\qquad
 e_\infty=\left(\frac{p^2-3n}{\pi^4 z^2},
                 \frac{2p^3-9np+27n^2}{\pi^6 z^3}\right).
$$
They are the two ends of the binary cubic $1+s+ps^2+ns^3$, with a choice of sign at infinity. There are two further points
$$
 e_N=(b_1 B^2,b_2 C^3),\qquad
 e_\xi=\left(\frac{-9a}{\kappa^2\xi^2},\frac{27a}{\kappa^3\xi^3}\right),
 \qquad b_1^3=27/4,\quad b_2^2=-27,\quad\kappa^6=-108.
$$
Thus $\eta_N=e_N^*\eta=(-2b_1/b_2)C^2B\,\omega$. The last point identifies the compact curve of $\xi$ with $E$, since $\xi=-3x_E/(\kappa y_E)$ there and $a=-x_E^3/y_E^2$. This uses the same elliptic model as the [four-factor coordinates](cyclic-prym-elliptic.md), with an independent choice of constants. Write $\eta_\xi=e_\xi^*\eta$, $x_\xi=x_E(e_\xi)$.

## The Fermat pairing

At $\alpha=0$ one has $p=r^6$. Take a smooth projective model $S$ of the surface
$$
                z^6=D(r^6,\pi^6)
$$
with coordinates $r,\pi,z$. The $z$-cover is geometrically integral since $D$ has simple zeros on the torus. For example the cubic discriminant in $p,n$ has simple zeros there, and taking the sixth powers in $r,\pi$ is étale on the torus. The spatial threefold has a generically finite cover by $S\times\mathcal F$.

The first-layer auxiliary symbol $\lambda=[R^3x^2y]$ on the constant sextic $W_0$ has nonzero image under the compact curve trace $\Phi$ of the [boundary calculation](cyclic-prym-boundary.md#a-nonzero-top-form-calculation). Indeed the trace formula uses $g(s)=c^2d\,s$ and gives a nonzero constant times
$$
       c^2d(1-3r^6)\,dr\wedge dc\wedge dd/z^5 .
$$
Since $dc\wedge dd=-\pi\,d\pi\wedge\omega$, its pullback to $S\times\mathcal F$ is a nonzero constant times $\sigma\wedge\eta_N$, where
$$
 \sigma=\pi^4(1-3r^6)\,\frac{dr\wedge d\pi}{z^5}
       =\frac1{12r^5}\,e_\infty^*\eta\wedge d(\pi^3).                       \tag{1}
$$
For the last equality differentiate $e_\infty$ at fixed $\pi$. The coefficient of $dp$ in $e_\infty^*\eta$ is $2\pi^2(1-3p)/(3z^5)$. In particular $\sigma\wedge e_\infty^*\eta=0$.

The trace calculation applies on this special smooth member, without any assertion about specialization of compactifications. One closes and resolves the curve graph on the special member itself. It gives a holomorphic three-form on the smooth projective spatial model by the compact correspondence. Pullback to $S\times\mathcal F$ is holomorphic, using resolution of the rational map and birational invariance of holomorphic forms. Thus $\sigma$ in (1) is a nonzero holomorphic two-form on $S$, as can also be seen by contraction at a fixed point of $\mathcal F$ where $\eta_N\ne0$.

For $0\le j<6$ take the moving graph
$$
                         e_\xi=[\zeta^j] (e_\infty-e_N) ,                 \tag{2}
$$
and the form $\sigma_j=\zeta^{-j}\sigma$ on that graph. The graph is birational to $S\times\mathcal F$. Use smooth projective resolutions wherever necessary. Map to the total space by forgetting $\pi$ and use pushforward of the class on the graph, which is proper after taking these models.

Take the dual test in [equation (5)](cyclic-prym-total.md#two-ways-to-use-the-test) with the compactly supported class represented on the product by $\bar\lambda$ times a compactly supported lift of $\eta_\xi$ on the open base curve. Such a lift exists by the long exact sequence for deleting finitely many points. The character is the required inverse one, using a character projection on the lift. Since the curve correspondence here is constant in $\xi$, its image on the compact model is the conjugate spatial trace times $\eta_\xi$, up to sign. More explicitly, one may first take the proper graph product over the full elliptic base and restrict it over the open base. Pullback and extension of the compactly supported lift on any projective graph model recover the pullback of $\eta_\xi$ there by proper base change.

Pulling the pairing back to (2) therefore gives, up to a common nonzero constant,
$$
\begin{aligned}
 \int_{S\times\mathcal F}
     \zeta^{-j}\sigma\wedge\bar\sigma\wedge\bar\eta_N
                           \wedge\zeta^j(e_\infty^*\eta-\eta_N)
  &=\pm\int_S\sigma\wedge\bar\sigma\,
                           \int_{\mathcal F}\eta_N\wedge\bar\eta_N\\
  &\ne0 .
\end{aligned}
$$
This uses (1) and positivity on the two nonzero holomorphic top forms. The projection formula gives a nonzero total Gysin value individually and for the sum of the six graphs. The dual test already selects the required $z,\xi$ characters. A finite cover or resolution in the incidence presents no problem here. The map of each graph onto its divisorial image is generically finite because adjoining $\pi$ is finite on the chosen open. A pushforward of the form to a resolution of that image gives the same pairing.

This computation uses only the stated maps and the explicit dual class at Fermat. The rank-186 identification of the generic total test is not needed at this special fiber. In particular one must not change variables from $a$ to $p$ by dividing by $\ell^2$ at $\alpha=0$.

## A first-order deformation on the graph chart

On an open avoiding the poles of $a$, keep the equation (2) with
$e_\infty$ evaluated at the new $p$. For the following calculation we can
even vary (2) if the new $a$ stays regular there. Put $H=p-r^6$,
$$
 K=(r^3+r^2)\pi^2 CB+r\pi^3B^3,\qquad
 f=(9n-p)/z^5,\quad g=2(1-3p)/z^5 .
$$
In particular $H=\alpha K$ modulo $\alpha^2$. Use differentials relative to
the coefficient $\alpha$. If $p,n$ are taken as independent variables,
the point $e_0$ gives
$$
 3e_0^*\eta=f\,dp+g\,dn,\qquad f_n=g_p.
$$
A two-form to first order is given by
$$
 \Theta=dr\wedge\left(\pi^4 g\,d\pi+\frac{f}{6}\,d(H/\pi)\right)
       =\frac{dr\wedge e_0^*\eta}{2\pi}
              -\frac{H f}{6\pi^2}\,dr\wedge d\pi .                    \tag{3}
$$
On the open $\pi z\ne0$, identify the first-order deformation with the
central chart in $r,\pi,C,B$ by lifting $z$ to
$z(1+\alpha K D_p/(6D))$, with the correction evaluated at $p=r^6$.
The graph equation determines $e_\xi$ uniquely to first order because
$a$ enters $p$ only at order two. In these coordinates
$$
 \Theta=2\sigma+\alpha\,dr\wedge
                d\left(\frac{K f|_{p=r^6}}{6\pi}\right)
                   \pmod{\alpha^2}.
$$
Indeed $df|_{p=r^6}=6\pi^5 f_n\,d\pi$ modulo $dr$, so the first-order
term is exact on this open. The expression on the right in (3) is also
regular to first order at the generic points of the smooth branch
$D=0$ for $\pi\ne0$. There $e_0$ extends by the homogeneous coordinates
$[(1-3p)z:2-9p+27n:z^3]$, and the second term already carries $\alpha$.
On the central smooth branch $dr\wedge d\pi/z^5$ is regular by
$6z^5dz=dD$.

At all orders (3) gives the exact differential identity
$$
 d\Theta=\frac{H f_p}{6\pi^2}\,dr\wedge dp\wedge d\pi .
$$
Thus the first nonzero term in this differential is
$\alpha^2 K(f_p|_{p=r^6})\,dr\wedge dK\wedge d\pi/(6\pi^2)$,
independent of the choice of $a$ regular in $\alpha$.
The [test at shape infinity](cyclic-prym-infinity.md) treats arbitrary first-order lifts of a contributing form when the graph is unchanged. This displayed differential is the residual term of this particular expression. It does not
rule out correction by other forms. The calculation has not established
regularity at all compactification divisors even at order one. A
[second-order calculation](cyclic-prym-second.md) shows why the choice of
the first-order term matters.

## Matching the forms at the poles of a

One has $a=-x_\xi^3/y_E(e_\xi)^2$. Its three poles on $E$ occur at the nonzero points $T$ of order two. Work near one of them and use the chart with $\beta=\alpha\sqrt{-x_\xi^3}/y_E(e_\xi)$. Choose the square root locally or étale locally. Then $a\alpha^2=\beta^2$ and the adjacent component at $e_\xi=T$ in this chart has
$$
                     p=r^6+\beta^2 L_*^2 .
$$
On a cover put $r_0^6=p$, $t=r/r_0$, $v=\beta L_*/r_0^3$. This gives
$$
          t^6+v^2=1,\qquad P_T(t,v)=(x_E(T)t^2,\ b_2 v)\in E .
$$
Use the neighboring incidence
$$
                     e_N=e_\infty+P_T(t,v) .                           \tag{4}
$$
It has a form pulled from $S$ with $r_0$ in place of $r$. Indeed one can start with that copy of $S$ and the curve in $t,v$, adjoin any Fermat point over the sum in (4), then set $r=t r_0$ and $\beta=v r_0^3/L_*$. These formulas are on the dense chart with nonzero denominators.

At $\beta=0$ take $t=\zeta^j$, $v=0$. Then $P_T=[\zeta^{-j}]T=-[\zeta^{-j}]T$. The graph equation (4) agrees with (2) at $T$. Also $r_0=\zeta^{-j}r$ so the pullback of the form in (1) agrees exactly with $\sigma_j$. This holds for all six marked points over each of the three poles. The matching is on the displayed charts. It does not assert compatibility at all compactification strata or imply an algebraic smoothing of the cycles.

### A test of interpolation

Let $Q=e_N-e_\infty$. A possible interpolation on the same root cover $r_0^6=p$ is
$$
 x_E(Q)=x_\xi U/r_0^2,\qquad y_E(Q)=-y_E(e_\xi)V/r_0^3 .
$$
The necessary elliptic identity becomes $V^2+4aU^3=(4a+1)p$. To recover just the matched central graphs one would like $U\to r^2$, $V\to r^3$. There is an exact solution after adjoining roots,
$$
             V=\sqrt m+2a\ell,\qquad U^3=(\sqrt m-\ell/2)^2,
             \qquad m=r^6+\alpha M_* .
$$
Taking all signs and cube roots introduces extra central graphs. At fixed $r_0/r$ the six choices rotate the target by all sixth roots. With the same form on them the six dual integrals sum to zero. A formal choice of one sector near $\alpha=0$ does not supply an algebraic component over the generic line. Furthermore a form pulled solely from the fixed surface $S$ on a generic incidence cannot by itself give the desired variation, by [absolute simplicity](cyclic-prym-line.md). A positive deformation must also address the source of the varying two-forms.

## Two cubic frames for calculations away from Fermat

For independent $p,n$ there is a finite chart using $A^3+B_0^3=A'^3+B'^3=1$. Here $B_0,B'$ are unrelated to the Fermat sextic coordinate $B$. Set
$$
 L=A^2 A'+B_0^2 B',\qquad M=A A'^2+B_0 B'^2,\qquad e=AB'-A'B_0 .
$$
The representation
$$
 1+s+ps^2+ns^3=(A+\pi^2A's)^3+(B_0+\pi^2B's)^3
$$
holds for $\pi^2=(3L)^{-1}$, $p=3\pi^4M$, $n=\pi^6$, $z=\rho\pi^2e$ with $\rho^6=-27$. The endpoint coordinates are
$$
 e_0=(-9AB_0/\rho^2,27(A^3-B_0^3)/\rho^3),\quad
 e_\infty=(-9A'B'/\rho^2,-27(A'^3-B'^3)/\rho^3).
$$
Write $\eta_0=dA/B_0^2$, $\eta_1=dA'/B'^2$ and let $\partial_0,\partial_1$ denote the dual derivatives. Then
$$
 dL\wedge dM=e^4\eta_0\wedge\eta_1,\quad
 1-LM=e\partial_1L,\qquad 2(L^2-M)=e\partial_0L,\qquad
 \partial_0M=-\partial_1 L.
$$
The first identity proves generic finiteness. Conversely every binary cubic with three distinct roots over an algebraic closure is a sum of two independent cubes by projective transformation of those roots. Choices of determinant phase can be made by exchanging the cubes and multiplying a linear form by a cube root of unity.

For the [eight graph labels with $T^3$](cyclic-prym-graphs.md#family-and-equation), pass to $p,a$ as independent coordinates on a finite cover, using $p=P=m+a\ell^2$ to determine $r$. Set $P_r=\partial P/\partial r$ before solving. After dropping the common $-1/12$ the forms become
$$
  \frac{54\kappa}{\rho^5}\frac{x_\xi}{P_r}\,H\,
                          \eta_0\wedge\eta_1\wedge\omega\wedge\eta_\xi
$$
in the following table.

| Graph factors $h$ | Cubic frame coefficient $H$ |
|---|---|
| $1,r$ on $9n-p$ | $h\,\partial_1(\pi^2)$ |
| $c,d$ on $9n-p$ | $(2/3)(h/\pi)\,\partial_1(\pi^3)$ |
| $c^3,c^2d,cd^2,d^3$ on $2(1-3p)$ | $(2/3)(h/\pi^3)\,\partial_0(\pi^3)$ |

Indeed $y_{\rm graph}=\ell\xi z^5$ and the volume change from $dr\wedge dp$ to $dp\wedge da$ has multiplier $\ell^2/P_r$ after wedging with $dc\wedge dd$. Moreover
$$
 \frac{dp\wedge dc\wedge dd}{z^5}
       =\frac{-27L}{2\rho^5e}\eta_0\wedge\eta_1\wedge\omega,\qquad
 \frac{da}{\xi(a+1/4)}=4\kappa x_\xi\eta_\xi.
$$
The displayed cubic identities give the table. One derivative useful for integration by parts is
$$
 P_r\partial_0 r =
 \partial_1(\pi^2)+(4P-cP_c-dP_d)\partial_0\log\pi .
$$
Indeed $3\pi^4\partial_0 M=\partial_1(\pi^2)$. On the original line the scaling part has the short remainder
$$
 4P-cP_c-dP_d-\tfrac23 rP_r
           =\tfrac\alpha3 rd(2rc+d^2+2a\ell).
$$
None of these generic differential identities claims exactness.

## Replay

After the [graph formulas](cyclic-prym-graphs.md#verification), run from the repository root

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_moving.py
~~~

Prepared with OpenAI Codex assistance. The replay checks the two cubic frames, the differential factors, the interpolation identity and the character signs. The Gysin calculation and local gluing are arguments for review.
