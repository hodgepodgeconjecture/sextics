# A trace at shape infinity for the moving graphs

The [Fermat pairing](cyclic-prym-moving.md#the-fermat-pairing) uses the central form $2\sigma$ up to a constant. There is a first-order obstruction to continuing this form on the graph $e_\xi=e_\infty-e_N$. **The same obstruction holds after translating by any constant elliptic point**, including a nonzero two-torsion point. In that case $a$ can have a pole at $\pi=0$ in the chart keeping $c$ finite. The trace instead uses $p=0$ and $\pi$ generic.

More generally the argument works for elliptic graphs through the two spatial elliptic coordinates and the Fermat shape, subject to a regularity condition below. It also allows arbitrary mixing with other holomorphic forms on the central product if the same Fermat pairing stays nonzero. It does not settle singular degenerations or the existence of a support on the fixed sextic.

This is a mathematical proof for review. The [replay](cyclic_prym_moving_trace.py) checks the equations, the local exponents and the cancellation in the trace. Prepared with OpenAI Codex assistance.

## A local statement

Use the notation of the [moving calculation](cyclic-prym-moving.md). The shape curve is $\Sigma\colon C^6+B^6=1$ and the spatial coordinates downstairs are
$$
           p,\pi,z,\qquad z^6=D=p^2-4p^3-4\pi^6+18p\pi^6-27\pi^{12}.
$$
Use the product of this surface and $\Sigma$ as the three-dimensional base of the six sheets. At any of the six shape infinities take
$$
   \epsilon=1/C,\qquad b=B/C,\qquad b^6=\epsilon^6-1.
$$
Use a smooth coefficient curve with parameter $t$, and let $\alpha=t^e$ for a positive integer $e$. This allows ramified base changes, extracting a root of a unit étale locally. Take a rational function $a$ of $(t,p,\pi,z,C,B)$ **independent of the sheet coordinate**. Assume $a$ is regular at the generic point
$$
                      t=0,\qquad p=0,\qquad \epsilon=0                 \tag{1}
$$
with $\pi$ general, on a chosen branch for $b,z$. Regularity is in the local ring of the total base. It excludes a moving pole through this point even if specializing $t=0$ would remove that pole. Both $b,z$ are units here.

The equation for the sheet coordinate $\widehat r$ is
$$
 \begin{aligned}
 p&=\widehat r^6+t^e K(\widehat r)+t^{2e} a L(\widehat r)^2,\\
 K(R)&=(R^3+R^2)\pi^2 CB+R\pi^3 B^3,\qquad
 L(R)=R^3+R\pi B+\pi^2 CB .
 \end{aligned}                                                         \tag{2}
$$
The coefficient $1+t^{2e}a$ of the highest power is a unit at (1). At the generic point of the central base, (2) specializes to $r^6=p$. This polynomial is irreducible since $p$ has order one at $p=0$. Thus the generic equation defines a degree-six field extension by the discrete valuation at $t=0$. The central branch is unramified at its generic point. Work with differentials relative to the coefficient parameter.

Suppose a holomorphic two-form $\theta$ on a smooth projective model of the generic graph has a regular expansion at the generic point of this central sheet. Suppose further that its leading term is
$$
   \theta_0=F(r,\pi)\,dr\wedge d\pi
                   +M\,d\epsilon\wedge d\pi+N\,d\epsilon\wedge dr ,       \tag{3}
$$
where $F$ can also use $z$ but is independent of shape. Assume $F,M,N$ are regular at $r=\epsilon=0$ for general $\pi$. This holds in particular if $\theta_0$ is holomorphic on the product of a smooth projective model $S$ of $z^6=D(r^6,\pi^6)$ and $\Sigma$, by the product decomposition. Then **$F$ vanishes to order at least four at $r=0$**. In particular no such lift of
$$
                 2\sigma=2\pi^4(1-3r^6)\,dr\wedge d\pi/z^5
$$
exists. Rescaling a form by a power of the coefficient parameter is allowed before prescribing its leading term.

## Regularity of four traces

For $j=1,2,3,4$ put $m_j=\lceil 2j/3\rceil$. The relative two-form
$$
                 \epsilon^{m_j}\operatorname{Tr}(\widehat r^j\theta)   \tag{4}
$$
is regular near (1). To see integrality of its scalar multiplier upstairs, put $q^3=\epsilon$ and $u=q^2\widehat r$. Multiplying (2) by $q^{12}$ yields
$$
 \begin{aligned}
 q^{12}p={}&u^6+t^e\big((u^3+q^2u^2)\pi^2 b+qu\pi^3 b^3\big)\\
            &+t^{2e}a\big(u^3+qu\pi b+\pi^2b\big)^2.
 \end{aligned}
$$
The leading coefficient stays a unit. Hence $u$ is integral over the local ring, as is $q^{3m_j-2j}u^j=\epsilon^{m_j}\widehat r^j$.

For divisors dominating the coefficient curve, work on the generic fiber. At each extension of the corresponding divisorial valuation the form $\theta$ is regular by properness of its projective model and pullback of a holomorphic form. Tracing an integral multiple preserves regularity here. Indeed on a finite normalization one can check at the generic points of the divisors. After an unramified extension and completion, take compatible uniformizers $x=y^h$ in characteristic zero with $h$ the ramification index. For a term containing $dy$, conversion to $dx$ loses at most $h-1$ in $y$-order. The trace keeps only powers divisible by $h$, all nonnegative. Terms without $dy$ already have nonnegative order. Unramified residue field traces preserve the same property.

The only remaining divisor of the local base is $t=0$, where regularity follows from the assumed expansion and the generically unramified equation. The base is smooth here, with relative coordinates $p,\pi,\epsilon$. A section of its locally free sheaf of relative two-forms regular at all these codimension-one points extends at (1). This proves (4).

## Extracting the first coefficient of the trace

Away from $\epsilon=0$ one can work near $t=0,\widehat r=0$ in the chart fixing $\widehat r,\pi,\epsilon$. Solve (2) for $p$ with derivative one at $t=0$, using the étale coordinates for $z,b$. In this chart the relative form $\theta$ is regular near the central sheet after inverting $\epsilon$ and working locally around (1). This follows by the same codimension-one argument without tracing. Horizontal regularity follows from proper pullback and central regularity from the given expansion. More explicitly the chart is smooth at the central points under consideration, and the central equation there is just $p=\widehat r^6$. The central Taylor coefficients are therefore regular there away from $\epsilon=0$.

Let $J(r,\pi,\epsilon)$ be the coefficient of $d\epsilon\wedge d\pi$ at order $t^e$ on this chart. Some power of $\epsilon$ clears its poles in the central local ring above (1). In particular its expansion at $r=0$ has no negative powers of $r$, even when its coefficients are Laurent series in $\epsilon$.

Now use the chart fixing $p,\pi,\epsilon$ at the generic point. The change of variables is
$$
        \widehat r=r+t^e R+O(t^{e+1}),\qquad
                       R=-K(r)/(6r^5).
$$
Coefficients at intermediate orders $0<i<e$ give no new term at order $e$. The coefficient of $d\epsilon\wedge d\pi$ at order $t^e$ in (4) is therefore
$$
  \epsilon^{m_j}\sum_{r^6=p}
       \left[r^j\left(J+F R_\epsilon+R M_r+N R_\pi\right)
                      +jr^{j-1} R M\right].                            \tag{5}
$$
Subscripts here use $r,\pi,\epsilon$ as independent central coordinates. The three terms involving $M,N$ come from evaluating $M$ at the new sheet, differentiating the sheet in $N\,d\epsilon\wedge d\widehat r$, and expanding the multiplier.

Expression (5) is regular in $p,\epsilon$ by (4). We may compute its value at $p=0$ using Laurent series in $\epsilon$. For instance, complete at (1), choosing the étale branches, and expand with $\epsilon$ inverted. The sum keeps exactly the powers of $r$ divisible by six. The term with $J$ has positive $r$-order before tracing, so gives zero at $p=0$. The other terms have order at least $j-5>-6$. Thus only the constant term in $r$ contributes there.

Write $F_i=[r^i]F$ and $b_0=b|_{\epsilon=0}$. Since $CB=b/\epsilon^2$, $B^3=b^3/\epsilon^3$ and $b=b_0+O(\epsilon^6)$, we have
$$
   R=-\frac{\pi^3 b_0^3}{6r^4}\epsilon^{-3}+O(\epsilon^{-2}),\qquad
   R_\epsilon=\frac{\pi^3 b_0^3}{2r^4}\epsilon^{-4}+O(\epsilon^{-3}).
$$
In particular the mixed terms in (5) have order at least $m_j-3$ in $\epsilon$. At $p=0$ the coefficient of $\epsilon^{m_j-4}$ is exactly
$$
                           3\pi^3 b_0^3 F_{4-j}.                       \tag{6}
$$
All four exponents $m_j-4$ are negative. Regularity forces $F_0=F_1=F_2=F_3=0$, proving the assertion. For $2\sigma$ just $j=4$ suffices.

## Elliptic graphs covered by the calculation

Let $E\colon 4U^3-V^2=27$ with differential $\eta=dU/V$. Use $E_0,E_\infty,E_*$ and $\lambda$ of the [elliptic coordinates](cyclic-prym-elliptic.md#coefficient-coordinates), with the cube root of $n$ equal to $\pi^2$. In particular $[\lambda]E_*=E_0+E_\infty$. Consider a regular graph
$$
       e_\xi=\phi_t(E_0,E_*,C,B),\qquad
       a=-x_E(e_\xi)^3/y_E(e_\xi)^2 .
$$
Here $\phi_t$ is a morphism from the product $E\times E\times\Sigma$ to $E$, varying regularly through $t=0$. Suppose $a$ is finite at general spatial points of the central fiber above one of the shape infinities. This implies the stronger local regularity (1).

Indeed the elliptic points are defined near $p=0$ with general $\pi$. The pullback of $\eta$ by $\phi_0$ is a constant linear combination of the differentials of the two elliptic factors plus a differential of the shape, by the product formula for global one-forms. At fixed shape and $p=0$ the [elliptic differential matrix](cyclic-prym-elliptic.md#the-fourfold-and-its-differential) gives
$$
  E_0^*\eta=\frac{2\,dn}{3z^5},\qquad
  \frac{E_\infty^*\eta}{E_0^*\eta}=-\frac{3\pi^2}{2},\qquad
  \frac{E_*^*\eta}{E_0^*\eta}=\frac{1-3\pi^2/2}{\lambda}.
$$
The last ratio is nonconstant. If one spatial coefficient of the pullback is nonzero, the graph is nonconstant on this $p=0$ curve. If both are zero it is independent of the spatial factors. In either case the graph avoids the poles of $a$ at a general point of (1). These poles are exactly the three nonzero two-torsion points of $E$. Thus $a$ belongs to the required local ring.

For example $e_\xi=[\zeta^j] (E_\infty-e_N)+T$ satisfies the hypothesis for every constant $T\in E$ and each $j$. The argument also applies with $E_*$ in place of $E_\infty$. A family whose central value at every shape infinity is identically a pole of $a$ is outside this statement. A smoothing that joins several sheets can also change the finite cover and the prescribed expansion used in (5).

## Allowing arbitrary central holomorphic two-forms

For any of the regular elliptic graphs above, the trace also obstructs **every central holomorphic two-form giving a nonzero Fermat pairing** with the same dual test as the [moving graph](cyclic-prym-moving.md#the-fermat-pairing). In particular the leading term need not be pure. This uses the [central character facts](cyclic-prym-infinity.md#which-leading-forms-can-interact).

Use the weights of the rotations of $r,\pi,z$ on $S$, counting differentials. The pure surface part in weight $(1,5,1)$ is a multiple of $\sigma$. Its coefficient at $r=0$ is nonzero for a nonzero multiple. The curve there is integral since $z^6=-\pi^6(4+27\pi^6)$ has a simple zero at each root of $4+27\pi^6$. Therefore $F_0=0$ holds as a rational identity on that whole curve, and still holds after the three rotations. Projecting to weight $(1,5,1)$ shows this entire component vanishes.

The relevant central integral is, up to a scalar,
$$
       \int_{S\times\Sigma}\theta_0\wedge\bar\sigma
                             \wedge\bar\eta_N\wedge\phi_0^*\eta .
$$
Here $\phi_0$ is composed with the two spatial elliptic points and shape. Both spatial differentials from $E_0,E_*$ have $z$ weight one, as does $\sigma$. A mixed contribution would require a holomorphic one-form on $S$ of $z$ weight zero, which again does not exist. A pure contribution would require exactly the component just proved zero. This proves the assertion including arbitrary central mixing.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_moving_trace.py
~~~

Expect the four moment bounds $1,2,2,3$ and vanishing of the four coefficients through $F_3$, then the elliptic differential check. The extension at codimension one and the passage to the central Taylor coefficient are geometric arguments.
