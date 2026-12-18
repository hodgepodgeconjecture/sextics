# A single direction at infinity tests compact moving poles

**Construction criterion for mathematical review, at the protected coefficients.** Fix **one** root $\xi$ of $\xi^6=-1$. On the [wave cover](cyclic-prym-wave-moment.md#the-field-and-the-moment) take a moving point with a holomorphic two-form on a smooth projective model. At the places over $x=\infty$ with $u/x\to\xi$ take the sum of residues of $x\eta_e\wedge\sigma$, with the parity convention below. A nonzero sum suffices for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). Conversely, existence of the certificate would give such a point and form for the **prescribed** $\xi$.

The six local tests give two constants. The [ordinary moment](cyclic-prym-wave-moment.md) sees just one. We also identify the compact image in the family of plane surfaces. The [degree-17 construction](cyclic-prym-wave-evolution.md) gives a basis there using only the two algebraic divisibilities. No solution of its equation for closedness is needed in this proof. On the actual search side the holomorphic two-form must extend over a compact model. **I have no such form with nonzero test yet.** [Exact replay](cyclic_prym_wave_slopes.py). Prepared with OpenAI Codex assistance.

## The construction problem

Use the [plane coordinates](cyclic-prym-wave-plane.md#plane-calculation) over the surface of parameters $z,a$. Thus $k=5/7$, $w=z^2-4$, $D=w-4ak^2$,
$$
 \begin{aligned}
 m&=kx+ak^2w/D,\quad b=k+2ak^2(w+2k)x/D,\qquad c=k^2(1+a(w+4k))x^2/D,\\
 q&=-zR^3+mR^2+buR+u^6+x^6+1+cu^2,\quad \Delta=\operatorname{disc}_R q,\\
 I&=m^2+3zbu,\qquad J=2m^3+9zmbu+27z^2(u^6+x^6+1+cu^2),\\
 P&=4I^3-J^2=27z^2\Delta,\quad W^6=a^4(1+4a)^5D^3\Delta,\\
 Z^3&=z,\quad\theta^6=a^4(1+4a)^5D^3,\quad Y=W/\theta,\\
 e&=(U,V_E)=\left(\frac I{Z^2Y^2},\frac J{zY^3}\right),
 \qquad \eta_e=\frac{dU}{V_E}
         =\frac{Z(2I\,dJ-3J\,dI)}{81 z^2 Y^5}.
 \end{aligned}
$$
The last identity uses **absolute** differentials. The curve of $e$ is $V_E^2=4U^3-27$.

Take $u,W$ over a finite extension of $\mathbb C(x,z,a)$ with $\Delta(u)\ne0$. On a smooth projective model $M$ of this field take a holomorphic two-form $\sigma$. One may use a further finite extension. On the complete curve of $M$ over the geometric generic point of $z,a$, sum over all components and places as indicated. Average the input with its transform by $\beta:(u,z,W)\mapsto(-u,-z,W)$, transporting $\sigma$ too. In both terms use the **same** reference scales $Z,\theta$. Define
$$
       m_\xi\,dz\wedge da=
           -\frac{Z^2\theta}{6}
             \sum_{\substack{x=\infty\\ u/x\to\xi}}
                    \operatorname{Res}\big(x\eta_e\wedge\sigma\big).       \tag{1}
$$
The local parameter differential comes first in the residue. The factor $1/6$ normalizes a full set of sheets. Use it even for a mark on a smaller cover. Changes of reference scales cancel in (1).

There are **constants** $C_3,C_1\in\mathbb C$ such that
$$
          \boxed{\displaystyle
         m_\xi=\frac1{54}\left(\frac{C_3}{\xi^2}+
                                       \frac{C_1}{\xi^4}\right).}         \tag{2}
$$
With these normalizations the $u^2$ trace, averaged under parity and divided by six, is $C_3\,dx\wedge dz\wedge da/(9Z^2\theta)$. At a simple place with $s=1/x$ a uniformizer, write $\eta_e=h\,ds+\lambda$, $\sigma=\kappa+ds\wedge\mu$ with the remaining forms in $z,a$. The input to (1) there is just
$$
                      (h\kappa-\lambda\wedge\mu)|_{s=0}.                \tag{3}
$$
Thus a *mixed* coefficient of the two-form can work even when its restriction to that section is zero. At a multiple place use the actual residue.

## The plane surface

Work over a small smooth affine base open $B$ in $z,a$, shrinking as needed. Resolve the plane cover over it, writing $\mathcal S\to B$ for the resulting family of complete surfaces and $S$ for a general fiber. Let $\chi$ denote pullback eigenvalue $\zeta^{-1}$ for $W\mapsto\zeta W$, $\zeta$ a primitive sixth root. We will use
$$
  h^{2,0}_\chi(S)=0,\qquad h^{1,1}_\chi(S)=28,\qquad
  h^{0,2}_\chi(S)=13,\qquad h^{1,0}_\chi(S)=0.                         \tag{4}
$$

### Resolution and Euler characteristic

Use ordinary projective plane coordinates $u,x,y$. The branch of the plane cover has equation $4y^6 I_h^3-J_h^2=0$ with $I_h,J_h$ homogenized to degrees two and six. There are twelve ordinary finite cusps at $I=J=0$ by the [transversality calculation](cyclic-prym-wave-secants.md#twelve-cusps). A singularity with just a double root would require both plane derivatives of $q$ to vanish at that root, impossible since $q=0$ in weights $(1,1,1,2)$ is smooth generically. For example reduce at $z=a=1$ modulo five. At infinity use
$$
       s=1/x,\quad v=u/x,\quad i=s^2 I,\quad j=s^6 J,
             \quad t=j/(2i^{3/2}) .
$$
At each of the six slopes $v=\xi$ the value of $i$ is nonzero and $j(0,v)=27z^2(1+v^6)$. Thus $s,t$ are local coordinates and the branch is $t^2=s^6$. There are no further singularities.

Blow up to simple normal crossings and normalize in the sixth root. The remaining singularities are toric surface singularities. Use their minimal resolutions. At a cusp the successive multiplicities are $2,3,6$ and at infinity $2,4,6$, with the last exceptional line in each case meeting three other components. These constructions work in families on an open, using étale charts for separated centers. They can be made equivariant since the centers and the resolutions are intrinsic to these steps.

The degree-twelve branch has Euler characteristic $-108+12\cdot2+6\cdot5=-54$, using the Milnor numbers at the indicated isolated singularities. The complement therefore contributes $57$ to the Euler characteristic in $\chi$, by the unramified rank-one local system. Over each of the eighteen singular points the last exceptional line minus three points contributes $-1$, again by a rank-one system. The other open branch strata contribute zero by the nontrivial inertia. At a crossing of multiplicities $m,n$ there are $\gcd(6,m,n)$ local sheets after normalization, strictly fewer than six. The stabilizer acts by the torus on the resolution of each, hence trivially on the cohomology of its exceptional chain. This accounts for all strata, giving Euler characteristic $39$ in $\chi$.

### The two eigensheaves

For the resolved base plane $T$ write $\mathcal O(d)$ for pullback of degree $d$ and $m_i$ for the branch multiplicities along the prime components $E_i$. The eigensheaf of functions with multiplier $\zeta^k$ on the normalized cover is
$$
               \mathcal O(-2k)\left(\sum_i\lfloor k m_i/6\rfloor E_i\right).
$$
Indeed a multiple of the $k$th power of the root is regular exactly by these divisorial inequalities. Normality suffices, and resolving the toric singularities preserves cohomology of the structure sheaf by rationality. For $k=1$ the extra divisors are just the last exceptional lines, each once. Their added quotients have degree $-1$ on those lines. Thus both higher groups vanish as on the plane with $\mathcal O(-2)$.

For $k=5$ use Serre duality. The canonical discrepancies in the two lists of blowups are $1,2,4$ and $1,2,3$. Subtracting the floors leaves $\mathcal O(7)$ with one vanishing on the last exceptional at each cusp, and with vanishings one and two on the second and third exceptionals at each slope. At a cusp this asks just for vanishing at the point. At a slope the last two orders on the monomials $s^a t^b$ are $a+2b,a+3b$, so this asks for vanishing modulo $(s^2,t)$. The space of septics through the cusps consists of $I_h f_5+J_h f_1$ by the transverse complete intersection. At the slopes $J_h$ already vanishes modulo $(s^2,t)$, and $I_h$ is a unit. Thus $y^2$ divides $f_5$ by applying the six conditions first to its top binary part and then to the next. The resulting space has dimension $10+3=13$, with no syzygy in degree seven.

The Euler characteristic of this dual line bundle is $36-12-12=12$ by the blowup formula. At a slope the two imposed exceptional orders amount to subtracting the total transform of the second exceptional and then the last exceptional once each. Its degree-two cohomology is zero by duality and negative plane degree. We obtain $h^1(\mathcal O)_\chi=1$ and $h^2(\mathcal O)_\chi=13$. Together with conjugation and duality, Euler characteristic $39$ now gives (4).

## Two ways to read a class

On $\mathcal S$ use $H^1(\Omega^3)_\chi$ with the absolute forms of the total space. Its restriction over the generic base has dimension 28 over $\mathbb C(z,a)$. Indeed in the filtration by base factors the quotient with one base factor uses $\Omega^2_{S}$, whose $H^0,H^1$ in this character vanish by (4) and hard Lefschetz. The subsheaf with two base factors thus computes the group, giving $H^1(\Omega^1_{S})_\chi$ times $dz\wedge da$. Here and below one may take the direct limit over affine base opens. Call the resulting class the plane symbol.

**The six residues.** After adjoining the reference scales, $e$ extends to the smooth family, as a rational map to an elliptic curve. The absolute one-form $x\eta_e$ is regular except possibly over the six slopes. At a general point of the original infinity line $U=O(s^2)$, $V_E$ is a unit and $\eta_e$ is divisible by $s$. Regularity away from the exceptional sets now follows in codimension one. The six sets are disjoint. Thus the principal parts of $x\eta_e$ split into six sections of the quotient of meromorphic by regular one-forms. Equivalently use $x\eta_e$ near one exceptional set and zero away from it, taking the difference on the overlap as a Čech cocycle. This gives six classes in $H^1(\Omega^1)$ with character $\chi^{-1}$.

Cup a plane symbol with each class and trace to $B$. For the Gysin class of a two-form on $M$ this computes the sums in (1) by the projection formula, up to the displayed normalization. Indeed after pulling the cocycle back to $M$ only the poles over the selected slope enter, and the Serre trace on its curves is the residue with the local parameter first. The map of $M$ may be resolved and the base shrunk before making this calculation. A generic curve of $M$ is not contained in a polar set since $x$ is transcendental there. The character projection is automatic in this pairing. In particular the six separate sums depend only on the plane symbol.

**The line calculation.** Use the [weighted lines](cyclic-prym-wave-lines.md#the-seven-equations), with parameter $p$ in place of $s$ there, $x=pu+c_0$, $q(r)=b_0^3$ for two quadratics $r,b_0$ in $u$. Use a seed component with the [injective cylinder](cyclic-prym-wave-jacobian.md#why-the-cylinder-is-injective). On the resulting family of complete curves $Y^6=\Delta$ use the second elliptic map $e_r$ of that calculation. Pull back a plane symbol, cup with $\eta_r=e_r^*\eta$ and trace to the three parameters $p,z,a$, dividing by six. This too depends only on the symbol. Over a general line open the map of the curves to $\mathcal S$ is regular, since the line misses the singularities of the plane branch and meets it simply.

For a compact class from the wave fourfold the resulting three-form extends holomorphically on a smooth compact model of the lines. Take a closure of the map of the curve family to the wave model, resolve, cup with the elliptic differential and use proper pushforward. One may use the given model over the open by compactifying the resolved family. The operation agrees there with the stated trace. For a Gysin class of a compact two-form the resulting form is a sum of **wedges** on a finite cover of the line threefold. Indeed use the correspondence with the elliptic map retained, or pull the Gysin cycle back and compose. Over the generic point the intersections give finitely many points with traces of the elliptic differential wedged with the pulled-back two-form. Components not dominant over the threefold do not contribute to its holomorphic top form. Equivalently the composed cycle from $M$ to the product of the line threefold with the elliptic curve has dimension three, so the same description follows by resolution and generic trace.

## A basis from the degree-17 curves

Let $T$ now denote any polynomial of weight at most five in $u,x,R$ with $R$ of weight two, or its homogenization using $y$. Use $\dot q=T$, with variation $A=\dot I,B_0=\dot J$. Then $\deg A\le3,\deg B_0\le5$ in the plane. Write $S_T=12I^2 A-2J B_0$. Take a degree-17 polynomial $H$ in the [open construction](cyclic-prym-wave-evolution.md#the-curve-and-the-two-divisibilities), with rational coefficients in $z,a$ realizing general first jets. Take the field $V$ there with
$$
                   VP\equiv HS_T\pmod P,\qquad VH\equiv0\pmod H .
$$
Use its holomorphic two-form over an open
$$
          \sigma_T=\operatorname{Res}_{H=0}\iota_{V/H}\Omega,
                 \qquad \Omega=du\wedge dx\wedge dz\wedge da/W .
$$
We use the ordinary coherent Gysin map to $H^1(\Omega^3)$, defined here by the logarithmic residue sequence on the smooth family. It requires no closedness or proper extension across the boundary of $B$. The family over $H$ embeds in the resolved surface after shrinking. Indeed at infinity its six branches in question have $t=s^3\tau(s)$ with $\tau(0)^2\ne1$ and meet the last exceptional lines off the crossings. At finite points it misses the cusps. We may choose $H$ so that on the general weighted line all intersections are simple, finite and disjoint from the discriminant. This follows already by varying its terms of degree at most fourteen, since the line direction is general.

### Values on the lines

The line calculation on this class gives
$$
                \Gamma([T])\, dz\wedge da/\theta ,                     \tag{5}
$$
where $\Gamma$ denotes the cylinder, normalized by (5) of the [Jacobian calculation](cyclic-prym-wave-jacobian.md#why-the-cylinder-is-injective) and taking its relative differential first. Here the Jacobian ring is
$$
     \mathcal J=\mathbb C(z,a)[u,x,y,R]/(q_u,q_x,q_y,q_R)
$$
using homogeneous $q$ of weight six.

In fact put $L=u+\partial_p c_0$ and use $V'$ in the coordinates $u,p,z,a$ on the incidence, so
$$
             L V'_p=V_x-pV_u-(\partial_z c_0)V_z-(\partial_a c_0)V_a .
$$
Write $\eta_r=\sum_i g_i\,di/Y^5$ in these coordinates, with $g_u=G$ as in the [second elliptic map](cyclic-prym-wave-lines.md#the-extra-elliptic-map). The $g_i$ are single-valued on the line by the character, and regular at finite positions. At simple branches this follows by using $Y$ as parameter. Consider the rational differential
$$
                    \frac{L\sum_i g_i V'_i}{H\Delta}\,du .
$$
There is no pole from $L=0$ and none at infinity. For the latter it is enough to use $\eta_r\wedge\iota_{V/H}\Omega$ on the cover. The first form is regular. The second is regular there too since $\Omega$ has just a logarithmic pole, all components of $V/H$ in the infinity chart vanish at least to first order and the direction is general. At a root of $H$ the summand of the line calculation is minus the residue divided by $\theta$ against the base volume. This follows by moving $\eta_r$ past $dH$ in the residue. At a branch root $g_i=G\Delta_i/\Delta_u$ by regularity, with derivatives in the line coordinates. Thus the other residues give
$$
         \frac{1}{\theta}
         \sum_{\Delta(\alpha)=0}
                \frac{L(\alpha)G(\alpha)\dot\Delta(\alpha)}
                                      {\Delta_u(\alpha)^2}.
$$
Here we used the first congruence, so the discriminant variation is taken with the line **fixed**. The [trigonal residue calculation](cyclic-prym-wave-lines.md#reduction-of-the-twelve-residues) gives (5). Its proof uses only the weight-five bound on $T$.

The cylinder is injective on $\mathcal J_5$ of dimension 28. Consequently these Gysin symbols span the entire 28-dimensional space in (4), and the map to (5) is injective. In particular the symbol depends only on $[T]$, even for different choices of the lifts and curves above. It is equivariant under parity with the action $T(u,x,R;z,a)\mapsto T(-u,x,-R;-z,a)$, since $\Omega$ is invariant and both congruences and the curve construction transform accordingly.

### Values at the six slopes

We evaluate (1) on these basis forms **before** the parity average. Write $A_3$ for the top homogeneous part in degree three. Then
$$
                         m_\xi=\frac{A_3(\xi,1)}{162z\,\xi^5}.           \tag{6}
$$
Here the left side uses one copy of each of the six sheets, divided by six. In fact use $\widehat H=s^{17}H,\ D_1=s^{17}V,\ D_1s=sB_1$, $a_0=s^3 A,\ b_1=s^5 B_0$. By [the contact identity](cyclic-prym-wave-evolution.md#four-conditions-at-each-of-the-six-slopes) there is a regular function $N$ with
$$
 s(D_1t-3t B_1)=
       \widehat H\left(\frac{s^2 b_1}{2i^{3/2}}-\frac{3t a_0}{2i}\right)
                     +(t^2-s^6)N .
$$
At $s=0$ this gives $N=(\widehat H/t)\,3a_0/(2i)$. On $\widehat H=0$ direct substitution gives
$$
              \eta_e\wedge\sigma_T=
               \frac{Z s^2 N}{3\theta\sqrt i\,\widehat H_v}\,
                                      dx\wedge dz\wedge da .
$$
Indeed its coefficient is
$-Z(2I\,VJ-3J\,VI)/(81z^2\theta\Delta H_u)$ by the same wedge and residue rule. The numerator in parentheses is $4i^{5/2}s^{-8-17}(D_1t-3tB_1)$. Now $x\,s^2 dx=-ds/s$ and at the slope
$$
      t_v=\frac{162z^2\xi^5}{2i^{3/2}},\qquad
      \widehat H_v=(\widehat H/t)t_v .
$$
This proves (6), including the sign. At the other infinity points of $H$, $x\eta_e$ is regular.

## Compactness and the single test

Take any compact class of type $(3,1)$ on the wave model in $\chi$ and invariant under $\beta$. Its plane symbol is represented by some $[T]$ over $\mathbb C(z,a)$, and its line image is the compact holomorphic form (5). Apply the [left inverse to the cylinder](cyclic-prym-wave-compact.md#symbols-and-the-correspondence) and the compact image theorem there. This applies because $[T]$ is even under the stated parity action and the sheet dependence is exactly $1/\theta$. The factor $dz$ supplies the required minus sign. It gives
$$
                          [T]=\sum_N c_N [P_N],
                 \qquad c_N\in\mathbb C,                                \tag{7}
$$
for the [26 compact labels](cyclic-prym-wave-targets.md#the-26-right-sides), $P_N=\dot Q_N/D$ in the chart $y=1$. This argument bounds the whole compact image by 26.

To read (6), if $T=T_2 R^2+T_1 R+T_0$, then $A=2mT_2+3zT_1$. Thus $A_3=3z(T_1)_3$. In the table of labels, exactly $Ru^3$ and $Rux^2$ contribute to this last binary cubic. Write $C_3,C_1$ for their two constants in (7). Equation (6) gives (2).

For the ordinary moment one can sum residues of $u^2\eta_e\wedge\sigma/x$ at $x=\infty$. In computing these residues $v^2 x\eta_e$ can be replaced at the six slopes by $\xi^2 x\eta_e$. In fact if $\operatorname{ord}t\ge\operatorname{ord}s>0$ over the slope then $(v-\xi)/s$ is regular. If $0<\operatorname{ord}t<\operatorname{ord}s$ then $V_E$ is a unit and $U$ has order $2\operatorname{ord}s-2\operatorname{ord}t/3$, so $x\eta_e$ is already regular. Away from the slopes with finite $v$, $x\eta_e$ is regular too. At $v=\infty$ with $x$ tending to infinity, $U$ is divisible by $(1/u)^2$ in the $u$ infinity chart and $V_E$ is a unit. Thus $u^2\eta_e/x$ is regular on that curve there. The residue trace rule and $\sum_\xi \xi^2 m_\xi=C_3/9$ give the stated comparison with the [compact moment](cyclic-prym-wave-moment.md#the-field-and-the-moment).

### Sufficiency and necessity

If (1) is nonzero at even one slope, (7) gives a nonzero combination of the forms $\Omega_N$ on the lines. It is a sum of wedges from the Gysin calculation. The [product criterion](cyclic-prym-wave-lines.md#the-product-and-the-converse) gives the certificate.

Here are details for the converse with **one prescribed** slope. A certificate gives a mark with nonzero ordinary moment. Thus for this $M$ the space of projected plane symbols as $\sigma$ varies is nonzero. In fact for any such $M$ it gives **all** of (7). To see this, retain the map to the fixed elliptic curve in the line calculation. The projected correspondence from $H^2(M)$, with twist, lands in degree four on the product of the line threefold and the elliptic curve. Use the $\chi$ projection on the wave space before applying the correspondence. Since deck rotation takes $e_r$ to $(\zeta^{-2}U,-V_E)$ in elliptic coordinates, the output on $(2,0)$ has to lie in type $(3,0)$ on the lines times type $(0,1)$ on the elliptic curve. Its first factor is exactly the calculation (5) up to a common scalar, by cupping with the elliptic holomorphic differential. Use equivariant closure of the incidence, averaging over the deck action if necessary.

By [formula (11) on the lines](cyclic-prym-wave-lines.md#the-product-and-the-converse), the output is in the image of the protected negative sign of the sextic by a fixed correspondence. The transpose of that correspondence followed by projection is injective on this output space. Indeed a nonzero output pairs nontrivially with its conjugate by the product polarizations. The composite from $M$ to the protected sign is therefore nonzero. Take both conjugate signs together for a rational correspondence, using the matching elliptic character projection and the two orthogonal projections on the sextic. The [fixed projected rank argument](cyclic-prym-single.md#the-projected-rank) gives surjectivity on the protected $(3,1)$ piece, hence in particular onto its negative sign. For data over $\mathbb C$ spread the diagram and the cycles out over a smooth base of finite type over a number field. The image in the constant protected system is unchanged under specialization on a connected smooth open by local constancy and compatibility of cycle classes, as in that argument. Surjectivity gives all 26 dimensions in type $(3,1)$ by strictness. In particular we may prescribe $C_3=1,C_1=0$. This gives $1/(54\xi^2)$ at *every* slope and proves necessity.

In fact the upper bound of 26 in (7) is attained on compact classes **unconditionally**. Use the common correspondence $B'$ from the sextic in the [ordinary moment calculation](cyclic-prym-wave-moment.md#computing-the-image-on-the-fixed-member). Its projected image has nonzero plane symbol, since pairing on the proper $u$-curves with $u^2\eta_e$ is nonzero on the image of the $Ru^3$ label. This pairing factors through the plane symbol simply by restriction of $H^1(\Omega^3)$ to the open over general $x,z,a$. The proper $u$-curves are the fibers there, using the projection to $x$ on $\mathcal S$ after resolving its base points. The pullback to such a resolution preserves vanishing. Now use the same line correspondence and transpose as in the preceding paragraph, preceded by $B'$ on the protected negative sign. The composite is a nonzero endomorphism on that sign by the same pairing. It is invertible by [absolute irreducibility at 37](cyclic-prym-global.md) and comparison, since these correspondences and the character projectors are defined over a number field. Its rank in type $(3,1)$ gives the lower bound 26. This assertion alone supplies no support.

The construction problem can now be posed at a single exceptional set. For example fix $\xi=i$ with $i^2=-1$ in (1). For a transversal curve family it suffices to find a **global** two-form with nonzero sum of (3) over that slope after the stated projections. The entire plane closure equation can then be bypassed. The local degree-17 forms already have the required evaluations, so the issue is how to obtain such an evaluation from a compact model.

## Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_compact wave_moment wave_plane wave_evolution wave_slopes; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint 0.9. The [slope replay](cyclic_prym_wave_slopes.py) checks the interpolation count for septics, the two binary coefficients across all 26 labels, and the individual residues on explicit degree-17 data. The geometry of the resolution, symbols, correspondences and compact comparison requires mathematical review.
