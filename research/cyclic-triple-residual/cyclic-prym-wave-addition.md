# Adding elliptic points and locating the exceptional fibers

**Two results for review at the protected coefficients.** We construct a family in which the elliptic point moves in all three base directions. Its surface forms give exactly the [physical trace](cyclic-prym-wave-moment.md) with value $1/9$ in the prescribed units. The forms extend on smooth proper models of the general surfaces. This part uses the special coefficients, including boundary calculations in all three directions.

We also find a restriction on **any** algebraic prescription for the elliptic point. In a translation family, *every* smooth fiber of the proper fourfold map has zero physical trace for holomorphic two-forms. In particular there are only finitely many possible translations for a given prescription. The new surface forms therefore cannot be horizontal in general. A way to use the construction is to arrange a special fiber with a splitting of the twelve positions. We give the precise condition on what must survive there. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

[Finite checks](cyclic_prym_wave_addition.py). Prepared with OpenAI Codex assistance.

## Adding three directions

Use the [tripling notation](cyclic-prym-wave-tripling.md#a-rational-level-with-an-invariant-differential), in particular $k=5/7$, $w=z^2-4$, $D=w-4ak^2$, $\gamma=27z^2$,
$$
\begin{aligned}
 m&=kx+ak^2 w/D,\quad B=k+2ak^2(w+2k)x/D,\quad C=k^2(1+a(w+4k))x^2/D,\\
 I&=m^2+3zBu,\quad J=3mI-m^3+\gamma(u^6+x^6+1+Cu^2),\\
 Z^3&=z,\qquad \theta^6=a^4(1+4a)^5 D^3,\qquad W^6=\theta^6(4I^3-J^2)/\gamma.
\end{aligned}
$$
On the elliptic curve $E$ with $V^2=4U^3-27$ write $\omega=dU/V$. Choose
$$
 b^6=a^2(1+4a),\quad y=b^3/a,\quad c=a(1+4a)/b,\quad
 P_b=(3b/y,3\mathrm i\sqrt3/y).
$$
Take points $P_x,P_z$ on $E$ defined on finite covers of the individual $x,z$ lines. For example take first coordinates $x,z$ respectively and adjoin the second coordinates. Allow constant points too. For a constant $T$ on $E$ put
$$
         \Phi=3P_b+P_x+P_z,\qquad e=(U,V)=\Phi+T.
$$
The differential of the sum is
$$
                 e^*\omega=\frac{da}{\mathrm i\sqrt3\,c}
                              +P_x^*\omega+P_z^*\omega .                \tag{1}
$$
This follows by logarithmic differentiation of $3b/y$ and invariance under translation. The added terms permit leaving the [levels over the a-line](cyclic-prym-wave-level-pencil.md).

Use scales $\theta_0=c\sqrt D$, $Z'^3=z$ in the data. Set
$$
\begin{aligned}
 d&=V/U^{3/2},& \lambda&=4-d^2=27/U^3,& \ell&=\theta_0/(Z'\sqrt U),\\
 r^2&=I,& J&=dr^3,& W&=\ell r,\qquad F=J^2-d^2 I^3,\\
 \Lambda&=2rJ_u-3dr^2 I_u .
\end{aligned}                                                        \tag{2}
$$
For general $T$ take all twelve roots of $F$ with $r=J/(dI)$. They are simple with $I(4I^3-J^2)\ne0$ at the generic base point. Indeed $I,J$ are coprime in $u$ there, and varying $T$ varies the value of the nonconstant function $J^2/I^3$. The positions also move in $x$. If one stayed fixed, at any place over $x=\infty$ the ratio $J^2/I^3$ would have a pole whereas the translated $d^2$ is finite there for general $T$.

On a surface at fixed $e$ take the two-form
$$
               \tau=3\mathrm i\sqrt3\,\frac{z Z'}{\sqrt D}
                      \frac{r u^3\,dx\wedge dz}{\Lambda} .
$$
Let $\sigma$ be any rational lift to the threefold with $T$ fixed. The elliptic point of the physical test evaluated with the common references $Z,\theta$ is $(s^2U,s^3V)$ for $s=\theta Z'/(\theta_0 Z)$, a constant sixth root of unity. Its differential $\eta$ is $s^{-1}e^*\omega$. Changes of the lift vanish on wedging with $\eta$, and the last two terms of (1) drop out when using $\tau$ as written. By interpolation,
$$
       \sum_{F=0} u^j \frac{r u^3}{\Lambda}
          =\sum_{F=0}\frac{J u^{3+j}}{F_u}
          =\begin{cases}0&j=0,1,\\1/\gamma&j=2.\end{cases}
$$
Here $F_u=J\Lambda/r$ on (2). Thus the full moment is
$$
             \operatorname{Tr}(u^2\eta\wedge\sigma)
                    =\frac{dx\wedge dz\wedge da}{9 Z^2\theta}.            \tag{3}
$$
We sum over the twelve positions and average over the auxiliary choices and parity. Indeed $(\theta_0 s)^{-1}Z'=Z/\theta$ for every choice, including every conjugate of $b$. For parity use $z'=\epsilon z$, $u'=\epsilon u$, $Z'^3=z'$ in the data with $\epsilon=\pm1$. The formula for $s$ still holds using the reference $Z$ at $z$. Both $u'^3$ and $\Lambda'$ acquire $\epsilon$ relative to the computation in unprimed coordinates at the same $d,r$, while $z'dz'=z\,dz$. These identities work on the whole split algebra even when there are several components.

## A compact surface form with this moment

For general $T$ and general $e$, on smooth proper models of the surfaces (2) at fixed $e$ the following 25 forms are regular,
$$
                \tau_g=\frac{z Z'}{\sqrt D}\,
                            \frac{g\,dx\wedge dz}{\Lambda},
       \quad g=u^i x^j r^h,\qquad h=0,1,\quad i+j+h\le4 .                 \tag{4}
$$
Here and below we take the closures of the generic sheets. To see independence on their union, at generic $x,z$ use all twelve positions over each choice of the other data. A relation would give $p(u,x)I+J q(u,x)/d=0$ at the twelve roots, hence identically in $u$ by degree. Since $\deg_u p\le4$, $\deg_u q\le3$, $I,J$ are coprime there and $\deg_u J=6$, both vanish. Coprimality holds for general $(e,T)$ by varying $T$ independently of $e$ and using (1).

First **free the parameter** $d$. At fixed general $d$ take the threefold $N_d$ given by $r^2=I,\ J=dr^3$ over the independent $x,z,a$, with all the above auxiliary coordinates adjoined except the condition on the sum. On this space
$$
   \Omega_g=\frac{z Z'}{\mathrm i\sqrt3\,\theta_0}
                    \frac{g\,dx\wedge dz\wedge da}{\Lambda}
            =\Phi^*\omega\wedge\tau_g .
$$
Resolve the maps to the three coordinate lines and the finite curve covers used for the points of the sum on a smooth projective model. We will show that **every pole divisor** of $\Omega_g$ maps to a point under each of $a,z,x$. For this it suffices that the top form divided by the corresponding coordinate differential be regular on a smooth proper general slice. A pole dominating the coordinate line would give a pole there by generic smoothness. Regular top forms on smooth proper models remain regular after further finite field extensions, by resolving the maps.

Thus every pole divisor has constant image also under $\Phi$. On a general smooth fiber of $\Phi$ the relative top form obtained by division by $\Phi^*\omega$ is regular. This proves (4) since $(e,T)\mapsto(e,e-T)$ is invertible and the choice of $d$ is finite over the general $e$. Equivalently do the argument over the generic $d$ and spread out, first choosing $e$ above $d$, then a general value of $\Phi$. This reasoning does not assert anything about avoiding the poles for a particular exceptional $T$.

### The a slice

The [general toric test](cyclic-prym-wave-tripling.md#general-member) used $a=1,\ d=157$ modulo 1009. The same supports, facet inequalities and open rank conditions work over independent general $a,d$. At fixed $a$, $c$ is constant. Thus the test there applies verbatim.

### The z slice

At fixed general $z$ use $s^2=A=ak^2 w/D$ and $L=1+2k/w$. Then
$$
 m=kx+s^2,\qquad B=k+2s^2 Lx,\qquad C=(k^2/w+s^2 L^2)x^2 .
$$
In a projective three-space bundle over the $s$-line use affine coordinates $x,u,r$ and the other chart $X=x/s,\ U_1=u/s,\ R=r/s^2$ at infinity. Homogenize in the fiber, in degrees two and six, the equations
$$
       I-r^2=0,\qquad
          3mr^2-m^3+\gamma(u^6+x^6+1+Cu^2)-dr^3=0.                      \tag{5}
$$
In the second chart divide them by $s^4,s^6$ respectively. This gives a smooth total surface for general $z,d$, smooth over the places above $a=0,-1/4,\infty$ and $s=\infty$. We give details since the fibers at the other places need not all be smooth.

* In the finite part of each fiber where $r$ (or $R$) is nonzero the quadric is smooth and the system varying $d$ has no base points. Use Bertini there, both on the total space of the quadrics and separately at the specified base values.
* At $r=0$ check transversality of $I$ and $-m^3+\gamma(u^6+x^6+1+Cu^2)$ in $x,u,s$. Check also in $x,u$ at $s^2=0,-k^2w/(4(w+k^2)),-w/4$ separately. At $s=\infty,\ R=0$ the two equations to test are
$$
            1+6zL XU_1=0,\qquad
          -1+\gamma(U_1^6+X^6+L^2X^2 U_1^2)=0 .
$$
The replay verifies the unit ideal with the rank minors in each case at $z=8$ modulo 1009.
* At fiber infinity $x\ne0$. The slope $\rho=u/x$ satisfies $\rho^6=-1$ with simple roots. In the finite $s$ chart the other equation is $(r/x)^2=k^2+6zs^2L\rho$. At a zero of the right side use the $s$ derivative. There are no such zeros at the three specified finite values by the replay. At $s=\infty$ use $(R/X)^2=6zL\rho$.

These tests cover the full compact base locus at zero third coordinate ($r$ or $R$), so rank there passes to general parameters by properness. Outside it the slope computation and Bertini apply directly in characteristic zero.

At finite $s$ the dualizing residue in (5) is $ds\wedge dx/\Lambda$ up to sign. Indeed replacing $I$ by $r^2$ in the second equation amounts to a row operation. The degree bound four in the fiber gives regularity at fiber infinity by adjunction. The required base differential is $da/\theta_0$. Its sixth power has exponent $-4$ at $a=0$, $-5$ at $-1/4$, $-3$ at $D=0$ and zero at $a=\infty$, in local differential coordinates. Thus on the scale cover it is regular. At the specified places one can use this differential times the regular relative residue since the family is smooth. At other finite $s$, $da/(\theta_0\,ds)$ is regular after adjoining the scales, so one can use the total residue even at a singular fiber.

At $s=\infty$, $D$ has order two in $1/s$ and $da/\theta_0$ is a unit times $d(1/s)$. The two rows in (5) and the change from $u,r$ to $U_1,R$ give $\Lambda=s^7\Lambda_{\rm new}$. The numerator $g\,dx$ modulo base differentials costs at most $s^{i+j+2h+1}$, of exponent at most six. This proves regularity also in that chart, using the same degree bound at fiber infinity.

### The x slice

Take $l=a/D$, $t=w$, $n=1+4(t+k^2)l$. We have
$$
     D=\frac{t}{1+4k^2 l},\qquad a=lD,\qquad
     \frac{da}{\theta_0}=\frac{dl}{l^{2/3}n^{5/6}t^{1/6}}\pmod{dz}
$$
with compatible choices. On the torus $z,t,l,n,m,u,r$ use the equations
$$
\begin{gathered}
    t=z^2-4,\qquad n=1+4(t+k^2)l,\qquad m=kx+k^2lt,\\
    m^2+3z(k+2k^2 l(t+2k)x)u-r^2=0,\\
    3mr^2-m^3+\gamma\big(u^6+x^6+1+k^2x^2(n/t+l(t+4k-4))u^2\big)-dr^3=0 .
\end{gathered}
$$
The determinant eliminating $t,n,m,u,r$ is $\pm\Lambda$. For the [toric residue criterion](cyclic-prym-wave-tripling.md#the-residue-test-used-in-all-three-calculations) the log exponents are
$$
                     (7/3,5/6,1/3,1/6,1,1+i,1+h).
$$
It suffices to test $i=0,4-h$ for $h=0,1$. At $x=d=3$ modulo 1009 the replay verifies 19 relevant facets and 120 face systems including the whole torus. The supports agree with the generic ones by inspection. The test therefore proves regularity on smooth proper models for general $x,d$. As in the $a$ slice the torus contains all the generic sheets, since the coordinates are nonzero at generic $x,z,a,d$.

## Which translations could give a compact lift?

The argument in the [fixed part criterion](cyclic-prym-wave-tripling.md#the-fixed-part-that-would-suffice) applies with $e$ as parameter. A horizontal class given by (4) with moment (3) would yield a holomorphic two-form on the compact threefold and hence the desired certificate. We use the **translation** parameter for a second fixed part argument. Compare [smooth fibers of pencils](cyclic-prym-pencils.md#global-invariant-cycles-for-a-pencil) on a different fourfold. Here a direct trace on the complete curves works after arbitrary finite base change.

Take any finite base cover $B'$ of the three independent coordinates, carrying the reference scales and an arbitrary algebraic point $\Phi:B'\to E$. Shrink its smooth open as needed. Over it use the proper wave curves with
$$
      Y=W/\theta,\qquad
      p=(I/(Z^2Y^2),J/(zY^3)),\qquad \eta=p^*\omega .
$$
Complete the total space to a smooth projective fourfold $N$ resolving
$$
                           f=p-\Phi:N\longrightarrow E .
$$
Retain the smooth family of complete curves over the open. Use the moment before tracing back from $B'$. The reference choices on a given component are fixed, so this applies to (2) by taking the corresponding common scales or composing with an elliptic automorphism.

**Translation test.** If $N_T=f^{-1}(T)$ is smooth, the sum of $u^2\eta\wedge\sigma$ over its positions is zero over $B'$ for every holomorphic two-form $\sigma$ on $N_T$. This includes a form on any single component, extended by zero, and forms from further finite covers by proper trace. Consequently, for a prescribed $\Phi$ there are only finitely many translations that can work. The test refers to smooth fibers on the proper model, not just smoothness at the generic base point.

**Proof.** First consider restrictions of global holomorphic two-forms $\xi$ on $N$. Over the base open the map from the family of complete curves to $B'\times E$ by $p$ is finite. Trace the three-form $u^2\eta\wedge\xi$ by this map. It is regular even over $u=\infty$ by the [absolute differential calculation](cyclic-prym-wave-moment.md#the-field-and-the-moment). Its trace is regular and divisible by $\omega$ on the product, so equals $\omega\wedge\beta$ for a two-form $\beta$ from $B'$ by properness of $E$. More precisely the part in base three-forms is zero at the generic point and the coefficients in base two-forms are constant on $E$.

The deck action $Y\mapsto\zeta Y$ induces $(U,V)\mapsto(\zeta^{-2}U,\zeta^{-3}V)$ and acts on $\omega$ by $\zeta$. Equivariance of trace therefore permits replacing $\xi$ by its deck average on the open. The average descends to a regular two-form on the family of $u$-lines compactified to $\mathbb P^1$, by proper trace. Hence it comes from the base. But on a general fiber of $p$ the sum of $u^2$ vanishes, by the missing terms of degrees eleven and ten in $F$. Thus $\beta=0$.

One can now restrict to the graph of $\Phi+T$ whenever the generic positions are distinct. For precision, the same zero follows for global input on every smooth fiber by constancy of its Gysin image. Here are the details, which also treat arbitrary input. Use $i_T:N_T\to N$. Over the smooth locus the Gysin maps
$$
                      (i_T)_*:H^2(N_T)\longrightarrow H^4(N)
$$
are flat with constant target. For $\sigma$ on $N_T$ the Gysin image is that of the restriction of a global holomorphic two-form. Indeed take the orthogonal complement of the kernel in the polarized variation, using a relative ample class for the polarization. The kernel is a subvariation (with the degree shift understood), and on the complement the map is injective into a constant system. Thus the projection of $[\sigma]$ there is invariant and of type $(2,0)$. By the global invariant cycle theorem and Hodge decomposition it is the restriction of a class of type $(2,0)$ on $N$. The smooth locus in the translation curve is connected, so the Gysin image of this restriction is also the image at a general translate.

Finally the moment factors through this Gysin class. Restrict its $(3,1)$ class to the open family, cup in Dolbeault cohomology with the regular absolute one-form $u^2\eta$, and integrate along the complete curves. This gives a holomorphic three-form on the base open. For a Gysin class it computes exactly the indicated sum up to the common normalization, by the projection formula, as in the [compact moment calculation](cyclic-prym-wave-moment.md#why-the-tests-factor-through-the-compact-wave-image). This proves the test.

In particular, for general translations in (1) the class of the displayed $\tau$ cannot be horizontal, even after finite base change in $e$. A horizontal section after such a change would lift and trace back to a compact input with (3).

## A special fiber design

There is a precise difference at a split fiber. If $p=\Phi$ generically has a distinguished section $u_0$ on $B'$, give that component a form $\xi$ from a smooth projective model of $B'$ and the others zero. Before the final trace the answer is
$$
                          u_0^2\,\Phi^*\omega\wedge\xi .
$$
A uniform assignment to all twelve sheets would cancel. After the full trace it is the correlation with $u_0^2$ that must survive. This gives a design problem for an enlarged family. Construct a splitting together with a base two-form that descends from a proper surface, then test the individual sums before averaging. A mere splitting, or merely adding elliptic points in independent directions, does not ensure a nonzero answer.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_addition.py
~~~

Use Python 3.10 or later, SymPy, python-flint 0.9 and Singular 4.4 on `PATH`. The checks cover the changes of variables, scalar identities and the two new compactness calculations. The general $a$ slice uses the [tripling replay](cyclic_prym_wave_tripling.py). The proper model, invariant cycle and trace arguments are for mathematical review.
