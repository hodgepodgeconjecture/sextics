# Switching K3 rulings in the protected equation

**Result for review.** On the [K3 surface](cyclic-prym-k3.md) there is a direct correspondence of degrees **14 and 18** between the two discriminant curves. It has multiplier **six in each direction** on the indicated holomorphic differentials. It removes two constant elliptic factors from the first curve. The switch gives the following rank-one problem equivalent to the [protected certificate](../../data/cyclic-triple-residual/instance.rec), with a further [separated right side](cyclic-prym-scaling.md).

## A four-variable test

Take independent variables $L,C,D,a$ and $k=5/7$. Use
$$
 \begin{aligned}
 A&=1+ak^2,& E&=kCD+2ak^2(1+C)D,\\
 J&=k(CD+D^3)+ak^2(1+C)^2D^2,& N&=C^6+D^6,\\
 S&=L^2+N,& M&=L^2+A,\\
 Q&=J^2 E^2 L^2-4SE^3 L-4J^3 M L^2-27S^2 M^2+18SEJML,\\
 f&=a^4(a+1/4)^5 L^2 Q .
 \end{aligned}
$$
Here $D$ is a coordinate and $A$ a coefficient of a cubic. They are unrelated to a certificate denominator or numerator.

For $H_i\in\mathbb C(L,C,D,a)$ and arbitrary poles, the test is
$$
 \boxed{\displaystyle
       \sum_{i=L,C,D,a}\left(\partial_i H_i-\frac{f_i}{6f}H_i\right)
          = \frac{Q_E}{Q},\qquad
       Q_E=2E J^2 L^2-12 S E^2 L+18 S J M L .}                         \tag{1}
$$
This is the label $u^4 T w$. The numerator $Q_E$ is a partial derivative **before** substituting the coefficients. In the operator on the left all substitutions are in force. The [scaling calculation](cyclic-prym-scaling.md) uses a larger set of labels. No rational primitive is known.

## The direct correspondence

First allow independent $A,E,J,N$. Set $H=A+EB+JB^2$ and
$$
 G=L^3+B^3L^2+HL+NB^3,\qquad
 \delta=\operatorname{disc}_L G,\qquad
 \delta'=\operatorname{disc}_B G=L^2 Q .
$$
Use the smooth projective curves
$$
     Z_B\colon z_B^6=\delta(B),\qquad
     Z_L\colon z_L^6=\delta'(L),\qquad
     \sigma_B=\frac{dB}{z_B},\qquad \sigma_L=\frac{dL}{z_L}.
$$
The [simple-root tests](cyclic-prym-k3.md#two-rulings-and-the-discriminant-curve) hold both for independent coefficients and after substitution. The curves are integral by the simple zeros. The first has genus 25, the second genus 19. In fact the second has eight simple branch zeros and two more branch orders 2 modulo six, at zero and infinity.

Use the cubic covariants
$$
 U=G_L^2-\tfrac32 G G_{LL},\quad V=2G_L U-3G U_L,\qquad
 U'=G_B^2-\tfrac32 G G_{BB},\quad V'=2G_B U'-3G U'_B .
$$
Here primes distinguish the two rulings. Use the polynomial and rational ratio
$$
       T=\frac{U^3\delta'-(U')^3\delta}{L^2},\qquad
       h=\frac{U V'}{U' V}.
$$
On general opens the incidence is just
$$
                         T=0,\qquad z_L=h z_B.                        \tag{2}
$$
Indeed $V^2=4U^3-27\delta G^2$ and likewise for the primes, so on $T=0$ we have $h^2=U'/U$, $h^3=V'/V$ and $h^6=\delta'/\delta$. This sets the two elliptic coordinates from the Hessian equal. The coefficient $U'$ is divisible by $L$, and the degrees of $T$ in $B,L$ are at most $18,14$ respectively by the displayed formulas.

For clarity the two degrees are attained after the protected substitution. The [replay](cyclic_prym_rulings.py) takes $C=1,D=2,a=1$ and evaluates first at $B=2$ and then at $L=2$. In each case the other coordinate is the variable of a univariate polynomial of the stated degree with no multiple roots and no common zeros with $BLG\delta\delta'UVU'V'$. These are exact rational calculations, hence prove the required open conditions. All components used in (2) dominate both curves. For instance a constant $L$ on a component over $B$ would give a constant factor root of $T$ in $L$ for all $B$. At such a root with the indicated nonvanishings, $U^3/\delta=(U')^3/\delta'$ cannot hold identically. At the twelve simple zeros in $B$ of $\delta$ it would force $U$ to vanish, whereas $U$ has $B$ degree at most six and is not identically zero there. For a constant $B$ the eight nonzero simple zeros of $Q$ similarly force $U'$ to vanish identically in $L$ since it has degree at most five. This also justifies the use of both finite algebras on rational differentials with arbitrary poles.

### Why the multipliers are constant

Normalize the incidence and take ordinary pullback and trace. Write $R$ for the map from $Z_L$ to $Z_B$ on differentials and $P$ for the reverse. We claim
$$
                      R\sigma_L=6\sigma_B,\qquad
                      P\sigma_B=6\sigma_L.                            \tag{3}
$$
Both maps commute with simultaneous multiplication of the roots by $\zeta=\exp(2\pi i/6)$. For the character $\zeta^{-1}$ the holomorphic lines on both curves have exactly the indicated generators. Indeed a numerator multiplying either differential must be polynomial by finite orders and constant by the order at infinity. On $Z_L$ the local orders of $L,z_L$ at zero are $3,1$ and at infinity are $-3,-5$, respectively. Pullback and trace preserve holomorphicity on smooth curves. Thus each trace has a scalar multiplier, rational in the parameters by the field formulas.

The two differentials have **equal norms**. To see this use the surface $K$ with $v^3=G$ and volume $\Omega=dB\wedge dL/v^2$. Over $Z_B$ take the common surface with maps $p_1$ to $K$ and $p_2$ to $Z_B$ times the elliptic curve $4x^3-y^2=27$. Use the elliptic point $(U/(z_B^2 v^2),V/(z_B^3 v^3))$ and $\eta=dx/y$. As in the [K3 computation](cyclic-prym-k3.md#an-upper-bound-on-the-picard-number),
$$
        p_2^*(\sigma_B\wedge\eta)=-p_1^*\Omega/3 .
$$
The first degree is six. The second degree is three, since on the genus-one fiber over $B$ the function $x$ has three double poles at the simple cubic roots and is regular elsewhere, whereas $x$ on the target has degree two. The ruling over $L$ gives the same degrees, with the opposite sign in the formula for the volume. Use smooth projective resolutions and integrate the forms against their complex conjugates. The two product norms agree, giving the asserted equality on the curves.

On a common smooth parameter open let $R\sigma_L=c\,\sigma_B$ and $P\sigma_B=d\,\sigma_L$. The traces are adjoint for the Hermitian forms by integration on the incidence, hence $c=\bar d$. As both multipliers are holomorphic functions of the parameters, they are constant. One may work on any connected analytic open where the algebraic maps spread, since these multipliers are rational.

To evaluate them, differentiate $T$ implicitly. The two scalars are
$$
 c=\sum_{L:T=0}-\frac{T_B}{h T_L},\qquad
 d=\sum_{B:T=0}-\frac{h T_L}{T_B}.
$$
For a squarefree univariate polynomial $F$ of degree $m$ the sum of a rational $g$ over its roots is $[x^{m-1}] (gF'\bmod F)/\operatorname{lc}(F)$ by interpolation. All divisions in these two expressions are permissible at the rational samples above. The replay gives six in both cases. There is no specialization assumption for an unknown primitive. The trace identities are rational identities proved at the generic point by the constancy argument and evaluated where the field formulas are defined.

### The two constant elliptic factors

In compact cohomology $H^1$ the $\zeta^{-1}$ character has dimension 10 on $Z_B$ and 8 on $Z_L$. For example the opposite holomorphic forms are $P_0(B)dB/z_B^5$, $\deg P_0\le8$, and $P_1(L)dL/z_L^5$, $\deg P_1\le7$ with $P_1(0)=0$. This follows by the same local orders.

Vary $a$ at fixed general $C,D$. The first eight successive derivatives starting with $\sigma_B$ span eight dimensions by the K3 calculation. They all come from the other curve by (3), because the algebraic correspondence commutes with the connection. Thus $R$ on the indicated character is injective, with image these eight dimensions. The composite $PR$ is 36 times the identity there, by (3) and differentiation. The replay also verifies the independent derivative minor 170 on $Z_L$ at the same prime and parameters.

For detail, on $Z_L$ use the polynomial reduction of the K3 calculation with $Q$ as denominator. At level $i\ge1$ write $F=L U_0 Q'+V_0 Q$ with $\deg U_0<8$. Differentiating $L U_0/(Q^{i-1} z_L)$ gives the reduction to
$$
                 V_0+\frac{6L U_0'+4U_0}{6i-5}
$$
at level $i-1$. A reduced nonzero polynomial numerator of degree at most seven cannot give an exact differential. A rational primitive in this character would be $P(L)/z_L$ with $P$ divisible by $LQ$, since it must be regular at every finite point. Its order at infinity would be at most $5-3\cdot9=-22$, whereas the differential has pole order at most 20.

The two missing directions are accounted for by the [elliptic endpoints](cyclic-prym-elliptic.md#coefficient-coordinates) on $Z_B$, with $p=H/B^6,\ n=N/B^6$, original sixth root $z_B/B^3$ and cube root $N^{1/3}/B^2$. The pullbacks of the elliptic holomorphic differential are independent. At $B=0$ the $y$ coordinate of the first point has order three with leading numerator $2B^9-9HB^3+27NB^3$. The point tends to a finite point with $y=0$. The second point tends to the origin with $x$ of pole order two. Thus the two pulled differentials have respective orders two and zero. They have character $\zeta$, and are flat classes after adjoining $N^{1/3}$ since the maps are to a fixed curve. Their pairings with $\sigma_B$ vanish by type and remain zero upon differentiation of $\sigma_B$. This identifies the two-dimensional annihilator of the image of $R$ in the opposite character.

## Moving a protected label

Write $B=1/r,\ C=c/r,\ D=d/r$ in the [26-label equation (4)](cyclic-prym-dual.md#moving-the-coordinate-with-the-graphs), and use $\chi^6=a^4(a+1/4)^5$. Then
$$
 dr\wedge dc\wedge dd=-B^{-4}dB\wedge dC\wedge dD,\qquad
                  z_{\mathrm{old}}=z_B/B^3 .
$$
The protected label $u^4Tw$ uses $(i,j)=(2,1)$ and multiplier $r^4$. The derivative with respect to $p=H/B^6$ gives $B^6\partial_H$ on the logarithm of the discriminant. Together the factors give $B\partial_H=\partial_E$ up to a common sign. Thus the test is exactness of
$$
          \partial_E\sigma_B\wedge\frac{dC\wedge dD\wedge da}{\chi},
      \qquad \partial_E\sigma_B=-\frac{\delta_E}{6\delta}\sigma_B .      \tag{4}
$$
Here $\partial_E$ acts on the family with independent coefficients, at fixed $B$.

Differentiate (3) at independent $E$. In the algebra on either side the two derivatives fix different ruling variables. Their difference on a relative differential $g\,dx$ is the relative exact correction $d_{\rm rel}(g\,\dot x)$ where $\dot x$ is the difference of the two derivatives of $x$. This is the product rule, as for the [earlier finite traces](cyclic-prym-traces.md#absolute-exactness-and-the-protected-density). All denominators from separating the roots remain units generically after the displayed substitutions, by the two sample tests. After substitution wedge with the common top form in the other three variables, which is closed and kills all horizontal terms. The corrections become absolute exact forms. Absolute pullback and trace commute with exterior differentiation. Consequently (4) is exact if and only if the same expression with $\sigma_L$ is exact. This argument also applies to sums of coefficient derivatives with weights depending only on $C,D,a$.

Finally $\partial_E\sigma_L=-Q_E\sigma_L/(6Q)$. Projection to the character of $1/(\chi z_L)$ gives exactly (1), after multiplying the equation by a nonzero constant. The sixth-root covers are independent by the distinct simple zeros of $Q$ in $L$ and the orders of $a^4(a+1/4)^5$ on the parameter line. The [fixed-member theorem](cyclic-prym-fixed.md) allows this one nonzero label. This proves equivalence with the original certificate.

## Replay

From the repository root run

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_k3.py"
python3 -B "$d/cyclic_prym_rulings.py"
~~~

Use Python 3.10 or later and SymPy. The exact replay checks the degrees, both rational trace evaluations, the second derivative minor, character counts and coordinate factors. This note and the replay were prepared with OpenAI Codex assistance. The correspondence arguments require mathematical review.
