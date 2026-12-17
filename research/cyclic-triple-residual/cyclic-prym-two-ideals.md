# Splitting the discriminant in two different degrees

**Criterion for review over $\mathbb C$.** One can prescribe a divisor for the triple part and another for the double part, then solve a linear system for the two residual sections. On the [unframed line field](cyclic-prym-three-values.md) the two extension tests have coefficients $1/3,1/2$. They use **the same space of top forms**. No roots need be adjoined to the field of the parameter in the actual test. This gives a way to try [changes of phase](cyclic-prym-six-phases.md) with a moving coefficient. No choice passing the test is known for the [protected member](../../data/cyclic-triple-residual/instance.rec). Prepared with OpenAI Codex assistance.

## Two linear systems

Use $Y,e,H,\delta=e^6\Delta,\Lambda_0=(\delta/e)\Lambda$ as in the [double-cover calculation](cyclic-prym-double-interpolation.md). Here $Y$ can already be a smooth projective model of $\mathbf K(t)$ if $t$ is given. In that case take $e$ clearing the poles of $\Delta$ and $\Delta t$. We write $H^0(D)$ for sections of a line bundle in additive notation.

Take nonzero sections $P,Q$ of line bundles $D_P,D_Q$. First seek
$$
           \boxed{\quad \delta=P^3 A+Q^2 B,\quad
              A\in H^0(6H-3D_P),\quad B\in H^0(6H-2D_Q).\quad}        \tag{1}
$$
Require $t=-P^3 A/\delta$ nonconstant. The following **inconsistency** suffices for a certificate. Put $W=K_Y+5H$ and test
$$
          \boxed{\quad \Lambda_0\notin
             P H^0(W-D_P)+Q H^0(W-D_Q).\quad}                         \tag{2}
$$
This uses only generic points of components. One can impose a nonzero multiplicity on either side without specifying the other, by taking the other to be one and using the additional conditions below.

For instance choose the bundles and a list of components cut by $Q$, and solve $\delta=P^3 A$ on the doubled divisor. For fixed $P$ this is linear in $A$, with $B$ recovered by division. Then (2) asks for failure of just $\Lambda_0=P\beta$ on the divisor of $Q$, with $\beta$ a **global** section in the indicated degree. One can also start with $P$ and the tripled divisor. There is a useful restriction if $P,Q$ have no common component. The obstruction to interpolation in (2) belongs to
$$
       H^1(K_Y+5H-D_P-D_Q),\qquad
       5H-D_P-D_Q=\tfrac13(6H-3D_P)+\tfrac12(6H-2D_Q)
$$
in rational line-bundle notation for the last equality. Indeed local interpolation holds by the proof below. Use the Koszul sequence for $P,Q$. In particular if the displayed residual class is big and nef, this partial test always interpolates. In the six-component example it is pulled back from the plane.

## All the exceptional conditions

Set $L=P^3 A$ and $C=Q^2 B$, so $L+C=\delta$, and put $\mathfrak b=(L,C)$ in local frames. Arbitrary $L=-\delta t,\ C=\delta(1+t)$ are allowed. The success criterion for this $t$ is exactly
$$
 \boxed{\quad
 \Lambda_0\notin H^0(W\otimes\mathcal I_L)
                         + H^0(W\otimes\mathcal I_C),\qquad
 \begin{aligned}
  \mathcal I_L&=\mathcal J((L)^{1/3}\mathfrak b^{1/2}),\\
  \mathcal I_C&=\mathcal J((C)^{1/2}\mathfrak b^{1/3}) .
 \end{aligned}\quad}                                                  \tag{3}
$$
In this notation the exponents are multiplier ideal coefficients. For a valuation write $l=vL,\ c=vC,\ m=\min(l,c)$. A proposed global splitting is $\beta+(\Lambda_0-\beta)$. The bounds, using the order of the pulled-back top form, are
$$
     v\beta\ge\lfloor l/3+m/2\rfloor,\qquad
     v(\Lambda_0-\beta)\ge\lfloor c/2+m/3\rfloor .                     \tag{4}
$$
Use the primes on a common log resolution principalizing $\mathfrak b$. Testing all divisorial valuations gives the same result. The intersection ideal is $\mathcal J((L)^{1/3}(C)^{1/2})$, by taking the larger bound. The sum ideal is $\mathcal J(\mathfrak b^{5/6})$. In fact on the log resolution the remaining two factors after the common one have disjoint supports, so these statements for intersection and sum hold before pushing down. For the sum use local vanishing of the first higher direct image for the intersection multiplier ideal formula. Since $v\delta\ge m$ and $v\Lambda_0\ge\lfloor 5v\delta/6\rfloor$, local membership in the sum is automatic.

For (3), on a common smooth lift use $u^3=L,\ w^2=C,\ \rho=er$ and the elliptic point $x=-u/\rho^2,\ y=w/\rho^3$. The [elliptic principal part](cyclic-prym-three-values.md#the-two-principal-parts) at $t=-1$ is
$$
                  \frac{x^2}{y}\Omega
                    =\frac{1}{u w}\,\frac L\delta\Lambda_0 .
$$
A correcting rational top form can be taken as $\beta/(uw)$ by multiplying by $uw$ and averaging on a Galois closure. For $\gamma/(uw)$ regularity requires $v\gamma\ge\lfloor l/3+c/2\rfloor$ by the [logarithmic order argument](cyclic-prym-three-values.md#orders-and-descent-to-the-three-spaces). If $c>l$ then $v\delta=l$, the value is $t=-1$, and replacing $(L/\delta)\Lambda_0$ by $\Lambda_0$ changes the numerator by order at least
$$
             c-l+\lfloor 5l/6\rfloor\ \ge\ \lfloor l/3+c/2\rfloor .
$$
If $c\le l$ one uses zero as the principal part. This includes $c=l$ with cancellation in $\delta$. In either case the other inequality in (4) is automatic by the order of $\Lambda_0$. This proves (3), including the regularity of $\beta$ in $W$. Dropping to the two bounds $v\beta\ge vP$ and $v(\Lambda_0-\beta)\ge vQ$ at all divisors of $Y$ proves sufficiency of (2).

Even the existence of data satisfying (1) and (2) is equivalent to the protected problem if fields and line bundles can vary. For necessity use a successful lift with both frame and elliptic point defined, and resolve its map to $E$. Take $H$ pulled back from the origin divisor of $E$ and $\rho$ the section cutting out the inverse image of the origin. Use $e=\rho/r,\ P=-\rho^2 x,\ Q=\rho^3 y,\ A=B=1$. These are regular $P,Q$ with no common zero. The two ideals in (3) are just $(P)$ and $(Q)$. Thus (2) holds. This existence argument does not keep the original field or an ample $H$.

## A moving coefficient on the divided chart

In $y^2=1+x^3$ the duplication formula gives
$$
 x([2]\,(x,y))=\frac{x(x^3-8)}{4(1+x^3)},\qquad
 [4(1+x^3)]^3+[x(x^3-8)]^3=(x^6+20x^3-8)^2 .
$$
This has the same pattern of a difference of cubes and a squared sextic as the six-component example. Here one of the two cubes is exactly the denominator of the quotient parameter, so that the other choice with this denominator gives the constant value $-1$.

For the actual [divided chart](cyclic-prym-frame-surface.md) write $\delta=12p^3+81q^2$ and $t_0=-12p^3/\delta$. Work first in the field and clear denominators as above. Choose an auxiliary nonzero function $a$, set $s^2=-3$ and use the quartics $\phi_\pm$ and sextic $Q_6$ of [the example](cyclic-prym-six-phases.md). Adjoin a solution of
$$
                   Q_6(z)^2/\phi_+(z)^3=q^2/a^2 .
$$
Changing the cube $12p^3$ to $12p^3(\phi_-/\phi_+)^3$ gives
$$
 \begin{aligned}
 L&=12p^3(1-12s q^2/a^2),\qquad
 C=q^2(81+144s p^3/a^2),\\
 t&=t_0+\frac{144s p^3 q^2}{\delta a^2},\qquad
                  1+t=(1+t_0)\left(1+\frac{16s p^3}{9a^2}\right).
 \end{aligned}                                                       \tag{5}
$$
Thus this phase construction needs no $z$ in (3). Take nonconstant $t$ and avoid identically vanishing denominators. For $a^{-1}$ specializing to zero with $p,q,\delta$ units it reduces to $t_0$ at five. The constant-multiple change of $1+t_0$ still uses the original direction alone. The [moving hyperplane theorem](cyclic-prym-moving-hyperplanes.md) explains the limitation of any such reparameterization for a general spatial hyperplane. It gives no conclusion for a fixed special hyperplane or for arbitrary $a$. To try (5) in (2), seek a cube factor of $a^2-12s q^2$ and a square factor of $81a^2+144s p^3$, keeping track of the common denominators in $\delta$ as well.

## Verification

Run `python3 -B research/cyclic-triple-residual/cyclic_prym_two_ideals.py` with SymPy. The [replay](cyclic_prym_two_ideals.py) checks the orders including cancellation, the two identities for duplication and (5). The cohomological equivalence and vanishing arguments require review.
