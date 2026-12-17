# One interpolation on a double cover

**Criterion for review over the complex numbers.** In the [three-space test](cyclic-prym-three-values.md) one can always work over an extension of degree at most three of the parameter field. The test then asks for ordinary interpolation in a **single** space of top forms. There is a prescribed section to extend, even when the pencil has a base locus. All the local problems are soluble. The obstruction to gluing them lies in the sign summand for a double cover, in a space of dimension at least **67** in case of success.

For a double component one can prescribe cube roots on its pieces and try the linear test (4) before solving for the rest of the pencil. The [six-point construction](cyclic-prym-six-phases.md) changes the answer in characteristic zero on another field. We have no successful choice on the [fixed instance](../../data/cyclic-triple-residual/instance.rec). Prepared with OpenAI Codex assistance.

## A pencil and a section

Use the [unframed field](cyclic-prym-plane-trace.md) $\mathbf K$, discriminant $\Delta$, rational three-form $\Lambda$ and frame form $\Omega=r\Lambda$ with $r^6=\Delta$, absorbing constants. Let $Y$ be a smooth projective model of any finite extension of $\mathbf K$. Use additive notation for line bundles. Choose a rational section $e$ of a line bundle $H$ and regular sections
$$
        \delta=e^6\Delta\ \in H^0(6H),\qquad P\in H^0(2H),
        \qquad t=-P^3/\delta\ \text{ nonconstant}.
$$
Set
$$
        C=\delta-P^3,\qquad \Lambda_0=(\delta/e)\Lambda,\qquad
        \mathcal A=K_Y+3H,\qquad
        \mathcal I=\mathcal J\left(\tfrac12\operatorname{div} C\right).
$$
Here $\Lambda_0$ is regular in $K_Y+5H$. Indeed $\Omega=(er)\Lambda_0/\delta$ is regular on a smooth lift. Consequently
$$
                         v\Lambda_0\ge\lfloor 5v\delta/6\rfloor
$$
at every divisorial valuation, including the Jacobian on pulling back the differential. This is the [sixth-root order formula](cyclic-prym-three-values.md#orders-and-descent-to-the-three-spaces). The multiplier ideal $\mathcal I$ means that a section $\beta$ of $\mathcal A$ belongs to $\mathcal A\otimes\mathcal I$ exactly when $v\beta\ge\lfloor vC/2\rfloor$ for all such valuations. Trivialize the bundles by local units at the center.

There is a unique section $\sigma_P$ of $\mathcal A$ modulo $\mathcal I$ given by the following rule. Its **local lifts** $\beta$ are the solutions of
$$
 \boxed{\quad
 \begin{array}{ll}
    v(\beta-P^2\Lambda_0/\delta)\ \ge\ \lfloor vC/2\rfloor,
                    & vC>v\delta,\\
    v\beta\ \ge\ \lfloor vC/2\rfloor, & vC\le v\delta .
 \end{array}\quad}                                                     \tag{1}
$$
Use valuations centered on the open in question. The successful outcome is
$$
    \boxed{\quad \sigma_P\notin
     \operatorname{im}\left[H^0(Y,\mathcal A)\longrightarrow
                        H^0(Y,\mathcal A\otimes(\mathcal O_Y/\mathcal I))\right].\quad}       \tag{2}
$$
The connecting class belongs to $H^1(Y,\mathcal A\otimes\mathcal I)$. To prove (2) it suffices to rule out global sections by any selection of the tests (1). One can use an embedded resolution of the divisors with the pencil resolved for an exact test.

Existence of such data passing (2) is equivalent to existence of a certificate. For any given $t$ in the three-space test, first adjoin a root $p^3=-\Delta t$. Choose $e$ clearing the poles of $\Delta,p$ in the powers above, and set $P=e^2p$. One can take $H$ very ample by using a sufficiently large multiple of a fixed very ample bundle, with $e$ vanishing on the required divisors. Conversely the point below realizes the given $t$. In the existence direction from a successful divisor of degree $d$, the field of $Y$ can have degree at most $3d$ over $\mathbf K$, even including $p$. Use the actual point in the intersection with the generic plane cubic in the [marked cubic argument](cyclic-prym-frame-mark.md#the-marked-cubic-criterion), including the cube root $U$. For this point $(er)^2 x$ is already defined over that field by the [Hessian formula](cyclic-prym-frame-mark.md#calculation-of-the-pairing), since $SR=H(q)/(81r^2)$ in its normalization. This use of $H(q)$ denotes the binary Hessian in that formula.

## Why the local sections exist

Over a common finite extension carrying the frame and $b=\sqrt C$ use
$$
      \rho=er,\qquad x=-P/\rho^2,\qquad y=b/\rho^3,
      \qquad y^2=1+x^3 .
$$
The [two-open cochain](cyclic-prym-three-values.md#the-two-principal-parts) for the product of $\Omega$ with the elliptic $H^1(\mathcal O)$ generator is
$$
              \frac{x^2}{y}\Omega=\frac{P^2\Lambda_0}{\delta b}.
$$
Take this principal part at $t=-1$ and zero elsewhere. Work on a smooth projective Galois lift $M$ with the maps to $Y$, the frame and the elliptic curve resolved. Use an equivariant resolution for the Galois group over $Y$. The product class vanishes precisely if these principal parts are represented by a global rational top form. The same assertion holds on the inverse image of an open in $Y$, by the exact sequence for rational top forms modulo regular ones.

In particular take **any affine open** in $Y$. For $\pi\colon M\to Y$ the higher direct images $R^i\pi_*\omega_M$ vanish for $i>0$, by Stein factorization, Grauert–Riemenschneider vanishing for the birational map to the normalization in the covering field, and finiteness of the remaining map. Thus $H^1$ of the canonical sheaf on this inverse image is zero. A rational representative always exists there.

Multiply a representative by $b$ and average over the Galois group. After division by $b$ this still represents the same principal parts, since $b$ transforms by signs and $t$ is fixed. So we can use $\beta/b$ with $\beta$ a rational section of $\mathcal A$. Regularity of $\gamma/b$ over a valuation of $Y$ requires $v\gamma\ge\lfloor vC/2\rfloor$, by the differential order formula with the ramification index. Now $1+t=C/\delta$, so the required bounds are exactly (1). One can freely pass to higher models to check necessity. Conversely on a log resolution resolving $t$ they suffice by the logarithmic wedge argument in the three-space test.

Every such $\beta$ is regular. In the first row $3vP=v\delta$ and
$$
         v(P^2\Lambda_0/\delta)
             \ \ge\ 2v\delta/3+\lfloor 5v\delta/6\rfloor-v\delta
             \ =\ \lfloor v\delta/2\rfloor .
$$
The difference of two local solutions belongs to $\mathcal A\otimes\mathcal I$ and any addition from this sheaf preserves (1). This proves existence and uniqueness of $\sigma_P$, as well as the equivalence of (2) with the nonzero elliptic pairing.

### Both signs in a single space

A success requires
$$
               h^1(Y,\mathcal A\otimes\mathcal I)\ \ge\ 67 .           \tag{3}
$$
In fact the dimension on the left is $h^{2,0}$ in the sign of $b$ on a smooth model of the double algebra $b^2=C$. Use all components if split. This is the [cyclic cover computation](cyclic-prym-frame-mark.md#a-singularity-condition-on-the-cubic-cover) with order two. On a log resolution subtract the floor of half the full branch divisor from the twist $3H$ in the canonical sheaf. Apply Serre duality and local vanishing for the multiplier ideal. Equivalently use the sign summand of the canonical direct image, consisting of the regular forms $\beta/b$, and the same higher direct image vanishing as above.

To check the character use the full frame and sign torsors over $Y$, allowing a disconnected smooth lift and averaging the Lefschetz class. A frame change acts on $r$ by a sixth root $\lambda$ and the independent sign acts on $b$ by $\epsilon$. The holomorphic differential of $(x,y)$ transforms by $\lambda\epsilon$. On the threefold factors of the [compact transpose correspondence](cyclic-prym-frame-mark.md#the-compact-evaluation) the two protected signs transform by $\lambda,\lambda^{-1}$ respectively, since evaluation on the simultaneous frame and elliptic coordinates is unchanged. Their elliptic factors transform for the new mark by $(\lambda\epsilon)^{-1},\lambda\epsilon$, respectively. This uses the fixed isogeny between the two presentations of the elliptic curve, whose effect on either differential line is a nonzero scalar. Thus **both** products transform by $\epsilon$. The [marked-fiber injection](cyclic-prym-mark-fiber.md#a-whole-copy-of-the-pair-at-every-value) takes the 26 and 41 independent labels to independent holomorphic two-forms in this character, since success gives a nonzero value on the fixed quadratic. The frame-invariant forms descend to the smooth double model by normalized trace. This proves (3), including when different elements permute the components.

## Building a section on several components

Suppose $C=Q^2R$ with $Q$ cutting a reduced divisor $Z$ with no component in $\delta=0$, and write $2A$ for the class of $R$, with $A=3H-Z$. The generic conditions along $Z$ imply
$$
 \boxed{\quad
      \beta|_Z=\Lambda_0/P\qquad\text{in }\mathcal A|_Z .
 \quad}                                                               \tag{4}
$$
Indeed $\delta=P^3$ there and $P$ is generically nonzero. The indicated section on the right extends across all intersections, by local existence and reducedness. Failure to extend it from $Z$ to $Y$ suffices for (2) with **no** other hypothesis on $R$. When $\mathcal J(\operatorname{div}R/2)=\mathcal O_Y$ it is also necessary, since $\mathcal I=\mathcal O_Y(-Z)$ by the order formula. This applies in particular to reduced simple normal crossings $R$, independently of how it meets $Z$.

For prescribed $Z=\sum Z_i$ and one starting $P_*$ with $\delta-P_*^3$ divisible by $Q^2$, try cube roots of unity $\zeta_i$. Impose on the unknown $P\in H^0(2H)$
$$
                       P\equiv \zeta_i P_*\pmod {2Z_i}.
$$
Here the congruence means vanishing along the doubled divisor. These are linear constraints. They are necessary and sufficient for divisibility of $\delta-P^3$ by $Q^2$ with the specified values on the components. Indeed at a generic point the other two factors of the difference of cubes are units. Divisibility by all the squares implies divisibility by their product on the smooth model. Check also that $t$ is nonconstant. For the second linear test require a **single** $\beta\in H^0(\mathcal A)$ with
$$
                  \beta|_{Z_i}=\zeta_i^{-1}(\Lambda_0/P_*)|_{Z_i}.
$$
An inconsistency gives a success. In particular a dependence of the restriction functionals can be used even when every individual component admits extension. When only this test is used the obstruction lies in $H^1(K_Y+A)$, by the restriction sequence. For example if $A$ is big and nef the partial test on $Z$ alone always extends, by Kawamata–Viehweg vanishing. In that case singularities of $R$ must enter any success.

## Replay

With Python 3.10 or later and SymPy run

~~~sh
d=research/cyclic-triple-residual
for t in three_values double_interpolation; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The second replay tests the order formulas with common base orders, the two characters, and the [example](cyclic-prym-six-phases.md) by polynomial identities and linear algebra. The geometric results and the rank assertion require review.
