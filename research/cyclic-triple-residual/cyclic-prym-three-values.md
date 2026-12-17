# Three subspaces on the unframed line field

**Criterion for review on the fixed sextic.** The [plane test](cyclic-prym-plane-trace.md) can be made without the plane, the four functions or the choice of a power map. Use three subspaces in one space of twisted top forms. A single failure of linear interpolation would suffice. The weights at $0,-1,\infty$ are **$2,3,1$**, with a discriminant correction before rounding.

Here $\mathbf K$ is the field of unframed weighted lines. Retain its rational discriminant $\Delta$ and its rational three-form $\Lambda$ from the [same chart](cyclic-prym-plane-trace.md). Thus $r^6=\Delta$ and $\Omega=r\Lambda$ on the frame up to a nonzero constant. Choose **one nonconstant algebraic function** $t$ over $\mathbf K$. Take a smooth projective model $Y$ of $\mathbf K(t)$ on which $t$ defines a morphism to $\mathbb P^1$, with the union of
$$
                  D=\operatorname{div}\Delta,\qquad
                  F_0,\ F_-,\ F_\infty
$$
supported on a simple normal crossings divisor. The $F_i$ are the full fibers over $0,-1,\infty$ including multiplicities. Use the signed divisor $D$, including poles. Let $A_0,A_-,A_\infty$ be the sections of $L=t^*\mathcal O(1)$ in ratios $t:1+t:1$. Set
$$
 \begin{aligned}
 J&=K_Y+\lceil D/6\rceil,\qquad (m_0,m_-,m_\infty)=(2,3,1),\\
 Z_i&=\lceil D/6\rceil-\lceil (D-m_i F_i)/6\rceil,\qquad
                      0\le Z_i\le F_i,\\
 W&=H^0(Y,J+L),\qquad W_i=H^0(Y,J+L-Z_i).
 \end{aligned}
$$
In particular $\Lambda\in H^0(Y,J)$ by regularity of $\Omega$ and the order calculation below. Rescaling $\Delta$ by a sixth power just changes the trivializations.

For this choice of $t$ the test for success is
$$
 \boxed{\qquad
 A_0\Lambda\ \notin\ (W_0\cap W_-)+(W_0\cap W_\infty).
 \qquad}                                                            \tag{1}
$$
Equivalently, find functionals $\lambda_i\in W_i^\perp\subset W^*$ with
$$
                  \sum_i\lambda_i=0,\qquad \lambda_-(A_0\Lambda)\ne0.  \tag{2}
$$
In fact $A_0\Lambda\in W_0\cap(W_-+W_\infty)$ since $A_0=A_--A_\infty$. For the equivalence take a linear functional vanishing on the right side of (1) and nonzero on the left. It is expressible both as a sum from $W_0^\perp,W_-^\perp$ and as a sum from $W_0^\perp,W_\infty^\perp$. Subtract. Conversely (2) gives the separating functional $\lambda_-$.

Existence of a $t$ passing (1) is equivalent to the [protected certificate](../../data/cyclic-triple-residual/instance.rec). A successful degree-$d$ divisor permits $[\mathbf K(t):\mathbf K]\le3d$. For a fixed $t$, (1) tests the actual elliptic pairing. Unlike a test requiring a chosen plane map, it needs no ampleness hypothesis on the mark. We have no success on the characteristic-zero field. See also [the deformation calculation](cyclic-prym-mark-change.md) and [the two polynomial solutions on the chart at five](cyclic-prym-mark-five.md). Prepared with OpenAI Codex assistance.

## The two principal parts

Take $E\colon y^2=1+x^3$ and $t=x^3$. On $E$ the function $x^2/y$ has simple poles at the three points over $-1$ and at the origin over infinity, and
$$
                      \frac{x^2}{y}\frac{dx}{y}=\frac23\frac{dy}{y}.
$$
Use its principal parts over $-1$ only. Their class generates $H^1(E,\mathcal O_E)$, since the residue sum against the invariant differential is $2$. Use a common finite field extension of $\mathbf K(t)$ carrying the frame and the elliptic point, and a smooth projective model $M$ mapping to the frame, $E$ and $Y$. It suffices to use a single component. All choices of the two lifts change the differential and frame form only by constants, and further covers preserve nonvanishing by trace.

By the [elliptic pairing criterion](cyclic-prym-mark-fiber.md#the-fixed-input-and-its-minimal-operator) we want the product of the pulled back $H^1(\mathcal O)$ class with $\Omega$ to be nonzero in $H^1(M,\omega_M)$. Indeed this is Serre dual to testing against $H^{0,2}(M)$. Take zero away from $-1$. Near $-1$ represent the product by
$$
           h\Lambda,\qquad h=r\,x^2/y,\qquad
           h^6=\Delta\,t^4/(1+t)^3.
$$
On the overlap of the inverse images of the two opens of $E$ excluding infinity and the points over $-1$ respectively, this top form is regular. The class vanishes exactly when some rational top form $\gamma$ agrees modulo regular forms with these local ones. This follows from the exact sequence of rational top forms modulo regular top forms, or directly by gluing the corrected forms.

One can take $\gamma=h\alpha$ with $\alpha$ a rational top form on $Y$. To prove this pass to the Galois closure and an equivariant resolution. Divide a solution by $h$ and average all conjugates. The local conditions after multiplying back by $h$ are preserved since each conjugate of $h$ differs by a constant sixth root of unity. The average descends by separability. The field trace argument also allows any prescribed finite extension containing $\mathbf K(t)$ in the test.

### Orders and descent to the three spaces

For a rational top form $\theta$ on $Y$ and $h^6=H$, regularity of $h\theta$ above a prime with ramification index $e$ requires
$$
           e(\operatorname{ord}\theta+1)-1+e\,\operatorname{ord}H/6\ge0,
       \quad\text{or}\quad
           \operatorname{ord}\theta\ge-\lceil\operatorname{ord}H/6\rceil .
$$
Take a resolution dominating the normalization, so all prime tests downstairs are necessary. They suffice when the support of $\operatorname{div}H$ has simple normal crossings. Locally write the form with logarithmic differentials on those components. After multiplication by $h$ the coefficient has strictly positive order on every prime above the support, by the same inequalities for the exponents of the local parameters. The logarithmic wedge can cost only one order. Elsewhere ordinary pullback is regular. This also proves the assertion about $\Lambda$ by using $r$.

For our $h$ the divisor of $H$ is
$$
                  D+4F_0-3F_--F_\infty .
$$
Near $-1$ impose the bound on $\alpha-\Lambda$, elsewhere on $\alpha$. Its ceiling after division by six is
$$
                  \lceil D/6\rceil+F_0-Z_0-Z_--Z_\infty .
$$
Since the three fibers are disjoint, the simultaneous conditions are exactly
$$
               A_0\alpha\in W_0\cap W_\infty,\qquad
               A_0(\Lambda-\alpha)\in W_0\cap W_- .
$$
Thus failure of interpolation is the desired nonzero pairing. The [compact evaluation](cyclic-prym-frame-mark.md#the-marked-cubic-criterion) and [degree bound](cyclic-prym-plane-trace.md#degree-from-one-successful-divisor) give both directions of the existence assertion, already using the original $t_0$ of the latter argument.

## Testing before resolution

One can use any model with a line bundle carrying the sections $A_0,A_\infty$, with ratio $t$, and $A_-=A_0+A_\infty$. Include all their common zeros. For a divisorial valuation $v$ use a regular local trivialization at its center and put $b=\min(vA_0,vA_\infty)$. For a rational twisted three-form $G$ test membership in $W_i$ by
$$
         \boxed{\quad v(G)\ \ge\
              \left\lfloor\frac{m_i v(A_i)+(6-m_i)b-v(\Delta)}{6}
                \right\rfloor .\quad}                                \tag{3}
$$
The left side uses the order of the **pulled-back differential** with its Jacobian. On principalizing the common ideal, one subtracts $b$ from the orders of all three sections and from that of $G$. This gives (3) from the definition. For the exact test it suffices to use the prime divisors of a model as in (1) dominating the chosen model, with the common ideal principalized. Equivalently one may use all divisorial valuations. Further resolutions preserve each bound by the logarithmic argument, using the local sixth powers $\Delta$ times inverse powers of the relevant fiber equations.

In particular, **a finite selection of extra valuations can already certify noninterpolation**. Start with the codimension-one bounds on a normal projective model, so the spaces are finite dimensional by coherence of the corresponding divisorial sheaves. Adding only some exceptional bounds gives larger spaces. Nonmembership for those larger spaces suffices. Membership there gives no converse without the rest of the bounds.

### A required rank of 26

A successful test forces
$$
 \dim\frac{W_0\cap(W_-+W_\infty)}
              {(W_0\cap W_-)+(W_0\cap W_\infty)}\ \ge\ 26.             \tag{4}
$$
Indeed all 26 protected $(3,1)$ classes of $T$-character $\omega^2$ go under the [frame transpose](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic) to forms $\Omega_j$ times the same elliptic $H^{0,1}$ line. This follows by type and elliptic rotation. Under change of frame the elliptic coordinate changes by the inverse automorphism in the evaluation. Hence all $\Omega_j$ transform by the same character as $\Omega$. Their ratios to $\Omega$ descend to $\mathbf K$ by the [frame group calculation](frame-cover-connectivity.md). Use $\Lambda_j=(\Omega_j/\Omega)\Lambda$.

On $M$ the pullback from this product correspondence, if nonzero on our class, is injective on all 67 protected directions by the [single-support rank theorem](cyclic-prym-single.md) applied to its transpose and by conjugation. The maps between the two elliptic presentations can be taken to be isogenies by the [explicit changes of coordinates](cyclic-prym-frame-mark.md#calculation-of-the-pairing). An inverse up to a scalar is a rational correspondence. Thus the 26 products are independent in $H^1(M,\omega_M)$. The same interpolation proof applies linearly to any combination. This gives (4) and requires the 26 classes $A_0\Lambda_j$ themselves to remain independent in this quotient.

## Verification

Run with Python 3.10 or later and SymPy.

~~~sh
d=research/cyclic-triple-residual
for t in plane_trace three_values; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The second replay checks the rational functions, orders with signed divisors, changes of trivialization and a small positive example. The cohomological, valuation and rank arguments require mathematical review.
