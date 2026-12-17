# A moving point with nonzero class modulo every adjoint

**Construction for review, in characteristic zero.** Take the [full wave system](cyclic-prym-wave-system.md) and the single point $t=C$ on the curve $Y^6=p(v)$, with $Y_t^6=p(C)$. Write $\mathcal I$ for the sum of the wave image and the seven third-order adjoint images on $K=\overline{\mathbb C(A,B,C)}$. There are closed residue forms $b$ for which
$$
                     \mathcal R(C,b)\ne 0\pmod{\mathcal I}.
$$
One can take a logarithmic form or whole spaces of **holomorphic two-forms**. The latter give arbitrarily many independent classes, already using this one moving position. These examples have an extra covering character. Their construction does not give the prescribed $M$ in [equation (8)](cyclic-prym-wave.md#the-moving-term). Prepared with OpenAI Codex assistance.

## Examples

Identify a triple $b$ with $\iota_b(dA\wedge dB\wedge dC)$. Only $b_C$ is used. A first example is
$$
                         \frac{dA\wedge dB}{(A-1)(B-2)} .               \tag{1}
$$
For a positive integer $d\ge3$ put
$$
 L_i=B-2-i(A-1)+1009i^2,\qquad f=\prod_{i=1}^d L_i,\qquad
 z^2=f^2+\epsilon(1+A^{2d}+B^{2d})
$$
with $\epsilon\in\mathbb C$ transcendental over $\mathbb Q$. For every polynomial $q\in\mathbb C[A,B]$ of total degree at most $d-3$ use
$$
                b(q)=\frac{q(A,B)}{z}\,dA\wedge dB.                    \tag{2}
$$
These are holomorphic on the smooth projective double plane. Smoothness of the branch curve holds for the generic pencil since the other endpoint is smooth. Locally the square root cancels against a differential along the branch, and at infinity the canonical degree is $d-3$ by the double cover formula. In particular (2) is closed when pulled back to the three-parameter field. The map
$$
     q\longmapsto \mathcal R(C,b(q))\pmod{\mathcal I}
$$
is injective. For $d=14$ this gives 78 independent classes.

Here and below independence is over the constants. These assertions concern the quotient **before** adjoining moving contributions to the denominator space. As classes in the further quotient of (8), the examples are zero by construction. For instance one can use the [first-order formula (1)](cyclic-prym-wave-system.md#moving-term-with-the-elliptic-projection-already-taken) with $u=b_C$ to compute them.

## The slice over the $C$-line

First fix $A=a,B=b_0$ equal to $1,2$ or any integers congruent to that pair modulo 1009. Use a smooth open of the $C$-line. Write $\delta$ for $Y\mapsto\zeta Y$ with $\zeta$ a primitive sixth root. As in the [ten-class calculation](cyclic-prym-wave.md#the-ten-relative-classes), write $\sigma$ for the map to the fixed elliptic curve with coordinates $(I/Y^2,J/Y^3)$, $m$ for its degree, and
$$
            \pi=1-\sigma^*\sigma_*/m .
$$
It is a rational self-adjoint projector commuting with the rotation since the map is equivariant. Let $\Pi$ be its product with the rational projector onto the two primitive sixth-root characters. In the $\zeta^{-1}$ character the image of $\Pi$ has dimension nine. There are two facts on this line.

1. The vectors $[\phi],\partial_C[\phi],\ldots,\partial_C^8[\phi]$ span that image.
2. $p(C)$, meaning evaluation at $v=C$ including the variation of the coefficients, has twelve simple roots. At each such value of $C$ the polynomial in $v$ is squarefree.

For the first fact take the relative matrix at $C=3$ modulo 1009 and denominator $p^8$ as in [matrix (4)](cyclic-prym-wave.md#the-ten-relative-classes). The columns are the 87 exact columns, nine derivative columns in increasing order scaled by $6^j$ for derivative $j$, and the elliptic column. The determinant is $884$. As an independent check at $(1,2,3)$, differentiate before evaluation and reduce over $\mathbb Q$. At pole $j$ replace $g\phi/p^j$ by $(g-t'p+(j-5/6)tp')\phi/p^j$ with $t=-6g/((6j-5)p')\bmod p$. The numerator is divisible by $p$ and the difference is exact. At the end the ten columns in powers $v^0,\ldots,v^9$ have minor $830$ modulo 1009. For the second fact the degree, squarefree and coprimality checks are made over the same finite field. Both tests lift as nonvanishings since the required leading coefficients are nonzero modulo the prime. The invariants $I,J$ cannot vanish together on a smooth fiber polynomial since this would give a multiple root of $p$. Thus $\sigma$ extends in a neighborhood of the collisions in the second fact. One can also use the homogeneous coordinates $[IY:J:Y^3]$ at a branch point, with the respective scalings of $I,J,Y$ by degrees $4,6,2$ at infinity on the base of the cyclic cover.

A consequence of the first fact is useful after **any finite base change of this line**. On a smooth projective compactification of the family the image of $\operatorname{Pic}^0$ by restriction to the generic curve has zero $\Pi$ component, up to isogeny. To see it on cohomology, restrict holomorphic one-forms from the compactification. Their classes are flat, and projection to the two characters after $\Pi$ preserves holomorphy and flatness. A flat class in the $\zeta^{-1}$ holomorphic line would be proportional to $[\phi]$, impossible by independence of the class and its first derivative. A flat holomorphic class in the other character pairs to zero with $[\phi]$ and hence with all nine derivatives. The pairing is perfect between the projected characters by self-adjointness. This proves zero restriction after projection on holomorphic one-forms, and conjugation gives the rest of degree one. The assertion on $\operatorname{Pic}^0$ follows by the tangent map. The same argument works on an open of a finite cover since its map to the line is generically étale.

## A transverse collision gives the obstruction

On the line take the finite cover carrying $P=(C,Y_t)$ and put
$$
       \nu=\frac{Y_t\,dv}{(v-C)Y},\qquad
       V=\Pi H^1_{\mathrm{dR}}(\text{proper curve})_{\zeta^{-1}} .
$$
On every further finite extension of the function field of the line,
$$
                        \pi\nabla_C[\nu]\notin\nabla_C V .              \tag{3}
$$
The left side is of the second kind in cohomology by the constant residues. We give the argument because nonzero relative coefficients alone would not prove (3).

Suppose $\pi\nabla_C[\nu]=\nabla_C w$ with $w\in V$. Then $\pi[\nu]-w$ gives a flat cohomology class of a punctured curve on an open of a finite cover. Take the punctures to include the six sections and all preimages involved in $\sigma^*\sigma_*$. Shrink the open and pass to a finite cover so the distinct punctures are disjoint sections. One can freely enlarge the puncture set. Indeed the proper second-kind classes inject into the field cohomology, and the same holds for the de Rham cohomology of a smooth open curve by localization. Thus the flat identity holds on the punctured family.

Make the base affine. This flat class comes from $H^1$ of the total open complex surface. In the Leray sequence the obstruction would be in $H^2$ of the base with constant coefficients, which is zero. Here we use the ordinary smooth family of compact curves with disjoint marked sections, locally topologically trivial also after removing the sections. The residue sequence on a smooth projective compactification of the surface now shows that the residue divisor on the horizontal sections has cohomology class in the span of vertical boundary divisors. Indeed the Gysin map sends the full residue vector of a degree-one class to zero. Blowups to arrange normal crossings can all be made over the omitted fibers.

The horizontal residue vector is the divisor $\pi\sum_{j=0}^5\zeta^{-j}\delta^j P$. The operations in $\pi$ include ramification multiplicities on pullback. The vertical span is defined over $\mathbb Q$, so one can add the coefficientwise conjugate and clear denominators. Consequently for
$$
      D=(m-\sigma^*\sigma_*)\sum_{j=0}^5
                   (\zeta^j+\zeta^{-j})\delta^j P
$$
some positive multiple on the generic curve is the restriction of a class in $\operatorname{Pic}^0$ of the compactification. In detail the integer combination of horizontal classes lies in the rational vertical span, by rational linear algebra. Clear the vertical denominators and kill possible integral torsion in degree two. The resulting line bundle has zero integral first Chern class. Since $D$ lies in the image of $\Pi$ up to isogeny, the preceding $\operatorname{Pic}^0$ calculation implies $D$ is torsion.

At a root $C_*$ of $p(C)$ all six points coalesce. Their coefficients sum to zero. The family of Jacobians is smooth there, so a torsion section vanishing there is identically zero on the connected cover, by étaleness of the torsion group. This applies also if one takes a further cover, or one can descend the asserted torsion to the original point field.

But the local Abel integral is nonzero. With $y=Y_t$ a local parameter at the collision, integrate $\phi$ in the fiber from the nearby branch point to $P$. The expansion starts with
$$
                 \frac{6 y^5}{5p'_*(C_*)},
$$
where the prime means $v$-derivative of the polynomial at $C=C_*$. Indeed $dv/Y=6Y^4dY/p'(v)$ along the fiber. The integral for $\delta^j P$ is multiplied by $\zeta^{-j}$. Thus the sum in $D$ multiplies the first integral by six and $m-\sigma^*\sigma_*$ contributes $m$, since $\phi$ traces to zero. These are integrals in a local lift of the Abel map through zero, where the zero section has zero lift. This contradicts torsion and proves (3).

## Taking the two residues on the base

For (1) suppose $\mathcal R(C,b)$ belongs to $\mathcal I$. By the [connection description](cyclic-prym-wave.md#operators-from-the-curve) this would put
$$
                  \frac{\pi\nabla_C[\nu]}{(A-1)(B-2)}
$$
in the sum of the three connection images on the proper trace kernel. Trace the input classes down to $\mathbb C(A,B,C,Y_t)$, dividing by the degree. This is allowed because trace commutes with the connection by the product rule in a basis. At the generic point of the line $A=1,B=2$ the root $Y_t$ is a unit and the connection on the proper curves is regular. Use the two formal coordinates $A-1,B-2$. Over the slice field containing $Y_t$ trivialize the two normal connections by formal Taylor transport. Explicitly solve for a horizontal frame in the first coordinate and then in the second, with initial frame on the slice. Flatness makes these choices compatible and leaves the $C$ connection independent of both normal coordinates.

Expand the rational inputs as iterated Laurent series in the two coordinates in this frame. The coefficient of the product of inverse first powers vanishes on each normal derivative. On a $C$ derivative it is a $C$ derivative in the slice connection. The numerator on the left is regular there, so its constant coefficient is exactly the class of (3). This is the contradiction. The same argument works for two independent affine coordinates transverse to any of the indicated lines, including a nonzero constant Jacobian, and with regular multipliers nonzero generically along the line.

## From logarithmic to holomorphic residues

Assume some nonzero $q$ gives zero modulo $\mathcal I$ in (2). We can descend this relation to the rational parameter $\epsilon$ over $\mathbb C_0=\overline{\mathbb Q}$, keeping $q$ nonzero. Here are the details so specialization of a primitive does not require a pole bound.

First trace the finite identity down to $\mathbb C(A,B,C,z,Y_t)$. Coefficients of $q$ are constants. Normalize one of them to one. The point class and the operators are defined over $\mathbb C_0(\epsilon)$ with the indicated radicals. The two radical extensions have degrees two and six and are independent. For the sixth root one can use the simple zeros as a polynomial in $C$ over the other variables by the slice test, unchanged after adjoining $z$. The double plane is smooth with nonempty branch. Clear denominators in the radical basis of the finitely many rational inputs. The equations on their constant coefficients are algebraic over $\mathbb C_0(\epsilon)$ with nonvanishing conditions on denominators. Hence they have a solution over a finite extension of this field by the Nullstellensatz. Taking normalized trace over the constant extension again preserves the coefficient one and gives a relation over $\mathbb C_0(\epsilon)$ with the radicals. This uses the linearity of the connection and of the moving term in $q$.

Rescale the entire relation by a power of $\epsilon$ so $q$ is regular at zero with a nonzero limit $q_0$. Expand $z=f+O(\epsilon)$ in the spatial function field, retaining $Y_t$. The three connections are independent of $\epsilon$ and commute with Laurent coefficient extraction, allowing **arbitrary poles** of the other inputs at zero. The constant term gives zero modulo $\mathcal I$ for the residue form
$$
                         \frac{q_0(A,B)}{f}\,dA\wedge dB .
$$
At $L_i=L_j=0$ for $i\ne j$ one has $A=1+1009(i+j)$ and $B=2+1009ij$. No third line passes through this point. These are exactly the congruences needed for (3), and the two normal coordinates can be taken to be $L_i,L_j$. The residue argument forces $q_0$ to vanish at each intersection. On each line this gives $d-1$ distinct zeros of a polynomial of degree at most $d-3$. Thus every $L_i$ divides $q_0$, which is impossible. This proves injectivity.

## What is still needed

The point moves and the effect persists after taking adjoints. The forms (2) also introduce a freely chosen double cover. In particular averaging over $z\mapsto-z$ while fixing $Y_t$ kills them. One needs a relation surviving descent to the specific field and character of $M$. Specializing the double plane alone gives no such descent. The construction tests the full moving term and provides an example where it is essential.

Run `python3 -B research/cyclic-triple-residual/cyclic_prym_wave_system.py` using SymPy and python-flint. The [slice check](cyclic_prym_wave_system.py) uses both a recurrence and a binomial expansion for the derivatives. The rank and transversality are computational. The geometric and specialization arguments are for review.
