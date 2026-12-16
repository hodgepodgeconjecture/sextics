# An obstruction to gluing the Fermat joins and cones

**Theorem for review.** Let $f\colon Y\to X_0$ be a map from a projective simple normal crossings threefold to the Fermat sextic over $\mathbb C$. Impose the following hypotheses.

* On each component the map factors by a birational morphism onto one of the [standard ruled resolutions](cyclic-prym-limit-example.md#ranks-before-gluing), followed by its map to $X_0$. Thus the images are the ten joins of two plane sextics and the ninety cones over sextic surfaces, allowing a subset of these.
* Components meeting along a double surface have different images. Every double surface maps to a surface.

Put $\alpha=\gamma_{uvTxyw}$, the Fermat double-pole class with label $(1,1,1,1,1,1)$. If
$$
                    \int_{[Y]} f^*\alpha\cup\beta\ne0
                          \qquad\text{for some }\beta\in H^2(Y,\mathbb C),
                                                                  \tag{1}
$$
then **the map does not lift even to first order** over $F_0-tS$. Here the source may deform flatly and the map may lose its ruling. No equivariance is assumed. Triple loci are allowed.

In particular such a map cannot occur as central fiber in an unramified family with $P_0(V)\ne0$ in the [paired rank test](cyclic-prym-limit-rank.md). Indeed $\alpha$ is a protected class, so (1) would follow. The theorem leaves open base ramification, intersections mapping to smaller sets, adjacent copies of the same image, covers of the components, and different or more singular sources. It does not exclude all degeneration arguments. Prepared with OpenAI Codex assistance.

## Transport of one coefficient

Call the components with size-three splits joins and those with size-two splits cones. For each component $Y_i$ put
$$
                    \lambda_i=\int_{Y_i} f_i^*\alpha\cup\beta_i
$$
using the restrictions. Only type $(0,2)$ of $\beta_i$ matters. These parts agree on every common surface by Hodge decomposition there. On each component they come from the base of its ruling by birational invariance and the projective bundle formula. A cone gives $\lambda_i=0$ by the character sum $2+2\ne0\bmod6$ on its two special coordinates.

Write the blocks of a join as $U\cup\{a\}$ and $W\cup\{b\}$ with $U,W$ pairs. Distinct joins differ by one exchange $a,b$ after possibly reordering their blocks. Their intersection has six surfaces
$$
                    a=\zeta b,\qquad \zeta^6=1 .                      \tag{2}
$$
Indeed on either join equality of the two partial sextic sums amounts to $a^6=b^6$. Each surface is irreducible. Over general points of the product of plane curves the equation gives a section of the ruling. Over simultaneous zeros of the two chosen coordinates it gives the full ruling, and these points are isolated. This description also shows that a double surface mapping onto (2) dominates each base.

The exchange $(a,b)\mapsto(\zeta b,\zeta^{-1}a)$ takes one join to the other and fixes (2) pointwise. Thus the base forms of type $(0,2)$ correspond under the exchange. This follows by pulling back to the common surface, since a dominant generically finite pullback is injective. The exchange acts as $-1$ on $\alpha$, by the determinant and the equality of the two exponents. Consequently
$$
                             \lambda_j=-\lambda_i .                  \tag{3}
$$
In particular there can be no triple of joins through a point of a join with $\lambda_i\ne0$. A triple would give a triangle of such sign changes since the source has simple normal crossings.

If a cone uses a pair from different blocks of this join, its cutting equation is $a=\eta b$, $\eta^6=-1$, after naming the variables accordingly. This is again a section over the generic product. Simultaneously multiplying $a,b$ by a primitive sixth root fixes its projection to the cone base, which uses the four remaining variables. Compatibility therefore makes the join base form invariant under that rotation. To see this on the common surface use the generic section to read the form as a rational pullback from the cone base, testing equality on a dominating surface if necessary. Since $\alpha$ has character exponent four on this rotation, $\lambda_i=0$.

Hence on a join with $\lambda_i\ne0$ each adjacent cone uses a pair **inside one block**. If the pair is $U$, the remaining coordinate $a$ of that block is zero on the intersection. On the ruled model the intersection dominating the image surface fixes one point $p$ of the plane curve in the first block, with $a(p)=0$. The other plane curve and the ruling parameter are free. The analogous statement holds on the other side. There is also an endpoint section mapping to a curve, which cannot be the image of a double surface by hypothesis.

## The first variation on a join

Fix a join with $\lambda_i\ne0$, choosing a first block $I$ and complement $J$. Write $G_I=\sum_{z\in I} z^6$, so $G_I+G_J=F_0$. Let $Q_i$ be its ruled model over $C_I\times C_J$, $L=f_i^*\mathcal O(1)$ on the model, and $s,r$ the two ruling coordinates as in the [example](cyclic-prym-limit-example.md#ranks-before-gluing). Suppose a lift exists over $\mathbb C[t]/(t^2)$. On the smooth locus away from the double surfaces write the lifted $G_I$ as $t b_i$, making $b_i$ a rational section of $L^6$. Likewise $G_J$ gives $S-b_i$. At the generic points of the two endpoint sections on $Q_i$,
$$
         \operatorname{ord}_{s=0} b_i\ge5,\qquad
         \operatorname{ord}_{r=0}(S-b_i)\ge5.                          \tag{4}
$$
Indeed no double surface maps to an endpoint curve. The birational morphism to $Q_i$ is an isomorphism at generic points of divisors there. Differentiate the partial sums in local product charts. The gradients are fifth powers, giving (4).

Along a double surface $D$ with another component $Y_j$ the pole of $b_i$ is at most simple. Moreover its residue in local coordinates is the first-order smoothing coefficient times the normal derivative of $G_I$ on $Y_j$. For example use the local equation $xy=t\mu$, with $Y_i$ given centrally by $x=0$, $Y_j$ by $y=0$. Write the lifted partial sum as $xB+tC$ since it vanishes centrally on $Y_i$. On $Y_i$ the variation is $\mu B/y+C$. At a triple with equation $xyz=t\mu$ the corresponding expression is $\mu B/(yz)+C$. Such charts exist because a flat first-order deformation of a local hypersurface is locally given by lifting its one equation.

On an adjacent cone, $G_I$ is up to sign a sixth power, since the pair is inside a block and $F_0=0$. Its derivative at the common surface is zero. Thus the only possible poles on $Q_i$ are the exchange surfaces (2). A divisorial pole on $Q_i$ is tested on the strict transform, so exceptional divisors over smaller centers do not add any more.

## The quadratic on an exchange surface

Take an adjacent join $Y_j$ and $h=a-\zeta b$, where $a\in I$, $b\in J$. Let $D$ be the common surface, $D_0$ its image on $Q_i$ and $\bar D$ its image in projective space. The surface $D_0$ is the blowup of $C_I\times C_J$ in the 36 points $(p,q)$ with $a(p)=b(q)=0$. Indeed its equation is $s a(p')=\zeta r b(q')$ over a variable pair $(p',q')$, and the two coordinates have simple zeros on their respective curves. The exchange identifies this surface with the corresponding one on $Q_j$. The morphisms from $D$ to the two copies of $D_0$ agree under this identification, since they agree generically. They are birational by the hypotheses and the isomorphism at the generic point of a divisor on a smooth model.

We claim that for some ambient quadratic $Q_h$ the polar part of $b_i$ at $D_0$ is that of
$$
                              \frac{a^5 Q_h}{h}.                       \tag{5}
$$
The main issue is the possible contribution of a triple locus.

On $Y_j$ one has $G_I=a^6-b^6$, so the derivative in question is $6a^5$ times the derivative of $h$. At a general point of $D$,
$$
                    (h b_i)|_D=6a^5 \psi,\qquad
                    \psi=\mu_D\, d_i h\,d_j h .                     \tag{6}
$$
Here $d_i h$ and $d_j h$ are the maps from the two normal lines of $D$ to $L|_D$ given by differentiating $h$. The sign can be incorporated in $\mu_D$. Away from triple loci the smoothing coefficient $\mu_D$ is a regular section of the product of these two normal lines. At a generic triple it may have a simple pole on the third component, by the local formula $\mu/z$. Thus $\psi$ is a rational section of $L^2$ on $D_0$, with at most simple poles along images of triple curves. At generic points of curves on $D_0$ one can compute on $D$ since the map is birational to a smooth surface.

### Which triple curves could give a pole?

By (3) a third component would have to be a cone using a pair inside a block on **both** joins. The only such pairs are $U=I\setminus\{a\}$ and $W=J\setminus\{b\}$. Consider $U$ and fix the resulting point $p$ with $a(p)=0$. Its vertical surface on $Q_i$ meets $D_0$ along
$$
      F_p=\text{strict transform of }\{p\}\times C_J,\qquad
                  E_{pq}\quad(b(q)=0),
$$
where $E_{pq}$ are the six exceptional lines in that row. Both descriptions use the full preimage of $p$ in the blowup.

A triple cannot dominate $F_p$. Indeed the cone is over a sextic surface with coordinates $a,b,W$. On the vertical surface of $Q_i$ the projection to this base extends everywhere by the direction of the second triple, giving $[0:b:W]$. On the other join it gives $[\zeta b:0:W]$ after the exchange. These are different at a general point of $F_p$. The extensions apply even over the vertex, by agreement on dense opens of the respective double surfaces and the assumed maps to the standard resolutions. They would have to agree there since the same cone component supplies the projection. This is impossible. A cone using $W$ gives the transposed argument and cannot dominate $F_p$ either, since its own fixed direction on the other curve is only a point.

If a triple dominates $E_{pq}$ using this $U$-cone, **both** $d_i h$ and $d_j h$ vanish along $F_p$. For otherwise, say $d_i h$ is nonzero generically there. The morphism to $Q_i$ is then a local isomorphism there. In the tangent directions of $D$ this follows from the birational map to $D_0$, and in the normal direction from the derivative of the local defining equation $h$. Equivalently use the isomorphism over the quasi-finite locus of a proper birational morphism to a smooth target. But the double surface with the $U$-cone is the strict transform of the vertical surface over $p$, by its image and dimension. In this local isomorphism it has to contain the general point of $F_p$, giving the forbidden triple. The argument is identical for $j$.

Thus $\psi$ vanishes at least twice along $F_p$ in this case. A simple pole on $E_{pq}$ is now impossible. The exceptional lines are disjoint, $L$ has degree one on $E_{pq}$, and
$$
                \deg L^2(E_{pq}-2F_p)|_{E_{pq}}=2-1-2=-1 .
$$
Indeed $F_p$ meets that exceptional line once. A section with the proposed pole and vanishing would restrict to zero there when viewed as a section of the indicated bundle with the other potential exceptional poles allowed. This removes the pole. The same argument using the other factor handles a triple with a $W$-cone. This proves regularity on $D_0$, by smoothness and the divisorial criterion.

Finally $\bar D$ is the complete intersection of the two block sextics in the hyperplane $h=0$. It is normal. It is irreducible as above, smooth except possibly at the finitely many points where a block vanishes, and Cohen–Macaulay. Thus $\psi$ descends to $\mathcal O_{\bar D}(2)$ by proper birational pushforward. The complete intersection resolution lifts it to an ambient quadratic. This proves (5), absorbing the factor six in $Q_h$.

## Five rounds of a necessary condition

Subtract all fractions (5) from $b_i$. The result is a regular section of $L^6$ on $Q_i$ and retains the first bound of (4). On the opposite side use
$$
                   \frac{a^5}{a-\zeta b}
                 = \frac{(\zeta b)^5}{a-\zeta b}
                            +\sum_{r'=0}^4 a^{r'}(\zeta b)^{4-r'} .
$$
It follows from the second bound of (4) that in first-block degrees $2,3,4$ one must have
$$
              S=\sum_h Q_h\sum_{r'=0}^4 a^{r'}(\zeta b)^{4-r'} .      \tag{7}
$$
Here each $h$ uses its own exchanged variables. Indeed regular sections decompose by ruling degree into sections of $\mathcal O(q,6-q)$ on the base. Those of degrees $2,3,4$ have no relations from the plane sextics. Thus (7) in these degrees is an identity of ordinary polynomials.

For each monomial $m$ of $S$ with $2\le\sum_{z\in I}m_z\le4$, a join obtained by exchanging some $a,b$ with $m_a+m_b\ge4$ must also occur with nonzero $\lambda_j$. This uses only the support of (7) and (3). We can therefore remove any split failing the condition among the remaining splits. Use the representative block containing $u$, and number the terms as follows.
$$
       u^3T^3,\quad uywT^3,\quad vxyT^3,\quad u^3vxy,\quad
                       u^2xyw^2,\quad uvy^3w .
$$

| Round | Deleted splits, with one failing term in parentheses |
|---:|---|
| 1 | $uTw$ (5), $uvw$ (5) |
| 2 | $uxy$ (1) |
| 3 | $uvT$ (5), $uvx$ (6) |
| 4 | $uTx$ (3), $uTy$ (5), $uxw$ (6), $uyw$ (1) |
| 5 | $uvy$ (1) |

For example term 5 requires the exchange of $u,w$ whenever it has a middle degree. In the first round these are in the same block, and in the third round the required neighbor of $uvT$ is $uxy$. The [replay](cyclic_prym_join_edges.py) checks the terms against the protected equation and prints every failing term. Run from the repository root with the dependencies of the [volume calculation](cyclic-prym-map-symmetry.md#replay).

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_join_edges.py
~~~

No split remains, contradicting (1). The enumeration is exact. The transport, motion and pole arguments are geometric proofs for review.
