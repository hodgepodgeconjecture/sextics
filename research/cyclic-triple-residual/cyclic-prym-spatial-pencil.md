# A fixed surface contribution in the pencil T = c v

**Result for review on the [protected sextic](../../data/cyclic-triple-residual/instance.rec).** A contributing threefold must carry the whole 372-dimensional pair $V(1)$ in the fixed part of the cohomology of its surface sections by $T=c v$. In particular a surface parametrizing curves each confined to a member of this pencil can never give the required trace, even if the parameter $c$ moves. This decides what can happen on integrating the [two speeds](cyclic-prym-spatial-branches.md) while keeping their spectral support.

There is also a positive test. At $c=0$ take the spatial velocity of the surface section against the holomorphic three-form labeled by $x$. A nonzero pairing with **one** restricted $(0,2)$ class suffices. There is a version for an arbitrary scheme fiber. We do not have a family with this pairing. The [wave equation](cyclic-prym-wave.md#the-moving-term) remains open. This note and the [replay](cyclic_prym_spatial_pencil.py) were prepared with OpenAI Codex assistance.

## The variation seen by two forms

Write $X=(F=0)$ in the [spatial notation](cyclic-prym-spatial-determinant.md#the-family-on-the-threefold),
$$
 F=M+T^3 L+T^6,\quad
 L=\tfrac57(u^3+uwy+vxy),\quad
 M=u^6+v^6+x^6+y^6+w^6+\tfrac57(u^3vxy+u^2w^2xy+uvy^3w).
$$
Use $G=\mu_6$ with weights $(2,0,3,3,1)$ on $z=(u,v,x,y,w)$ and weight zero on $T$. In the $G$-invariants take the sum $V$ of the two nontrivial characters of rotation of $T$ by a cube root of unity. It has Hodge numbers $(67,238,67)$ in degree four. Write $\pi_V$ for the rational projector.

Work over $\mathbb C$. Blowing up $X$ in $T=v=0$ gives the incidence fourfold $\widetilde X$ over the pencil. The center is smooth by reduction at five. Over the finite line the fibers in $\mathbb P^4$ are
$$
             R_c=(M_\lambda=0),\qquad
 M_\lambda=M+\lambda v^3 L+\lambda^2 v^6,\qquad \lambda=c^3.
$$
They are smooth near $c=0$. On the smooth locus $H^3(R_c)^G$ has Hodge numbers $(2,46,46,2)$. Indeed for pole orders $j=1,\dots,4$ take the Jacobian ring pieces of degree $6j-5$, weight three, including the volume shift in the invariance test. At $\lambda=0$ take the monomials with exponents at most four. These give bases by reduction at five and constancy of the graded dimensions for a regular sequence of partials, as in the [fixed computation](cyclic-prym-single.md#the-jacobian-ideal-and-the-octic-direction). Thus the residues with these numerators give a filtered basis of the invariant cohomology. All of degree three is primitive by weak Lefschetz.

**Claim.** The two holomorphic forms with numerators $x,y$ and their first 47 successive Gauss–Manin derivatives in $\lambda$ give a basis at $\lambda=0$. Consequently at a general $c$ the same holds with derivatives in $c$, including after a generically finite change of base curve with a local parameter there. Indeed nonvanishing is open and change of parameter is triangular wherever étale. The assertion at zero uses $\lambda$ before base change.

Here are exact details of the calculation. Normalize flat dual coordinates so that at zero the rows of the filtered basis are the identity. Write $P_m$ for the row of the residue of $z^m\Omega_4/M_\lambda^j$ with $\Omega_4$ the Euler contraction of the spatial five-volume. Use all 6006 monomials of weight three and degrees $1,7,13,19,25$ in that order, with descending lexicographic order in $z$ within each degree. Write $7M_\lambda=\sum a_q(\lambda)z^q$.

* If $m_i\ge5$ choose the first such index. Apply Griffiths reduction to $z^{m-5e_i}$ times the $i$-th partial. This gives
$$
   (j-1)\sum_{q_i>0}a_q q_i P_{m+q-6e_i}
              -7(m_i-5)P_{m-6e_i}=0 .
$$
Omit the last term for $m_i=5$. The chosen index can instead be the last one throughout.
* On the 96 box rows set the initial conditions as above and differentiate the rational form,
$$
                   7P'_m=-j\sum a'_q P_{m+q}.
$$
The largest box degree is 19, so no degree above 25 enters.

Form $A+\lambda B+\lambda^2 C$ from the reduction equations with identity rows at the box indices. Put the differential right sides on just those box rows in $D+\lambda E$. At order zero solve with right side the identity on those rows and zero elsewhere. At order $r>0$ the Taylor coefficients satisfy
$$
      A P_r=(D P_{r-1}+E P_{r-2})/(7r)-B P_{r-1}-C P_{r-2},
$$
with $P_{-1}=0$. Here subscripts $r$ index coefficients of the full matrix. Stack the first two rows at orders zero through 47. The two choices of index give identical stacked matrices, with determinants

| prime | determinant |
| ---: | ---: |
| 1013 | 939 |
| 10007 | 1023 |
| 65537 | 10822 |

The replay checks every pivot of $A$, substitutes every coefficient back into its equations and compares the two stacks. The integer operations before modular reduction in the triangular solves are bounded in absolute value by $6007p^3<2^{63}$, and the recurrence and substitution use at most a handful of terms per row with small coefficients. Each prime separately gives invertibility over the corresponding localization of $\mathbb Z$, since the factors $7r$ are units there as well. The characteristic-zero periods satisfy the equations, so the unique Taylor solution computes their coordinates with rational entries. Nonzero determinant proves the claim, with the immaterial factorials restored for derivatives. No assertion on variation in positive characteristic is needed.

## Factorization through a surface

Let $g:Y\to X$ be a morphism from a smooth projective integral threefold. If its image lies in a pencil member the projection $\pi_V g_*$ on $H^2(Y)(-1)$ is zero. Indeed a nonzero projection would contain $V$ by the [constructed subspace theorem](cyclic-prym-centralizer.md#removing-every-other-character-at-the-same-prime), whereas [no union of hyperplane sections](cyclic-prym-single.md#one-irreducible-component) supports a nonzero protected $(3,1)$ class.

Otherwise resolve the rational map to the pencil and use $Y$ for the resulting smooth model, with $f:Y\to\mathbb P^1$ and $\widetilde g:Y\to\widetilde X$. For the original source one can pull back before using the result, since birational push-pull is the identity. With $c$ general and $Y_c=f^{-1}(c)$ we have
$$
 \boxed{\qquad
 \ker\big(H^2(Y)\longrightarrow H^2(Y_c)\big)
                \ \subset\ \ker(\pi_V g_*).
 \qquad}                                                        \tag{1}
$$

Take a connected nonempty affine open $U$ of smooth fibers for both maps to the line. The fibers of $f$ need not be connected. Over $U$ the relative Gysin followed by $G$-average
$$
                   H^1(Y_c)(-1)\longrightarrow H^3(R_c)^G
$$
is zero. Its image is flat and has types $(2,1),(1,2)$. The cup orthogonal therefore contains both holomorphic sections and, being flat, contains all their derivatives. By the claim this is the whole space. The invariant pairing is perfect by averaging.

Over $U$ the Leray filtration has only columns zero and one, since a smooth affine complex curve has the homotopy type of a one-dimensional complex. Restriction to a fiber detects column zero by evaluation of flat sections. The relative Gysin respects these filtrations with fiber degree shift two. For example factor the map by its graph in the fiber product of the two smooth families. The graph Thom map and integration along the first factor give the map of derived direct images over $U$ inducing the ordinary fiber Gysin on cohomology sheaves. They commute with restriction on the base. Thus the map on column one in total degrees two and four is zero after averaging, by the preceding calculation. There is no column two. This proves that the averaged image of the kernel in (1) vanishes over $\widetilde X_U$.

After blowdown the averaged image is supported on finitely many hyperplane sections, enlarging the exceptional set by the base locus if needed. Projection to $V$ adds at most their rotation translates. The projected image of this kernel is a [constructed subspace](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member), since we use only smooth projective maps, a kernel, an image and character projection. If nonzero it would equal $V$, again impossible on such a union. This proves (1).

Consequently for a contributing map the image of $H^2(Y)$ in $H^2(Y_c)$ **surjects onto $V(1)$** by the induced Hodge map. By the [global invariant cycle theorem](cyclic-prym-rigid.md#a-pencil-cannot-retain-a-nonzero-pullback) this image is the monodromy invariant part. It must have at least 67 holomorphic two-forms, and dimension at least 373 since the restricted ample class spans a Tate line mapping to zero by the same constructed subspace argument. In particular this restriction on the source also invokes the [obstruction from abelian varieties](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction). The induced map is defined by a quotient on cohomology. Algebraicity of an inverse to restriction is unnecessary.

## How to test the fixed part

Suppose $f$ is nonconstant, as in (1), and write $B=f^*(0)$ for the **whole scheme fiber**. Put
$$
                 \gamma=[vx\,T(2T^3+L)]_X \ \in H^{3,1}(V).
$$
This is a [nonzero fixed test](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates). Write $F_i$ for the spatial partials of $F$. On the corresponding opens take the principal parts
$$
       \theta=\left.
          \frac1{3c}\ g^*\left(x\frac{\iota_{\partial_i}\Omega_4}{F_i}\right)
                  \right.\pmod{\omega_Y}
          \quad\in H^0(B,\omega_B),\qquad
          \omega_B=\omega_Y(B)|_B .                                  \tag{2}
$$
Here $c$ also denotes the pullback of the parameter. Indeed the [normal lift calculation](cyclic-prym-contact.md#proof-of-2) gives the factor $v/(3T)$, which cancels to $1/(3c)$ as a rational function, including on resolving the base. The spatial opens cover the fiber by smoothness of $R_0$. On the other chart the principal factor is regular even above the base locus, and the open $F_T\ne0$ needs only the zero lift. The differences are the regular representatives of $g^*\gamma$, up to a common nonzero normalization.

It follows that the projection in (1) is nonzero **if and only if**
$$
  \boxed{\quad \langle\theta,\,\alpha|_B\rangle_B\ne0
               \quad\text{for some }\alpha\in H^2(Y,\mathcal O_Y).\quad} \tag{3}
$$
Indeed the boundary to $H^1(Y,\omega_Y)$ is Serre dual to restriction by the Cartier divisor sequence. Nonzero pullback of $\gamma$ gives a nonzero projected map by duality, and the converse follows since a contributing Gysin image contains $V$. Existence of such a $Y$ is equivalent to existence of the protected certificate, by taking a resolution of a [contributing prime](cyclic-prym-single.md#one-irreducible-component) in the reverse direction.

When $f$ is smooth over zero, (2) is particularly simple. Let $\eta_x$ be the residue of $x\Omega_4/M$ on $R_0$. Use spatial projection $h$ of $g$, regular since the projection vertex is off $X$. For a local lift $n$ of $\partial_c$ on $Y$ the spatial velocity $dh(n)$ is tangent to $R_0$ there, since the equation first changes in order three. On two tangent vectors $a,b$ to $B$ we get, up to common sign,
$$
            \theta(a,b)=\tfrac13\eta_x(dh(n),dh(a),dh(b)).
$$
Changing $n$ adds a tangent direction to the surface, with zero determinant. In this case (3) pairs with the invariant part in type $(0,2)$ by the global invariant cycle theorem and strictness. For a singular fiber (2)–(3) retain the normal coefficients and exceptional components.

## Consequence for a family of curves

Let $S$ be a smooth projective surface. For a [correspondence](cyclic-prym-surface-trace.md#the-test) given by three-cycles in $S\times X$ to contribute to $V$, some component dominating $S$ must have **nonconstant $T/v$ on the general curve**. Otherwise take a resolution $Y$ of any component with its two projections $p,g$. Components mapping to proper subsets of $S$ kill holomorphic two-forms. Components mapping into one pencil member in $X$ give zero as above. In the remaining case the image in $S\times\mathbb P^1$ has dimension two, allowing finitely many values of $c$ over a general point of $S$. For general $c$ the image of $Y_c$ in $S$ has dimension at most one. Thus $p^*H^{2,0}(S)$ restricts to zero on $Y_c$. Apply (1) after complexification.

In particular consider an **actual** family of the block factorizations in the [two-speed construction](cyclic-prym-spatial-branches.md#returning-to-the-fourfold) over a dense open of $S$. Suppose the even block $A$ is invertible off a union $T=c_j(s)v$ for finitely many algebraic functions of the parameter $s$ (allow infinity). This includes $A=T I-t\Phi$ with $\Phi^3=v^3 I$. Away from that union the cokernel bundle is a sum of the ambient graded line bundles. Indeed use the invertible block to eliminate the top row and its column, after which the remaining block vanishes by the square and commutation equations on $X$. Trivialize parameter bundles on a smaller open if needed. By Chow localization the third Chern character there differs from the ambient expression by cycles on the union. Taking closures only adds ambiguity over a proper subset of $S$. The ambient expression pulled from $X$ and all these cycles give zero protected trace by the preceding argument.

This holds at arbitrary matrix size, for any finite number of sheets, and after any generically finite parameter extension. There is an independent [rank-208 computation for the pencil $u/w$](cyclic-prym-transverse.md#a-condition-on-a-supporting-threefold), with the same Leray argument using rotation in place of $G$. Applying the two results to each component separately shows that on **one and the same contributing curve** both $T/v$ and $u/w$ must be nonconstant. This leaves open motions whose spectral support depends on the spatial point beyond the ratio $T/v$. It also leaves open propagation on an enlarged family away from the fixed pencil. The infinitesimal trace calculations are compatible with this result because the factorization is only through order three.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_pencil.py
~~~

Use Python 3.10 or later, NumPy, SciPy and python-flint 0.9. The proof of the geometric implications is separate from the three determinant checks.
