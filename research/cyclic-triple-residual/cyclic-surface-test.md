# A rank and vanishing test for moving curves on the arithmetic plane

**Research result for review.** Use the [two-parameter plane](cyclic-two-parameter-simplicity.md)
$F=F_0+sS+tB$ in coordinates $(u,v,T,x,y,w)$, with $F_0$ Fermat and the [protected member](../../data/cyclic-triple-residual/instance.rec) at $(5/7,0)$. Let the smooth projective parameter **surface** $M$ of a curve correspondence vary algebraically over this plane, allowing a finite extension of its function field. The cylinder of a codimension-three cycle $\Gamma$ on $M\times X$ acts by
$$
                  L=\Gamma^*:H^4(X)\longrightarrow H^2(M).
$$
We take rational cycles. An actual moving family gives such a cycle after compactification. For a higher-dimensional parameter space restrict to a general surface on a smooth projective model as in the [curve-family criterion](../../docs/03-geometric-support.md#two-forms-on-curve-families). Work generically unless a specialization is specified.

* If **one** of the 41 protected traces is nonzero, the 41 are linearly independent as two-forms. They are independent jointly with **26 more** first-layer forms from the conjugate character. In particular $p_g(M)\ge67$ and $h^{1,1}(M)\ge239$. This applies to the surface carrying the selected cycles, which may be a cover of a smaller parameter space.
* All 67 first-layer forms from the two sectors containing the holomorphic four-form and its conjugate have **zero** trace. The computational input is a rank-188 matrix of derivatives at Fermat.
* For a family of effective curves, specialize the parameter surface along an arc to **any smooth member**, in particular to Fermat or the protected member. On every resolved surface component of the limit the 67 vanishing tests still hold. The 67 independent tests must retain full rank **collectively** on the limit components. This permits ramification, reducible limits, and exceptional components arising in resolving the parameter map. It does not require one special component to carry all the rank.

These statements constrain a **single** successful correspondence. They do not follow merely by taking the union of all its diagonal translates. In particular at a smooth general fiber one can work with the physical swept divisor before any translates. The result does not assert that a surface passing the tests exists.

## 1. The four large sectors

Use the numerator weight
$$
        w(m)=(m_T\bmod3,\ m_u-m_w\bmod3,\ m_x+m_y+m_w\bmod2).
$$
The residue character adds the determinant $(1,0,1)$. The [replay](cyclic_surface_periods.py) counts the labels in the box $0\le m_i\le4$ of degrees $6k$ at Fermat. The primitive cohomology splits into local systems for the diagonal group, so these Hodge numbers persist on the smooth base. At Fermat the labels themselves are a basis and the same holds on an open neighborhood, including the protected point by reduction at five.

| Numerator weight | $(4,0)$ | $(3,1)$ | $(2,2)$ | $(1,3)$ | $(0,4)$ | Name |
|---|---:|---:|---:|---:|---:|---|
| $(0,0,1)$ | 0 | 41 | 119 | 26 | 0 | $V$ |
| $(1,0,1)$ | 0 | 26 | 119 | 41 | 0 | $\bar V$ |
| $(0,0,0)$ | 1 | 41 | 120 | 26 | 0 | $W$ |
| $(1,0,0)$ | 0 | 26 | 120 | 41 | 1 | $\bar W$ |

Each remaining primitive sector has total dimension at most 169. There is also the ambient line. The first-layer residues in $W$ are interpreted modulo the holomorphic form when necessary. It is automatically killed by a cylinder of curves. At Fermat they are pure by the full diagonal characters.

## 2. Simplicity after a finite base change

We need the [opposite-prime proof](cyclic-two-parameter-simplicity.md#spreading-a-subspace-and-comparing-opposite-primes) for the actual connection on $V$ **over every finite algebraic extension** of $\mathbb C(s,t)$. Tracing an individual relation down to the ground field would not prove this version.

Here is the added argument. Use a smooth open affine base $U$ containing Fermat where the Griffiths frame and connection matrices are regular. A differential subspace of rank $r$ over a finite extension defines an irreducible multisection of the relative Grassmannian. Take its reduced closure $Y$ over $U$. The lifted horizontal vector fields for $\partial_s,\partial_t$ are regular and tangent to $Y$, since they preserve its ideal at the generic point. The map $Y\to U$ is proper and generically finite étale.

In fact this map is finite étale throughout $U$. The support of $\Omega^1_{Y/U}$ is invariant under both fields. Explicitly, the induced operator on relative differentials sends $df$ to $d(Df)$ for a lifted derivation $D$, and satisfies Leibniz. This preserves the annihilator ideal, and hence its radical in characteristic zero. The image of that support is a proper closed set by properness and generic étaleness. Its vanishing ideal is stable under both base derivatives by pullback. Such a proper closed set is empty, since any nonzero local function can be differentiated to a unit at a point of finite vanishing order. Thus the map is unramified, hence quasi-finite and therefore finite. The same argument for the singular locus of $Y$ uses its absolute differential module and its Fitting ideals. For clarity, a derivation acts on this module by Lie derivative, so its infinitesimal automorphism over the dual numbers preserves the Fitting ideals by functoriality. This gives stability of the singular locus. Its image is again proper and closed, hence empty. Between smooth varieties of the same dimension the unramified map is étale.

Choose one point over Fermat and spread the finite étale model, the horizontal subbundle and the finitely many rank, support and nonvanishing conditions at this point as in the original proof. Equivalently a standard étale chart there and the finite identities for the subbundle suffice. In residue characteristic $p$ a lifted coordinate derivative has $p$th power zero, since that power is a derivation vanishing on the base and the chart is étale. The evaluated prime iterates on the fiber are therefore exactly the original matrices. The same end-layer rank 1,066 and alternating middle support elimination apply to the chosen fiber. This proves simplicity on every such extension. The conjugate sector is dual via Poincaré pairing and is simple too.

## 3. A cyclic four-form

The de Rham action of an algebraic correspondence on smooth projective families is horizontal. One can see this over a smooth open by following the cycle class in the topologically locally trivial families, then using de Rham comparison. The maps are algebraic since cycle classes, products, and integration along the smooth projective projection are algebraic de Rham operations. The Hodge shift is $(-1,-1)$. In particular $L$ kills the holomorphic four-form, hence all its connection derivatives on the base.

At Fermat, up to an overall sign depending on the order, the derivatives of orders $(i,j)$ have symbols
$$
                                [S^i B^j] .
$$
Indeed $\nabla_d[P]=[dP-(dF)P]$ in the factorial normalization of the [symbol calculation](cyclic-two-parameter-simplicity.md#connection-and-reduction-at-fermat). In one coordinate reduce exponent $6a+b$ to $b$ with multiplier
$$
               \prod_{h=0}^{a-1}(b+1+6h)/6 ,
$$
killing $b=5$. The [enumerator](cyclic_surface_periods.cpp) expands the two six-term velocities by multiplicity, treating their common monomial in the two sums separately. The driver also compares all rows through order four with direct multiplication.

| Total order through | Rows | Columns | Rank modulo 101 | Rank modulo 109 |
|---|---:|---:|---:|---:|
| 17 | 171 | 188 | 171 | 171 |
| 18 | 190 | 188 | 188 | 188 |

The nonzero minor lifts to characteristic zero, so $W$ is generated by the four-form over the function field. It follows that $L$ kills $W$ even on the finite cover, and it kills $\bar W$ by reality. This yields the two sets of vanishing tests.

## 4. Why one correspondence must see all 67 labels

If $L$ is nonzero on $V$, its kernel there is zero by Section 2. Similarly for $\bar V$ by reality. Their images cannot intersect nontrivially. Otherwise the two simple images would coincide, whereas their $(2,0)$ dimensions are different. Strictness here follows also directly from the Hodge decomposition and the fixed Hodge shift. This proves the rank and geometric genus bounds. The $238$ middle images are orthogonal to a relative polarization on $M$, since pairing with it would give a horizontal map from a simple rank-186 system to a line. This gives the stated bound on $h^{1,1}$.

For use at specialization, put $P=\Gamma_*\Gamma^*$, with the adjoint for the ordinary intersection pairings. The projection of $P(V)$ to each smaller sector and to the ambient line vanishes by simplicity. Projection to $\bar V$ is zero by simplicity and the different Hodge numbers. The projections to $W,\bar W$ vanish by adjointness and Section 3. Hence $P$ preserves $V$. Its restriction is scalar. In fact the characteristic polynomial of a horizontal endomorphism has constant coefficients, so the kernel at one complex eigenvalue is a nonzero differential subspace. If $\omega\in V^{3,1}$ has nonzero image, then
$$
         \int_X \omega\cup P\overline{\omega}
                      =\int_M L\omega\cup\overline{L\omega}\ne0 .
$$
The scalar is nonzero and real by this equality, Hodge positivity and reality of $P$. It acts by the same scalar on the conjugate. In particular **the image of $\Gamma_*$ itself contains $V\oplus\bar V$**. The support is contained in the image of the universal curve on $X$.

## 5. Degenerating the surface

For the specialization assertion use an actual family of curves, closing its parameter map to a projective Hilbert scheme. Select a general algebraic base curve through the desired smooth member and meeting the working dense open. After finite base change it suffices to work over a small complex disk on a smooth curve. Take a proper model of the parameter surface, resolve the total space and the map to the Hilbert scheme, and arrange a normal crossings central fiber $\sum n_i M_i$ with smooth projective components by resolution in characteristic zero. One can start with the graph of the parameter map. Further modifications over the punctured disk just pull back the two-forms by birational maps and preserve their pairings. Pull back the universal flat family so that its restriction to each $M_i$ is an actual cycle family. Write $L_i$ for its cylinder. No assertion of smoothness of the limiting curves is needed.

For flat cohomology sections $a,b$ of the smooth family of fourfolds over the disk,
$$
             \int_{M_t} L_t a_t\cup L_t b_t
                   =\sum_i n_i\int_{M_i}L_i a_0\cup L_i b_0 .        \tag{1}
$$
Indeed the two sections extend as classes on the total space of the fourfolds by local triviality. Cup their pullbacks separately with the universal cycle class and integrate along the fourfold factor. This gives two classes on the smooth total parameter space, restricting to the displayed classes on all the fibers and components. Flatness of the universal family gives the indicated restriction of cycle classes. Integrating their product gives (1) since the nearby fiber specializes to the central divisor with its multiplicities. Equivalently the pushforward of the product to the base curve has constant degree on fibers, and intersection with the central Cartier divisor gives the sum.

For $a_0$ in the $(3,1)$ part of $W\oplus\bar W$ and $b_0=\overline{a_0}$ the left side is zero by Section 3. The right side is a sum of nonnegative squared norms, so each $L_i a_0=0$. For $a_0$ in the $(3,1)$ part of $V\oplus\bar V$ the left side equals the nonzero scalar of Section 4 times $\int_{X_0}a_0\cup\overline{a_0}$ by parallel transport. This is nonzero for every nonzero $a_0$. Thus the direct sum of the $L_i$ is injective on these 67 dimensions. The flat continuations of $a_0,b_0$ need not keep their Hodge types away from zero.

When the general cycle of one component splits, a generically finite parameter change can label the finitely many curve components. Pullback on two-forms is injective and the cylinder of the sum is the sum with multiplicities. Vanishing applies to this **sum**, not necessarily to each curve summand. This distinction permits cancellation even when the components separately have nonzero traces.

## Replay

From the repository root, with Python, NumPy, SymPy and a C++17 compiler, run with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_two_parameter_simplicity.py"
python "$d/cyclic_surface_periods.py"
~~~

The programs verify the finite arithmetic and the recorded polynomial. The arguments about connections and specialization are written mathematics, not a Lean formalization.
