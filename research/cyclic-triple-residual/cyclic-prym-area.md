# Testing a moving elliptic pole by one measure

**Criterion for review at $k=5/7$.** Use the [fixed frame product](cyclic-prym-frame-product.md). A single moving pole $z$ on a threefold gives an exact test in terms of its pushforward of a volume measure. There is an equivalent Gauss–Manin test on surfaces. The latter dispenses with integration and does not involve a choice of residue. At three special fibers the scalar test forces multiplicity and rank conditions, including **at least 26 independent leading coefficients at each of the three values**.

The open problem is to construct such a pencil and verify its pairing. The test is also applicable to a single rational pole in the [explicit field equations](cyclic-prym-elliptic-poles.md).

## The test

Write $E\colon Y^2=1+X^3$ and $\eta=dX/Y$. Use the quotient $s=X^3$ to define a measure on $\mathbb P^1$ up to scale,
$$
           d\mu=\frac{i\,ds\wedge d\bar s}{|s|^{4/3}|1+s|}.
$$
It is finite, proportional to the pushforward of $i\eta\wedge\bar\eta$. The orders of ramification over $0,-1,\infty$ are $3,2,6$ respectively. Let $C$ be a smooth projective threefold and $z$ a nonconstant rational function on $C$. Take models on which $z$ is a morphism. For $\Psi\in H^{3,0}(C)$ put
$$
      \Psi\in L_z\qquad\Longleftrightarrow\qquad
          z_*(i\Psi\wedge\bar\Psi)=c\,d\mu
          \quad\text{for some real }c\ge0 .                          \tag{1}
$$
Only equality on a smooth dense open needs to be checked. The omitted sets have measure zero. These conditions are independent of the model.

Then $L_z$ is a **complex vector space**. In the notation of the frame product, with $\Omega=(v_0x_1+v_1x_0)\sigma$, existence of a protected certificate is equivalent to
$$
 \boxed{\quad \text{some }r\colon C\to B,\ z,\ \Psi\in L_z
         \text{ have }\int_C\Psi\wedge r^*\bar\Omega\ne0 .\quad}      \tag{2}
$$
Here $r$ is dominant generically finite. One can require $\mathbb C(C)=\mathbb C(B)(z)$. Any such $z$ has $\dim L_z\ge26$. In particular, for $C=B$ one may try (1) with $\Psi=\Omega$ itself. That special choice is sufficient and is not known to be necessary.

### Equivalent algebraic tests

Let $D$ be a smooth projective model of $C\times_{\mathbb P^1}E$ over the generic point, with maps $q\colon D\to C$ and $l\colon D\to E$. Use all components, with the order-six deck group acting. For nonzero $\Psi$ the following are equivalent to (1).

* Over the smooth locus of $z$ the relative two-form $\beta=\Psi/dz$ satisfies
$$
       \nabla_{\partial_z}[\beta]=
             -\left(\frac{2}{3z}+\frac{1}{2(1+z)}\right)[\beta]       \tag{3}
$$
in the degree-two Gauss–Manin system of the compact surface fibers. Here $dz\wedge\beta=\Psi$.
* There is a holomorphic two-form $\theta$ on $D$ such that
$$
                         q^*\Psi=\theta\wedge l^*\eta .                \tag{4}
$$
* There is a rational vector field $u$ on $C$ with
$$
          u(z)=3z(1+z),\qquad
          \operatorname{div}_{\Psi}u=(2+5z)/2 .                       \tag{5}
$$
The divergence is defined by $d(\iota_u\Psi)=(\operatorname{div}_{\Psi}u)\Psi$. Thus a solution of the single rational pole equations automatically admits a choice coming from a **compact holomorphic** residue after the elliptic base change.

## Why the norm test is sufficient

Over an open in $E$ the relative form
$$
                \alpha=q^*\Psi/l^*\eta=3X^2Y\,q^*\beta
$$
is a holomorphic section of the bundle of fiberwise holomorphic two-forms, using the identification of the fibers by base change. Its flatness in cohomology is precisely (3). The integral of $\alpha\wedge\bar\alpha$ on the full fiber is proportional to the density ratio in (1), by fiber integration. These assertions use smooth proper families over the open. Disconnected fibers are allowed.

We use [Deligne, *Théorie de Hodge II*, Theorem 4.1.1(ii), Corollary 4.1.2, Proposition 4.2.5 and Theorem 4.2.6](https://www.numdam.org/item/PMIHES_1971__40__5_0/). In this application the base is a smooth connected open of the elliptic curve and the local system is degree two of a smooth projective family. Monodromy is semisimple. Its invariant subspace $I$ is a constant Hodge substructure, the image of restriction from a smooth projective compactification of the total space.

Assume (1) and trivialize the local system on the connected universal cover of the open. Write $a(t)$ for the holomorphic cohomology vector of $\alpha$ at $t$ and $Q$ for the intersection form. The identity on the diagonal implies
$$
                      Q(a(t),\overline{a(t')})=c'
$$
for every pair $t,t'$, with $c'$ constant. Indeed the left hand side is holomorphic in the first and antiholomorphic in the second variable. Compare power series on the diagonal and continue. Thus for any monodromy element $g$ one also has $Q(g a(t),\overline{a(t')})=c'$.

For details on the projection, the restriction of $Q$ to $I$ is nondegenerate. By semisimplicity any invariant vector orthogonal to $I$ is also orthogonal to all nontrivial simple summands, hence zero. The $Q$-orthogonal projection $P$ to $I$ preserves Hodge type on each fiber and is real. The span of the $g a(t)$ at fixed $t$ is a semisimple submodule. On this span the functional $Q(-,\overline{a(t')})$ is invariant, so it has the same value at $P a(t)$ as at $a(t)$, since $P$ removes just the nontrivial simple summands. In particular
$$
               Q((1-P)a(t),\overline{(1-P)a(t)})=0 .
$$
The vector here is of type $(2,0)$ on that fiber. Positivity gives $a(t)=P a(t)$. Now all these vectors lie in the **fixed** positive space $I^{2,0}$. Applying the two-variable equality to their differences proves constancy. This proves (3) without assuming that the full intersection form is definite.

Conversely flatness gives constant norm. It also gives (4) by the invariant cycle theorem and strictness, lifting the class as a global holomorphic two-form on $D$. Equality of holomorphic forms on smooth compact fibers follows from equality of their classes. Wedging with $l^*\eta$ therefore gives equality of top forms on $D$. Conversely (4) gives flatness by restriction.

### Passage to the rational vector field

Take a generator of the deck group for which $\eta$ has primitive eigenvalue $\lambda$. In (4) project $\theta$ to eigenvalue $\lambda^{-1}$. The factor $3X^2Y$ has this same eigenvalue, so $\theta/(3X^2Y)$ descends to a rational two-form $\tau$ on $C$. This uses descent for the whole generically étale algebra, including when it splits. Write $\tau=\iota_v\Psi$. Then
$$
             v(z)=1,\qquad
             \operatorname{div}_\Psi v=-\frac2{3z}-\frac1{2(1+z)}
$$
by (4) and closedness of $\theta$. Taking $u=3z(1+z)v$ gives (5).

Conversely (5) gives a closed rational $\theta=3X^2Y\,q^*(\iota_v\Psi)$ satisfying (4) as a rational identity. Its relative restriction on general compact fibers equals $\alpha$ wherever defined. Thus $[\alpha]$ is flat after deleting a divisor in the fibers. To justify flatness before deletion, take the open on which $\theta$ is regular, shrinking the parameter curve so that the boundary in a resolution is relatively normal crossings and the cohomology maps are maps of local systems. We may remove a general relative ample section too. The kernel of restriction from the original compact $H^2$ is spanned by divisor classes of omitted curves, by localization, and contains a relatively ample class on each connected component. For the last assertion on disconnected fibers one may take the pieces of the ample section separately on each fiber. This kernel is nondegenerate by the Hodge index theorem applied on each connected component. The class of $\alpha$ lies in its orthogonal complement by type. This is a flat complement and maps injectively into open cohomology. Thus $[\alpha]$ is flat already on the compact fibers. This gives (3) and a holomorphic replacement in (4).

## Why the pairing decides the protected problem

Let $A$ be the graph correspondence from the frame product to the sextic. On the negative sign,
$$
                  A^{\mathsf t}\gamma=\Omega_\gamma\otimes[\bar\eta],
               \qquad \Omega_\gamma\in H^{3,0}(B),
$$
with $\Omega_\gamma$ a nonzero scalar times $\Omega$ for the [quadratic class](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic). On the positive sign the result has the shape $\delta_\gamma\otimes[\eta]$ with $\delta_\gamma\in H^{2,1}(B)$. This follows from the order-three action and Hodge types. Consider the rational correspondence
$$
                M=\pi_V A(rq,l)_*\colon H^2(D)\longrightarrow V .
$$
In the negative case the pairing of $M\theta$ with $\bar\gamma$ is a fixed nonzero factor times
$$
                  \int_D\theta\wedge l^*\eta\wedge (rq)^*\bar\Omega_\gamma .
$$
Only the $\lambda^{-1}$ component of $\theta$ contributes. For each such holomorphic component, $\theta\wedge l^*\eta$ descends to $q^*\Psi$ for a holomorphic $\Psi$ on $C$, by generic descent and the normalized trace of top forms. Conversely (4) supplies that component for every $\Psi\in L_z$. The integral is then $6\int_C\Psi\wedge r^*\bar\Omega_\gamma$.

If (2) holds, the [projected rank theorem](cyclic-prym-single.md#the-projected-rank) gives all 67 classes in the projected image. These classes are supported on a proper subset of the sextic. Indeed on a resolution of the four-dimensional evaluation graph, pullback of the supported class from $B\times E$ vanishes off the inverse image of its proper support. The image in the sextic of this inverse image has dimension at most three, and one can include its finitely many translates. Thus (2) suffices. Surjectivity onto the negative part implies rank 26 for the functionals of $\Psi$ just computed, and in particular $\dim L_z\ge26$.

For necessity, the [frame equivalence](cyclic-prym-frame-product.md#the-field-test) gives field exactness on $B\times E$. The [compact trace formula (2)](cyclic-prym-elliptic-poles.md#necessity-from-compact-support) supplies a threefold $J$ with maps $r_0\colon J\to B$, $l_0\colon J\to E$ and a holomorphic two-form $\theta_0$ for which
$$
                \int_J\theta_0\wedge l_0^*\eta\wedge r_0^*\bar\Omega\ne0 .
$$
Here $r_0$ is generically finite and $l_0$ nonconstant. Use $z=l_0^*s$ and the intermediate field $\mathbb C(B)(z)$ for $C$. The map from $J$ to one component of $D$ is generically finite. Trace $\theta_0$ to that component after resolving, extend by zero on the others and project to eigenvalue $\lambda^{-1}$. By the projection formula this preserves the integral. Descent as above proves (2).

### A constraint on the general surface

If (2) holds, on a general full fiber of $l$ at least 67 independent holomorphic two-forms come from $D$. Among them at least 26 come from eigenvalue $\lambda^{-1}$ and at least 41 from eigenvalue $\lambda$ on the total space. These give flat classes after base change. The deck action here relates fibers over different points of $E$.

Indeed a holomorphic two-form whose restriction to a smooth general fiber vanishes has the same property on all fibers over the smooth open by flatness. Locally it is $l^*\eta\wedge\rho$ with $\rho$ a relative holomorphic one-form. Its negative pairing vanishes immediately. For the positive pairing, fiber integration uses
$$
                 \int_{D_e}\rho_e\wedge (rq|_{D_e})^*\bar\delta_\gamma .
$$
This vanishes for **every** holomorphic one-form on the smooth surface $D_e$. Otherwise the product correspondence from $D_e\times E$ via $(rq|_{D_e})\times\mathrm{id}$ followed by $\pi_V A$ would contribute on $H^{1,0}(D_e)\otimes H^{1,0}(E)$. That is impossible by the [elliptic averaging argument](cyclic-prym-frame-product.md#why-an-entire-spatial-current-cannot-suffice). The integrals of the smooth representatives can be computed off the finitely many bad fibers. The restriction kernel therefore maps to zero. The two ranks follow by surjectivity of the projected correspondence and the respective pairings against $\eta$ and $\bar\eta$.

## The three special fibers

Take $a=0,-1,\infty$ in turn, and let $h=z,z+1,1/z$ respectively. Set $d_a=3,2,6$ respectively. Resolve the fiber of $a$ on $C$ to a simple normal crossings divisor
$$
                           \sum m_j F_j .
$$
For each nonzero $\Psi\in L_z$ with $N_j=\operatorname{ord}_{F_j}\Psi$ one has
$$
           \boxed{\quad \min_j\frac{N_j+1}{m_j}=\frac1{d_a} .\quad}   \tag{6}
$$
Indeed the threshold for local integrability of $|h|^{-2p}$ against (1) at this value is $p<1/d_a$. On the threefold a local defining coordinate $x_j$ gives the factor $|x_j|^{2(N_j-p m_j)}$ in the weighted volume. The strict inequalities $p<(N_j+1)/m_j$ for all components suffice by normal crossings and are necessary at general points of the components. Resolving the residual zeros of $\Psi$ is unnecessary.

In particular some $m_j$ must be divisible by $d_a$. At $a=\infty$ this requires at least one component of multiplicity at least six, possibly exceptional. On every $F_j$ with $d_a\mid m_j$ take the leading coefficient of order $m_j/d_a-1$ of $\Psi$. These are well-defined linear maps to the restrictions of $K_C(-(m_j/d_a-1)F_j)$ to $F_j$ by (6). Their direct sum over this **one** value of $a$ is injective on $L_z$, again by equality in (6). Thus the joint rank must be at least 26 if (2) holds.

There is a geometric version. At the generic point of such an $F_j$ write $h=x_j^{m_j}u_j$ with $u_j$ a unit. Take the degree-$d_a$ algebra on $F_j$ given by
$$
                              v_j^{d_a}=u_j|_{F_j}.
$$
Changing a parameter $x_j$ changes the right side by a $d_a$-th power. Choose one point of $E$ above $a$. There the elliptic parameter $t$ can be chosen locally with $h=t^{d_a}$, up to a unit absorbed into the parameter. Then $t=x_j^{m_j/d_a}v_j$ along the normalized base change, with $v_j$ a root of $u_j$. On its special component the restriction of the two-form in (4) is a nonzero constant times the leading coefficient above divided by $v_j$, using $dx_j$ as the first factor of the top form. This follows by wedging with $l^*\eta$ since its normal derivative has leading coefficient a nonzero constant times $v_j x_j^{m_j/d_a-1}$. The constant includes $m_j/d_a$ before division. Use a smooth model of $D$ dominating the normalization, unchanged at its generic divisor points. The restrictions are holomorphic on smooth projective models of these surface algebras. Thus for each of the three values, the sum over the divisible components of the dimensions in character $v_j\mapsto\epsilon v_j$, eigenvalue $\epsilon^{-1}$ for $\epsilon$ of order $d_a$, is at least 26.

For example a pencil with reduced normal crossings pole fiber cannot pass (1) for any nonzero $\Psi$. The criteria concern fibers on a resolved model, so multiple components created over the base locus or singularities must be included. None of the multiplicity and rank conditions alone proves (1).

## Verification

Use the [frame replay](cyclic-prym-frame-product.md#replay) and [elliptic identities](cyclic-prym-elliptic-poles.md#replay). The accompanying calculation checks the scalar factors of (1), (3)–(6), including the coordinate at infinity.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_area.py
~~~

This argument and the replay were prepared with OpenAI Codex assistance. The Hodge and geometric steps require mathematical review. No solution of (2) or Lean proof is supplied.
