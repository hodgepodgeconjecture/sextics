# Lifting a singular union by compatible two-forms

**Sufficient criterion for review.** In the [Fermat map test](cyclic-prym-maps.md) one can replace a smooth source by a **reduced locally complete intersection threefold**, even one with several components. One tests a sum of pairings on the components. It is essential that the degree-two classes used for this sum come from the whole threefold. This can give cancellations that would be impossible on a disjoint union.

The method below is a calculation with cycle classes **with supports**. In particular the pairing still uses arbitrary classes on the support, including classes which do not extend to the projective ambient variety. We give the obstruction calculation, including the comparison at singular points. No singular union passing the criterion is asserted. Prepared with OpenAI Codex assistance.

## A test on the central fiber

Let $\mathcal X$ be the pencil $F_0-tS$ of the [one-parameter argument](cyclic-prym-line.md). Let $\mathcal M$ be a smooth projective family of relative dimension $q+3$, $q\ge1$, on the same smooth open of the line containing zero, with a morphism to $\mathcal X$ over the line. All constructions work locally around zero. Write $M$ for the central ambient variety, $Y\subset M$ for a reduced locally complete intersection of pure codimension $q$, $N=N_{Y/M}$, and $f\colon Y\to X_0$ for the induced map. For instance one may use $M=X_0\times\mathbb P^a$, or a model obtained by blowing up centers which have been extended over the pencil.

Write $\Omega$ for the pullback to $M$ of the central residue volume. There is a natural map
$$
                            j\colon N\to\omega_Y.
$$
For ordered local equations $g_1,\ldots,g_q$ and a normal vector with values $h_i$ on the equations its numerator in the adjunction frame is
$$
          \Omega\wedge\sum_{i=1}^q(-1)^{i-1} h_i\,
                         dg_1\wedge\cdots\widehat{dg_i}\cdots\wedge dg_q.
                                                                    \tag{1}
$$
Restrict the coefficients to $Y$ and divide by the conormal determinant frame. This is invariant under change of equations. For $q=1$ the empty wedge is one.

Take a complex subspace $B\subset H^2(Y,\mathbb C)$ whose classes restrict on resolutions of the components to classes of type $(0,2)$. Let $\rho$ be the natural map from this cohomology to $H^2(Y,\mathcal O_Y)$ and define
$$
\begin{aligned}
   J_B\colon H^1(N)&\longrightarrow B^\vee,&
          J_B(o)(\beta)&=\operatorname{Tr}_Y\big(H^1(j)(o)\cup\rho(\beta)\big),\\
   P_B\colon H^4(X_0,\mathbb C)&\longrightarrow B^\vee,&
          P_B(\alpha)(\beta)&=\int_{[Y]} f^*\alpha\cup\beta.
\end{aligned}
$$
The first trace is Serre trace on the dualizing sheaf. The second expression uses the ordinary fundamental cycle and can be evaluated by summing on smooth resolutions. For a simple normal crossings union, compatible $(0,2)$ classes on the components lift to classes in $B$ when using the largest such $B$. Indeed the top-weight term in degree two of proper cohomological descent is the kernel of the difference of restrictions to double intersections. See [Deligne, Théorie de Hodge III, 8.2.5](https://www.numdam.org/item/PMIHES_1974__44__5_0/). In that case $\rho(B)=H^2(\mathcal O_Y)$. The alternating resolution by intersections identifies this coherent cohomology with $\operatorname{gr}^0_F H^2(Y,\mathbb C)$. Subtracting an element of $F^1$ to remove the other Hodge components on the resolutions is possible by strictness. More generally it suffices to check the indicated subspace and its map $\rho$ directly.

One may use the trivial group or any subgroup $G$ of the 18 diagonal symmetries acting on $\mathcal M$ over the line and compatibly with its map to $\mathcal X$, preserving $Y$. The following conditions suffice for the protected certificate.

1. $J_B$ is injective on $H^1(N)^G$.
2. $P_B$ kills the 41 central $(3,1)$ labels of numerator weight $(0,0,0)$, in the [volume sector](cyclic-prym-map-symmetry.md#what-the-uncorrected-pencil-kills).
3. $P_B$ is nonzero on at least one of the 67 protected central $(3,1)$ labels.

The choice of $B$ need not be equivariant. When using characters to compute the first map one must include the volume character in (1). One may instead take arbitrary $B\subset H^2(Y,\mathbb C)$ and require condition 2 for the **entire** complex volume character of dimension 188.

## The obstruction identity

Suppose an embedded lift exists through order $n-1$, with $n\ge1$. Write $A_n=\mathbb C[t]/(t^{n+1})$ and use a subscript $n$ for reduction to this base. Let $o_n\in H^1(N)$ be the embedded obstruction to continuing it in $\mathcal M_n$. Write $v_n$ for the degree-$n$ coefficient of the residue volume on $\mathcal X$ in flat coordinates. We claim, up to a universal nonzero scalar depending on trace conventions,
$$
                        J_B(o_n)=P_B(v_n).                          \tag{2}
$$
The identity holds on **all** of $H^2(Y,\mathbb C)$ before restricting to $B$.

### Patching the cycle

We spell out the support calculation. For the cycle fraction and normal contraction see also [Iacono–Manetti, *Semiregularity and obstructions of complete intersections*, introduction and Section 10](https://arxiv.org/abs/1112.0425), following Bloch. We work directly with a curvilinear extension in a varying ambient space. We do not invoke the unobstructedness theorem for a fixed ambient space.

Local equations of the previous lift can be lifted to regular sequences in $\mathcal M_n$, giving flat local lifts by the regular sequence criterion for flatness. On double overlaps compare their generating sequences after lifting the invertible change of generators from the previous order. The discrepancies divided by $t^n$, reduced modulo the central ideal, are the normal cocycle for $o_n$, with a common choice of sign. This does not depend on the lifted changes of generators, by the Koszul relations for the regular sequence. The class vanishes precisely when one can correct these local lifts to glue, since changing the equations by multiples of $t^n$ changes the discrepancies by the corresponding coboundary.

Use the complex of sheaves
$$
              \mathcal H_Y^q(\Omega^k_{\mathcal M_n/A_n})
                    \quad\text{in degree }q+k .
$$
Here we use algebraic local cohomology. It computes the de Rham complex with supports after taking hypercohomology. Indeed all other local cohomology degrees of each term vanish by the regular sequence of a local lift, and the relative differential acts by the usual differential on localizations. This identification follows also by truncating the complex computing supports of each column to its sole cohomology sheaf. Multiplication by $t^n$ on lifts of central fractions gives the map of the central complex to this complex induced by $1\mapsto t^n$.

For each local lift use its ordered equations $g_i$ in the relative cycle fraction
$$
                  C=\left[\frac{dg_1\wedge\cdots\wedge dg_q}
                                             {g_1\cdots g_q}\right].
$$
It is closed and unchanged by an invertible change of generators, by the determinant rule for fractions. One can use the Koszul map from $\mathcal E xt^q(\mathcal O_{Y_{\rm loc}},\Omega^q)$ to local cohomology, where $Y_{\rm loc}$ is this local lift. The numerator on the local lift transforms by the same determinant as the conormal frame.

On overlaps the difference is $t^n dK(h)$ with
$$
            K(h)=\left[
              \frac{\sum_i(-1)^{i-1}h_i\,dg_1\wedge\cdots
                                    \widehat{dg_i}\cdots\wedge dg_q}
                   {g_1\cdots g_q}\right]
$$
using the central equations in $K$. This follows by differentiating each logarithmic factor under $g_i\mapsto g_i+t^n h_i$. The localizations agree because the change is nilpotent. The fraction $K$ is intrinsic and depends only on the normal values, by the same Koszul determinant rule. Thus it is a Čech one-cocycle. Together the local $C$ and the overlap terms $\pm t^n K(h)$ give a class of degree $2q$ in relative de Rham cohomology with supports. No lift of $Y$ to order $n$ has been presumed.

### Comparing the classes

Map to analytic cohomology with supports. Only the natural comparison map is needed. One can take the map on the cones of restriction to the open complement, using analytification of forms. Locally the fractions give the usual maps from finite poles to analytic supports. There is no need for an isomorphism on the local cohomology of individual sheaves of forms. In the analytic relative de Rham complex the Poincaré lemma in smooth product charts over $A_n$ identifies the resulting group with
$$
                           H^{2q}_Y(M,\mathbb C)\otimes A_n.
$$
The patched class is the constant fundamental class with supports, up to the common Thom normalization. Indeed at a smooth point of $Y$ one can use the lifted equations as part of relative coordinates. The product of logarithmic differentials integrates to $(2\pi i)^q$ on the small product of circles, in every order. These local tests determine the class. By duality with Borel–Moore homology the group before tensoring identifies with $H_6(Y,\mathbb C)$, and the singular locus has real dimension at most four. This is where reducedness and pure dimension are convenient.

Wedge the patched class with the relative pullback of the volume of $\mathcal X_n$. The products with the local $C$ vanish by dimension. On overlaps the result is $t^n$ times the class (1) in the canonical inclusion
$$
          \omega_Y=\mathcal E xt_M^q(\mathcal O_Y,\omega_M)
                                \longrightarrow \mathcal H^q_Y(\omega_M).
$$
The displayed identification and map are exactly the top Koszul fraction. Thus the result comes from $t^n H^1(j)(o_n)$.

Here are details on pairing with an arbitrary $\beta\in H^2(Y,\mathbb C)$. Use a neighborhood retracting to $Y$ in the central complex manifold, available by triangulation, and extend $\beta$ there by the retraction. All products with supports can be taken in this neighborhood by excision. In relative de Rham cohomology its representative can be a locally constant Čech two-cocycle. In the preceding top-form term the product is therefore induced by $\rho(\beta)$ on $Y$. Equivalently the morphism from $\omega_Y[-q]$ to the complex of supports of $\omega_M$ is the map from derived Hom out of $\mathcal O_Y$, and cup with local functions acts through restriction to $Y$. After forgetting supports the induced map
$$
                           H^3(\omega_Y)\to H^{q+3}(\omega_M)
$$
is dual to restriction of functions by proper duality for the closed immersion. Integration thus gives $t^n J_B(o_n)(\beta)$ up to the fixed trace normalization. This argument also applies to a singular $Y$.

On the topological side the class with supports was constant. The relative volume maps to the Taylor series in flat coordinates, by naturality of the relative Poincaré comparison from the smooth family to the Artin base. The resulting integral is the truncation of $\int_{[Y]}f^*[\Omega_t]\cup\beta$ in those coordinates, with the fixed Thom normalization. Comparing the highest coefficients proves (2).

## Induction and transfer

The residue volume stays in its character for the group of 18. Pairing a central class against $\beta\in B$ through the resolutions sees only its $(3,1)$ component, since $\beta$ restricts to type $(0,2)$ there. Thus condition 2 gives $P_B(v_n)=0$ for every $n$. In the variant with arbitrary $B$ this follows directly from the stronger vanishing assumption. At each step the obstruction of the equivariant previous lift is invariant. By (2) and condition 1 it vanishes. Lifts form a torsor under $H^0(N)$, so averaging in this affine space gives an invariant lift. Start with $Y$ and continue through all orders.

These embedded lifts give a formal point of the relative Hilbert scheme with nonconstant parameter. Consequently a component through the central point dominates the line. Take an algebraic curve through that point in such a component and normalize, allowing ramification. Pull back the universal family. Near zero the ambient smooth family is topologically trivial over a small disk. All nearby members are contained in any prescribed neighborhood of $Y$ for small enough parameter, by properness. Extend a class $\beta$ witnessing condition 3 to a retracting neighborhood. The integrals on the nearby fundamental cycles against this extension and the varying ambient class stay nonzero for sufficiently small parameters. Indeed the nearby fundamental cycles converge to the central one by flatness, or one may use specialization in homology. With the first description use a smooth closed representative on the neighborhood. Components in smaller dimension have no role.

On a nearby fiber at least one projective resolution of a top-dimensional component detects the corresponding protected class. Take such a fiber at a transcendental parameter, choosing the class by the same residue numerator. If using its $(3,1)$ graded class, one may take the double-pole representative since the top volume restricts to zero. Spread and apply [irreducibility on the line, trace and specialization](cyclic-prym-formal-image.md#returning-to-the-protected-equation). In the conjugate sector use complex conjugation of the projected local systems to obtain the sector of the required source. This gives the claimed transfer to $t=-5/7$.

## Allowing a finite map to change its source

Suppose $Y$ is reduced and locally complete intersection of pure dimension three with a **finite** map $f\colon Y\to X_0$. Write $L=f^*\mathcal O_{X_0}(l)$ with $l$ large, so $L$ is very ample and $H^1(Y,L)=0$. Use its projective embedding $e$ and $M=X_0\times\mathbb P^a$, with $(f,e)$ as the embedding of $Y$. This is a regular immersion into the smooth variety by the locally complete intersection hypothesis. Use the induced projective action if imposing $G$-equivariance. Form
$$
                 0\to e^*T_{\mathbb P^a}\to N\to N_f\to0 .             \tag{3}
$$
The first map takes a vertical vector to its normal values. It is injective at each generic point by separability of the finite map onto its image there, hence injective as sheaves by reducedness. The last sheaf is intrinsic. Equivalently it is $\mathcal E xt^1(\mathbb L_{Y/X_0},\mathcal O_Y)$, using the two-term presentation of the cotangent complex by the conormal and relative differentials. In particular $N_f$ can be computed in a smaller smooth ambient space over $X_0$. The map $j$ kills the first term of (3). Indeed at smooth points a vertical vector contracts the pulled back volume to zero, and $\omega_Y$ is invertible on the reduced source. Write $j_f$ for the induced map.

In condition 1 one may use $H^1(N_f)^G$ and $H^1(j_f)$ instead. Here is the lifting argument, including why one can keep using an embedded test. Inductively keep the embedding given by sections of the pullback of $\mathcal O(l)$ on the current lift. The embedded obstruction maps to zero in $H^1(N_f)$ by the modified condition and (2). Thus its cocycle, after correcting local lifted equations, comes from a one-cocycle of vertical vectors by (3). Lift those vectors locally to the ambient space on overlaps. Translation to order $t^n$ by these vector fields over the target identifies the local lifts over $\mathcal X_n$, with sign chosen to cancel the normal discrepancies. The identifications satisfy the cocycle condition on the local lifts, since the triple sum vanishes along $Y$ and all products of corrections vanish. This glues the abstract source with its map to the target.

Now lift the sections of the indicated line bundle giving the previous embedding, possible since $H^1(Y,L)=0$. They still give a closed embedding. For example the source is proper over the Artin base by nilpotent invariance, the map to projective space is finite by properness and the central embedding, and surjectivity on structure sheaves follows by reduction and Nakayama. This gives an embedded lift with the required polarization. For equivariance one can average the normal corrections and the vertical cocycle on an equivariant refinement, choosing the lifted vector fields equivariantly as well. The identifications on the lifted source depend only on the vectors along $Y$. The previous embedding sections, viewed as a map from the fixed space of sections at zero, can then be lifted equivariantly by averaging. Here $L$ has the natural linearization from the chosen diagonal action. This proves the induction, after which the same Hilbert scheme argument applies. No unobstructedness for arbitrary perturbations of the embedding line bundle is needed.

## Varying the ambient construction

Suppose the ambient model is also allowed to depend on smooth auxiliary parameters, always mapping to the same $\mathcal X$ over the line. Suppose $G$ acts over these parameters. The obstruction to continuing $Y$ in a chosen lift of the ambient parameters changes by the image of
$$
                    \delta\colon T_{\rm aux}\to H^1(N)
$$
if those parameters are changed by $t^n$ times a tangent vector. Here $\delta$ is the first-order embedded obstruction for varying just those parameters. This follows by subtracting local equation lifts in the square-zero ideal, which is killed by $t$. The image is invariant. It is killed by $J_B$ by (2) applied at first order with constant target. Hence condition 1 may be weakened to injectivity on the invariant obstruction space **modulo this image**. Choose the auxiliary correction before lifting the equations in each step. The same Hilbert argument uses the family over all the parameters.

At first order (2) also gives a direct way of doing conditions 2 and 3 if the ambient construction extends in the relevant directions. Use the first-order obstruction for each deformation of the target equation. Its image under $J_B$ is, up to common sign and scalar, the requested pairing of the double-pole class. This uses the ordinary derivative of the simple-pole volume.
