# Testing a moving contribution without solving the adjoint equations

**Theorem for review.** For the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term), assume the residue two-forms are holomorphic on smooth projective models, or more generally logarithmic as below. For these inputs there is a direct test for zero modulo the wave operator and **all seven third-order adjoints**. It uses five linear coordinates and one more equality involving first derivatives. The adjoint inputs in this assertion are unrestricted algebraic functions.

In particular, this gives a finite calculation for the output of any proposed point and holomorphic form in the [compact criterion](cyclic-prym-wave-inverse.md#how-to-use-the-result). The problem of constructing the point and form remains. The [elliptic construction](cyclic-prym-wave-osculation.md) gives 24 moving positions for which the test is injective on residue forms before the required trace. Prepared with OpenAI Codex assistance.

## The test

Use $A,B,C$ for the three shape coordinates, $\Omega=dA\wedge dB\wedge dC$ and $K=\overline{\mathbb C(A,B,C)}$. Write $H$ for the proper curve cohomology in character $\zeta^{-1}$ and $T\subset H$ for the rank-nine kernel of the elliptic trace. Let $\pi$ be the projector onto $T$, also defined on relative field classes as in [the wave calculation](cyclic-prym-wave.md#the-moving-term). Put $\phi=dv/Y$. The first four of the nine basis elements we use are
$$
              [\phi],\quad \nabla_A[\phi],\quad \nabla_B[\phi],
                         \quad \nabla_C[\phi] .                          \tag{1}
$$
The other five are the specified second derivatives.

Take a finite sum of [moving differentials](cyclic-prym-wave-wedge.md#the-moving-differential) with residue forms $\sigma_j$,
$$
 L=\sum_j \pi[\nu_{t_j}]\wedge\sigma_j,\qquad
 \Theta=\nabla L=\sum_j\pi\nabla[\nu_{t_j}]\wedge\sigma_j
                        \ \in\ \Omega_K^3\otimes T .                     \tag{2}
$$
Use the relative cohomology factor as a coefficient of base forms. At a finite mark $\nu_t=Y_t\phi/(v-t)$ and at infinity it is $-Y_\infty v\phi$. One can also use any meromorphic relative differentials with at most simple poles and constant residues in this character. Assume the $\sigma_j$ extend as global logarithmic two-forms on a common smooth proper base model with a simple normal crossings divisor. This is allowed over a finite extension carrying all the data. The condition persists under further finite extensions by pullback on resolutions. Global logarithmic forms here are closed, by degeneration at the first page of the logarithmic Hodge to de Rham spectral sequence.

Expand $\Theta/\Omega$ in the nine basis elements with coefficients $b_0,b_A,b_B,b_C$ and $d_1,\ldots,d_5$. The following are equivalent.

* The scalar of $\Theta$ in the wave calculation belongs to $\mathcal I$, the combined adjoint image.
* There is $h\in\Omega_K^2$ with $\Theta=\nabla(h[\phi])$.
* We have
  $$
               d_1=\cdots=d_5=0,\qquad
               b_0=\partial_A b_A+\partial_B b_B+\partial_C b_C .        \tag{3}
  $$

In the second assertion the input is forced to be $h=\iota_b\Omega$ for $b=(b_A,b_B,b_C)$. The last two assertions are equivalent by the product rule. They imply the first by [integration by parts](cyclic-prym-wave.md#operators-from-the-curve).

## Proof of necessity

Suppose the first assertion holds. By the connection quotient calculation, $\Theta$ is a proper connection derivative with coefficients in $T$. Work over a smooth affine threefold $B_0$ with a finite extension field of definition, shrinking it throughout. Include the finitely many data of a proper connection primitive, and split all marked points. The curve family $f\colon\mathcal C\to B_0$ is smooth and proper. The relative representatives of $L$ have at worst simple poles along disjoint sections $D$, including all translates under the character group. In fact finite pullback and trace on curves preserve the condition of at most simple poles and take constant residues to constant residues. Thus applying the elliptic projector to the representatives in (2) is allowed. Take the indicated character on the forms themselves.

Let $\sigma_D$ be the tuple of residue forms of $L$. It consists of constant combinations of the $\sigma_j$. Its Gysin image in $H^4(\mathcal C)$ is zero. Here are details relating the field statement to this assertion.

1. In the indicated nontrivial character the proper and punctured fiber cohomology occur only in degree one. The Leray positions for $H^4(\mathcal C)$ and $H^3(\mathcal C-D)$ in this character are thus $(3,1)$ and $(2,1)$ respectively. The residue sequence on the fibers has no degree-two obstruction in this character.
2. As in [the compact contribution test](cyclic-prym-wave-descent.md#from-the-moving-formula-to-compact-cohomology), Gysin on the tuple corresponds to the connecting homomorphism of this sequence. On an affine base it is computed by lifting to relative open classes with base two-form coefficients and applying the connection. The lift $L$ gives exactly $\Theta$, up to residue convention. The assumed proper primitive exists over an open because its finite data spread there. This proves the vanishing.

Use now the absolute residue sequence, as a sequence of mixed Hodge structures,
$$
       H^3(\mathcal C-D)\longrightarrow H^2(D)(-1)
                             \longrightarrow H^4(\mathcal C) .
$$
Our tuple lies in $F^3$ with the twist. By strictness it lifts to $F^3 H^3(\mathcal C-D)$. Choose a smooth proper compactification with simple normal crossings boundary, keeping the smooth pair $(\mathcal C,D)$ on the given open. The lift is represented by a closed global logarithmic three-form $\Lambda$. This is the top step of the Hodge filtration in degree three. Project by the character, using a common resolution for translates if needed.

The residues of $\Lambda$ along $D$ **agree as forms** with $\sigma_D$, with the same normalization of the residue map. Indeed they agree in cohomology. On each section pass to a common smooth proper model of the base with normal crossings boundary. Both sides are logarithmic there. Global logarithmic two-forms inject into the degree-two cohomology of the complement, again by degeneration at the first page. This step uses the hypothesis on the inputs.

Take the component of $\Lambda$ with two base differentials and one relative differential. It is intrinsic modulo purely base three-forms, since the relative dimension is one. Its relative class with base coefficients is closed under $\nabla$ by the absolute closedness of $\Lambda$. On the proper generic curve its relative representatives differ from those of $L$ by **regular differentials** with two-form coefficients. Indeed their poles are at most simple and their residues agree. In our character the regular differentials have basis $\phi$. Subtracting the closed lift gives $\Theta=\nabla(h[\phi])$ as required.

The same proof works with several elliptic maps if one uses the [polynomial projector](cyclic-prym-wave-seven.md#operators-elliptic-projection-and-moving-points) on the relative representatives. It also works in the [nonic projection](cyclic-prym-wave-nonic.md#proper-classes-and-moving-poles) without a projector. The point that matters for the small last test is that the space of regular differentials in the chosen character has dimension one.

## Consequences

* For the [one-point construction](cyclic-prym-wave-motion.md), any nonzero logarithmic two-form on any such extension works at $t=C$, before trace. Indeed at a finite nonzero unbranched $t$ the [free velocity calculation](cyclic-prym-wave-poles.md#returning-to-actual-velocities) gives just one kernel line modulo (1). It is $(X_t,0)$ where $X_t=t\partial_A-(2A/3)\partial_B-(B/3)\partial_C$ and the last entry is velocity. If $X_t(t)\ne0$ this line meets the graph of the actual velocity only at zero. At $t=C$ the derivative is $-B/3$.
* For the protected test, take the full sum over embeddings with the parity operation in [the prescribed trace](cyclic-prym-wave-descent.md#the-space-and-the-trace). Use **holomorphic** forms on proper models. If the resulting coefficients fail (3), the compact criterion implies existence of the certificate. Conversely, if a certificate exists, the [inverse theorem](cyclic-prym-wave-inverse.md) gives a single closed point with a holomorphic form whose traced output fails (3). Thus (3) replaces the adjoint membership question for this search by a direct calculation. Logarithmic poles on the base alone do not give this implication for the protected problem.
* The test concerns the moving contribution itself, or a difference of two such sums. It does not assume that an arbitrary representative of a compact class in the connection quotient has this form. In particular one cannot simply test $M[\phi]$ by (3) and deduce that it is a moving contribution.
