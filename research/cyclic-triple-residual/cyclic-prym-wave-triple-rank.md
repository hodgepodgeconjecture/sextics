# One relation on triples and recovery of every adjoint

**Result for review at the protected coefficients.** The [43 triples with equal $W$](cyclic-prym-wave-triples.md#forty-three-triples-with-a-common-sheet-value) have exactly one relation in the map generating connection primitives. It comes from the closed two-form
$$
                          \eta\wedge d\log R=-\frac{dI\wedge dJ}{81R^5}.
                                                                         \tag{1}
$$
The missing direction can be supplied in two ways.

* The wave symbol supplies it without changing the triples. In particular we can prescribe **all five absolute tests at once**, using exact two-forms on these triples. We can absorb all seven third-order adjoint terms, retaining just the second-order wave operator and moving poles.
* Changing the common value to $W_i=W_*+\kappa u_i^2$ recovers the entire tensor space, for one general constant $\kappa$. Together with the [three-point correspondence](cyclic-prym-wave-triples.md#moving-the-triples) this gives a version of [equation (8)](cyclic-prym-wave.md#the-moving-term) with one interpolation condition on every triple. The adjoint corrections use only triples of zero slope in that interpolation.

This is a construction of the correction terms. It leaves open the non-exact input needed for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). In particular a match to the five tests by meromorphic forms does not suffice. The freedom to set the physical moment found in the triple calculation extends to these other tests.

[Finite replay](cyclic_prym_wave_triple_rank.py). Prepared with OpenAI Codex assistance.

## The primitive map

Use $x,z,a,u,I,J,\Delta,W,R,\eta$ from the [triple calculation](cyclic-prym-wave-triples.md#moving-the-triples), with $Y=W/\theta$ and $R=ZY$. Work first over the algebraic closure $K$ of the base function field. Write $V=\Omega^1_K$ and $T$ for the [rank-nine trace kernel](cyclic-prym-wave.md#the-ten-relative-classes) in the inverse sixth-root character. Let $\Theta(t)\in V\otimes T$ be the [moving differential](cyclic-prym-wave-wedge.md#the-moving-differential) at a marked position $t$ with its sheet $Y_t$. For a triple $D$ define
$$
 \Theta_D=\sum_{t\in D}\Theta(t),\qquad
 \mathcal D((v_D))=\sum_D\Theta_D\wedge v_D\in\bigwedge^2 V\otimes T ,
                  \qquad v_D\in V.
$$
By flatness and the product rule
$$
                    -\nabla\mathcal D((v_D))
                          =\sum_D\Theta_D\wedge dv_D.                  \tag{2}
$$

Here is a raw polynomial realization of $T$. Use numerator $f$ through degree twelve in $f\,du/(\Delta Y)$, quotienting by
$$
       6r'\Delta-r\Delta',\qquad r=1,u,u^2,\qquad
       w_E=I\,G_E,\quad G_E=2I J'-3I'J .
$$
Primes differentiate in $u$. This is the order-one matrix in the wave basis, or follows directly by projecting a primitive in the given character. Its form is $r/Y$ with $r$ polynomial through degree two by regularity at infinity and the pole orders at the branch points. The last column removes the elliptic line. In the direction $i=x,z,a$ the numerator of $\Theta(t)$ is
$$
        \frac{Y_t}{6}\,
        \frac{(d_i\log\Delta(t))\Delta(u)-\Delta_i(u)-\Delta'(u)t_i}{u-t}.
                                                                         \tag{3}
$$
Here $d_i$ is total on the mark and $\Delta_i$ differentiates coefficients. The use of $Y$ in place of the normalized sixth root and $u$ in place of the scaled fiber coordinate preserves the differential of the residue class. The scalar factors cancel in the relative expression $Y_t\,du/((u-t)Y)$.

## Computing the relation

Put $s_i=I'J_i-I_i J'$ and
$$
 \begin{aligned}
 B(g,f)&=\sum_{\Delta(\alpha)=0}
                      \frac{g(\alpha) f(\alpha)}{\Delta'(\alpha)^2},\\
 \mathcal L_i(f)&=B(s_i,f)-\frac{B(s_i,w_E)}{B(G_E,w_E)} B(G_E,f),
 \qquad \mathcal L=\sum_i dx_i\otimes\mathcal L_i\in V\otimes T^* .
 \end{aligned}
$$
In the last sum $(x_i)=(x,z,a)$. These functionals vanish on the four quotient columns. For the three exact columns use interpolation since $s_i,G_E$ have degrees at most six. The denominator is nonzero by the replay.

Pair by exterior multiplication in $V$ and evaluation on $T$, written $\mathcal L\wedge(-)$. For **any** triple with sum of elliptic points zero,
$$
                \mathcal L\wedge\Theta_D
                       =\frac{81Z^5}{6}\sum_{t\in D}\eta_t\wedge d\log R_t .
                                                                         \tag{4}
$$
To prove this, in (3) evaluate at the roots of $\Delta$. There
$$
 \begin{aligned}
    G_E\Delta_j&=(2I J_j-3J I_j)\Delta',\\
    s_i\Delta_j-s_j\Delta_i&=-(I_i J_j-I_j J_i)\Delta'.
 \end{aligned}
$$
Use the partial fractions of $h/\Delta$ for $\deg h<12$. The first line gives $B(G_E,\Theta(t))=81Z^5\eta_t/6$, using the numerator before projection. Indeed $\eta=(2I\,dJ-3J\,dI)/(81R^5)$. Thus the elliptic correction cancels on summation. In the antisymmetrization the second line, with the two velocity terms from (3), gives
$$
             -\frac{dI(t)\wedge dJ(t)}{6Y_t^5}.
$$
This proves (4) by (1), which follows by differentiating $R^6=(4I^3-J^2)/27$.

On the 43 triples all $R_t$ in a triple agree and $\sum_t\eta_t=0$, so (4) vanishes. Since $\mathcal L:T\to V$ has rank three, the map $\mathcal L\wedge(-)$ from $V\otimes T$ onto $\bigwedge^2 V$ has rank three. Its analogue from $\bigwedge^2 V\otimes T$ onto $\bigwedge^3 V$ has rank one. The replay gives the matching lower bounds,
$$
 \begin{aligned}
   \dim\operatorname{span}\{\Theta_D\}&=24,\\
               \operatorname{rank}\mathcal D&=26.
 \end{aligned}                                                        \tag{5}
$$
Thus in both cases (4) accounts for the entire defect. One sheet per triple suffices for the spans in (5).

## The wave symbol supplies the last direction

Use the coordinates $\alpha,\beta,\gamma$, volume $\Omega$ and generator $\phi$ of the [wave basis](cyclic-prym-wave.md#normalization). With $\partial_i$ in these coordinates set
$$
         Q_{\rm w}=\iota_{\partial_\alpha}\Omega\otimes\nabla_\gamma\phi
                     -\iota_{\partial_\beta}\Omega\otimes\nabla_\beta\phi .
$$
Then
$$
        \nabla Q_{\rm w}=0,\qquad
        \mathcal L(\phi)=0,\qquad
        \mathcal L\wedge Q_{\rm w}\ne0.                                \tag{6}
$$
The first identity is the wave equation and the second holds since the raw numerator of $\phi$ is proportional to $\Delta$. For the third we describe the calculation so that the coordinate factors can be checked.

Use temporarily the raw generator $du/Y$. Its derivative in a base direction at fixed $u$ has numerator $-\Delta_i/6$. The normalized generator differs by a factor $n^{1/6}Z$, so the derivative of that factor pairs to zero. Changing the lift of a derivation changes only a relative exact term. Put $b_0=L/(3z)$, and form the matrix $D_0$ with rows indexed by $x,z,a$, whose columns are the coefficients of
$$
 dm-m\left(\tfrac13 d\log n+\tfrac23 d\log z\right),\quad
 db_0-b_0\left(\tfrac12 d\log n+\tfrac13 d\log z\right),\quad
 dc-\tfrac23 c\,d\log n .
$$
This removes the three column factors from the Jacobian of $\alpha,\beta,\gamma$. The discarded inverse factors in positions one and three multiply to the square of the second. Thus up to a common nonzero factor the desired value is
$$
   B_{13}-B_{22},\qquad
   B=D_0^{-1}\big(\mathcal L_i(\Delta_j)\big)_{ij}D_0^{-t}.
$$
At $(x,z,a)=(2,3,1)$ modulo 1009 the value is **364**.

Consequently every connection primitive $Q\in\bigwedge^2 V\otimes T$ is a sum of $\mathcal D((v_D))$ and $f Q_{\rm w}$. The scalar of $\nabla(f Q_{\rm w})$ after the [adjoint reduction](cyclic-prym-wave.md#operators-from-the-curve) is $-\mathcal W f$. Indeed only the derivatives of $f$ remain before reduction. By (2) this proves the equality of subspaces of the coefficient field
$$
 \mathcal I=\mathcal W K+
     \left\{\operatorname{scalar}\left(\sum_D\Theta_D\wedge dv_D\right)
                       :v_D\in V\right\}.                              \tag{7}
$$
Here $\mathcal I$ includes the seven third-order adjoints.

### Matching the five tests

Given any $H\in\bigwedge^3 V\otimes T$, construct $Q$ such that $\nabla Q$ agrees with $H$ in all slots other than $\phi$. First use terms $\iota_{\partial_i}\Omega\otimes f_{ij}\nabla_j\phi$ to prescribe the five second-derivative coefficients. Take one term for each basis word $ij$ of length two. Subtract a multiple of $Q_{\rm w}$ to enter the kernel of $\mathcal L\wedge(-)$. By (6) this changes only slots of order at most one in $\nabla Q$. Add terms $\iota_{\partial_i}\Omega\otimes f_i\phi$ to match the remaining first-order slots, staying in that kernel. By (5) write $-Q=\mathcal D((v_D))$. Equation (2) gives the desired sum with exact two-forms on the triples.

The five slots here are equivalent to the five [absolute one-form tests](cyclic-prym-wave-moment.md#five-tests-on-the-proper-curves). This equivalence for the literal moving terms uses the residue and partial fraction formula for [evaluation at a moving position](cyclic-prym-wave-moment.md#using-the-test-on-an-elliptic-construction), which requires no extension at the boundary. Thus (7) allows all five linear values to be matched even when the class is wrong. The last scalar still has to be handled. In particular one may add an exact correction to the [logarithmic seed](cyclic-prym-wave-triples.md#a-nonzero-class-after-the-full-trace) so its five values are those of any compact input. The resulting class still has the same noncompact origin.

## Deforming one coefficient

At a general constant $\kappa$ impose (2) of the [triple calculation](cyclic-prym-wave-triples.md#moving-the-triples) and
$$
                         W_i=W_*+\kappa u_i^2 .                         \tag{8}
$$
Keep **all** sheet choices in the central fiber when deforming. Then
$$
                 \operatorname{span}\{\Theta_D\}= V\otimes T .          \tag{9}
$$

To prove this, start with a triple at $\kappa=0$, keeping the order of the three positions temporarily. Use $W_*,u_1,u_2,u_3$ and the two line coefficients of $V_E=sU+t$ on $E$ as unknowns. For each position impose the wave curve equation with (8) and membership of its elliptic image in the line. The six equations are étale in the unknowns at the selected central points. Indeed in the central fiber the substitutions to $g,b,H$ of the triple calculation are invertible locally since $W_*\ne0$. With distinct $u_i$ the three equations obtained by substituting the line into the curve are equivalent to identifying their monic cubic, including over dual numbers by the Vandermonde inverse. The other three equations become exactly the remainder equations there. Their elimination and its inverse are by units on the simple roots of the degree-43 polynomial. This also proves existence of the algebraic germs used below.

With $\kappa$ held constant under base differentials, (4) and $\sum_i\eta_i=0$ give
$$
 \left.\frac{\partial}{\partial\kappa}
             \sum_i\eta_i\wedge d\log R_i\right|_0
       =\sum_i\eta_i(0)\wedge d(u_i(0)^2/W_*(0))
       =-d\left(\frac Z\theta M_2\right).                               \tag{10}
$$
Here $M_2$ is the [second moment form](cyclic-prym-wave-triples.md#the-weighted-differential). To see the cancellation directly subtract $d\log(ZW_*/\theta)$ from each logarithmic derivative before differentiating. Each $\eta_i$ is closed. The contact calculation already proves (10) is nonzero. In fact the right sides span $\bigwedge^2 V$, as checked by the four rational choices at $(35,3,1)$ modulo 1009 after dropping the common factor $-Z/\theta$.

Now take the two germs starting at opposite signs of $W_*$. Their initial $\Theta_D$ are opposite by (3). The right side of (10) is the same for both. Add their tensors and divide by $\kappa$. This produces at zero a tensor whose image under $\mathcal L\wedge(-)$ is twice (10) times $81Z^5/6$. By (5) and the three independent images from (10), the initial tensors together with these divided sums span dimension 27. This proves (9) over the generic parameter by a nonzero minor. All data are algebraic, so it holds for a general constant by spreading out on a finite cover. Both rank tests are open conditions on the same degree-43 algebra over the generic base, so they need not use the same modular point.

### One interpolation condition for the full field problem

For general $\kappa$ take (8) for the correction terms. Equation (9) implies $\mathcal D$ surjects onto $\bigwedge^2 V\otimes T$ by wedging with one-forms. Thus **every** connection derivative of a primitive is realized by exact weights by (2). In particular the last wave term in (7) can be absorbed as well.

For the non-exact contribution allow
$$
                           W_i=W_*+l u_i+\kappa u_i^2                  \tag{11}
$$
with the same $\kappa$ and an algebraic slope $l$. If a certificate exists, the [triple correspondence](cyclic-prym-wave-triples.md#consequence-for-a-compact-construction) gives a contributing triple at a general $\kappa$. Choose $\kappa$ in the intersection of the two good opens. A single triple with **common holomorphic weight** then supplies the whole compact image as the form varies. Indeed the last step of the [compact inverse argument](cyclic-prym-wave-inverse.md#how-to-use-the-result) applies to the sum of the three graph correspondences from one proper model. This is still a rational correspondence after taking the two conjugate sign projections together. The fixed projected rank theorem gives the full image if nonzero. This includes the class of the prescribed scalar by the [compact target calculation](cyclic-prym-wave-targets.md).

Subtract its contribution from the prescribed top form with coefficient in $T$. The difference is a connection derivative by the [wave quotient](cyclic-prym-wave.md#operators-from-the-curve). Use the exact corrections just constructed. Conversely such an equality solves equation (8) of that calculation. Thus the full problem can use just (11) with one common weight per triple, slope zero for the exact corrections, and the elliptic sum zero throughout.

All these constructions are over finite extensions. The operations may be followed by normalized trace and parity for the physical target. More explicitly, formulate the equality of top forms with values in the proper trace kernel using the raw curve. The kernel projector is defined over the original field since changes of reference scales compose the elliptic map with automorphisms. The moving residue formula uses only ratios of sheets. Thus conjugation carries each term to the corresponding term at the conjugate triple. Trace commutes with the connection and preserves exact weights. The conditions (8), (11) are preserved by $z,u_i\mapsto-z,-u_i$ with $l\mapsto-l$. For parity-invariant data one can therefore average the equality. In the five-test construction the possible discrepancy is in the regular line, which is also preserved.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_triple_rank.py
~~~

Use Python 3.10 or later, python-flint 0.9 and SymPy. The script imports the [triple equations](cyclic_prym_wave_triples.py). At the first test point work in the degree-43 algebra, with differentiation by the three implicit equations. For (3) drop the common factor $Y_t/6$ for each triple and put $S_j=\sum_t t^j$. For coefficient $u^j$ the remaining sum is
$$
 \sum_{r=j+1}^{12}
   \left[S_{r-j-1}\big((d\log(H/z^2))\Delta_r-d\Delta_r\big)
       -\frac{dS_{r-j}}{r-j}(r+1)\Delta_{r+1}\right],
 \qquad \Delta_r=[u^r]\Delta .
$$
Here the $d$ acts on the base and $\Delta_{13}=0$. Compute the power sums from the cubic. Use the coefficient vectors in the algebra basis instead of the 43 evaluations, an invertible change after splitting since the algebra is étale. The replay also computes the dual functional independently from the discriminant, checks its vanishing on all wedge rows and verifies (6). At the second test point it computes the rank of (10) by implicit differentiation. The arguments about deformation, transfer and descent are for mathematical review.
