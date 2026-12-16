# Rigidity of a supporting divisor and its transverse double cover

Use the [fixed fourfold](../../data/cyclic-triple-residual/instance.rec) $X=(F=0)$, the protected sector $V$, $A=u^3x^3$ and the [adjoint interpolation test](cyclic-prym-adjoint.md). The following are necessary conditions for review.

* The smooth strict transform of a contributing prime divisor has **exactly one section up to scaling in every positive multiple**. There is also a criterion on intermediate models using an ideal of exceptional orders.
* For an integral surface $S\subset X$, success in the [center test](cyclic-prym-adjoint.md#2-starting-from-a-center) forces a **unique double divisor** of that degree, even using symbolic squares. It is prime. Its leading transverse quadratic at the generic point of $S$ has distinct roots. The two sheets they define, modulo pullbacks from $S$, must provide the entire protected Hodge space. In every even symbolic order $2m$, the first nonzero degree is $md$ and the only section up to scaling is the $m$th power.
* On $S$ itself, every kernel element for the interpolation test has zero protected projection. In particular the [adjoint Hilbert function bounds](cyclic-prym-adjoint.md#3-saturation-and-the-jacobian-ring) apply with $S$ in place of the adjoint scheme.

The conclusions also apply to singular integral surfaces. There is no claim of a successful construction. Prepared with OpenAI Codex assistance.

## A pencil cannot retain a nonzero pullback

Let $Z$ be smooth and projective, birational to $X$, with a morphism $\pi\colon Z\to X$. For a pencil on $Z$ without a fixed divisor, the pullback of any $\gamma\in H^{3,1}(X)$ to a smooth projective resolution of a general member is zero. If the general member has several components use the disjoint union of their resolutions.

Indeed resolve the graph of the pencil to a smooth projective $M$ and write $p\colon M\to\mathbb P^1$ for its morphism. On a nonempty smooth open of the base the fibers are smooth projective threefolds, possibly disconnected. Their components resolve the moving members after further shrinking. For this last assertion one may resolve the base ideal by blowups with smooth centers. Exceptional divisors dominating the base meet a general fiber in dimension two, and exceptional divisors over individual parameters miss it. The inverse image off the base locus identifies dense opens. The pullback of $\gamma$ to a fiber is invariant under monodromy by its definition on $M$. Cup product with a single ample class on $M$ gives by hard Lefschetz a monodromy-equivariant isomorphism from degree two to degree four of the fibers. Thus a nonzero restriction would give a nonzero invariant class of type $(2,0)$. The [global invariant cycle theorem, Deligne, Théorie de Hodge II, Theorem 4.1.1](https://www.numdam.org/item/PMIHES_1971__40__5_0/) identifies the invariant space with the image of $H^2(M)$. This is a morphism of Hodge structures and
$$
                         H^{2,0}(M)=H^{2,0}(X)=0
$$
by birational invariance and weak Lefschetz. This proves the assertion. Passing between resolutions preserves nonvanishing by taking a common resolution and using generically finite trace.

Now let $Y$ be a contributing prime and let $Y'$ be its smooth strict transform on $Z$. Some $\pi^*\gamma$ has nonzero restriction to $Y'$ by the [single-support result](cyclic-prym-single.md#the-projected-rank) and duality. Then
$$
                 h^0(Z,\mathcal O_Z(mY'))=1\qquad (m\ge 1).          \tag{1}
$$
Otherwise choose another effective member and cancel the common copies of $Y'$. This gives a pencil without fixed divisor containing $rY'$ for some $r>0$.

Take a tubular neighborhood of $Y'$ in $Z$ with retraction to $Y'$. All members sufficiently close to $rY'$ lie entirely in this neighborhood by properness. For a general such member, the smooth resolved fiber maps there and the composition with retraction has total topological degree $r$. Indeed its fundamental class in $Z$ is $r[Y']$ by linear equivalence, and $[Y']\ne0$ by intersection with an ample cube. The inclusion of the neighborhood is homotopic to the retraction followed by inclusion of $Y'$. Pullback by this composite to the fiber is injective on rational cohomology of $Y'$ by Poincaré duality and nonzero degree, also for a disconnected source. Thus $\pi^*\gamma$ restricts nontrivially, contradicting the pencil assertion.

## A pairing on an intermediate model

For a prime divisor $Y$ on $X$ cut by degree $d$, take any effective exceptional divisor $B\le\pi^*Y$ on a smooth projective model $Z$ as above. Write
$$
       Y'=\pi^*Y-B,\qquad
       \mathcal I_{W/X}=\pi_*\mathcal O_Z(K_{Z/X}-B).
$$
The right hand side is an ideal, by regular extension off the exceptional image of codimension at least two. Neither smoothness nor reducedness of $Y'$ is required. Use a resolution $\widetilde Y$ of its strict component with maps $h$ to $Y'$ and $f$ to $X$.

For a sextic $P$ the following are equivalent.

1. The section $P\lambda_D$ fails interpolation on $W$ in degree $d$, where $D$ cuts $Y$ and $\lambda_D$ is taken from the [adjoint scheme](cyclic-prym-adjoint.md#1-the-section-on-the-adjoint-scheme) $\Sigma$.
2. There is an $\eta\in H^2(Y',\mathbb C)$ with
$$
               \langle\pi^*\gamma_P\smile\eta,[Y']\rangle\ne0 .       \tag{2}
$$

To see this, trivialize $\omega_X$ and push down adjunction on $Z$. Grauert–Riemenschneider vanishing gives
$$
   0\to\mathcal O_X\to\mathcal I_{W/X}(d)\to
          \pi_*\omega_{Y'}\to0 .
$$
Thus $\pi_*\omega_{Y'}$ embeds in $\omega_Y=\mathcal O_Y(d)$. The trace from the resolution to $Y'$ composes with this inclusion to the usual trace to $Y$, since they agree on the smooth dense open and $\omega_Y$ is torsion free. This applies even for nonreduced $Y'$ by coherent duality on the Cartier divisor. The higher direct images of $\omega_{\widetilde Y}$ vanish by Grauert–Riemenschneider, using the strict component and its finite normalization. In particular $\mathcal I_{\Sigma/X}\subset\mathcal I_{W/X}$, justifying the restriction in the first condition.

Put $M_t(W)=\operatorname{coker}[H^0(X,\mathcal O_X(t))\to H^0(W,\mathcal O_W(t))]$. The line bundle vanishings on $X$ and the degree-one Leray injection give
$$
 M_d(W)=H^1(X,\mathcal I_{W/X}(d))
       \simeq H^1(X,\pi_*\omega_{Y'})
            \hookrightarrow H^1(Y',\omega_{Y'}).                     \tag{3}
$$
Under (3), $[P\lambda_D]$ is, up to the common nonzero scalar, the trace of $f^*\gamma_P\in H^1(\widetilde Y,\omega_{\widetilde Y})$. This follows by the preceding trace identity and naturality of the connecting class in the adjoint test upon restriction to $W$.

By Serre duality the trace in (3) is dual to pullback on $H^2(\mathcal O)$. The latter has image exactly the $(0,2)$ part of
$$
                U=\operatorname{im}\left[H^2(Y',\mathbb Q)
                      \longrightarrow H^2(\widetilde Y,\mathbb Q)\right].
$$
For details, take a smooth projective resolution of each reduced component, including $\widetilde Y$, and write $Z_0$ for their disjoint union. Take a smooth projective proper cover $Z_1$ of $Z_0\times_{Y'}Z_0$ by resolving all its reduced components. Then
$$
         H^2(Y',\mathbb Q)\longrightarrow H^2(Z_0,\mathbb Q)
                  \xrightarrow{d_0^*-d_1^*} H^2(Z_1,\mathbb Q)
$$
is exact in the middle by [Deligne, Théorie de Hodge III, Proposition 8.2.5 and (8.2.5.2)](https://www.numdam.org/item/PMIHES_1974__44__5_0/), with $d_0,d_1$ induced by the two projections. More explicitly one can first use the fiber product as target in (8.2.5.1). The image of the difference is pure of weight two by strictness, and pullback to $Z_1$ has kernel of weights at most one. The top weight quotient of $H^2(Y')$ is exactly the displayed kernel. These statements use only the underlying reduced schemes.

For coherent cohomology, a class in $H^2(Y',\mathcal O_{Y'})$ pulls back to an element of this kernel of type $(0,2)$, since both pullbacks to $Z_1$ agree and the two smooth projective structure-sheaf groups identify with type $(0,2)$. Conversely any such element lifts from $H^2(Y',\mathbb C)$ by exactness and hence comes from $H^2(Y',\mathcal O_{Y'})$ via the map from constant coefficients. This works with nilpotents too. Project to $\widetilde Y$ and use strictness to obtain the assertion about $U$. Consequently the trace is nonzero exactly when $f^*\gamma_P$ pairs nontrivially with $U$. This is (2), since all exceptional components map into dimension at most two in $X$. On their resolutions the pullback of a smooth form of type $(3,1)$ vanishes by differential rank, and the strict component has multiplicity one.

The displayed kernel presentation also constructs $U$ by a finite diagram of smooth projective pullbacks, kernels and images. Hence the [full projection result](cyclic-prym-centralizer.md#removing-every-other-character-at-the-same-prime) applies to $f_*U(-1)$.

Thus nonvanishing for $A$ forces $f_*U(-1)$ to contain all of $V$. In particular $f_*U^{2,0}$ contains $V^{3,1}$. Every sextic in the interpolation kernel has zero protected projection. With $e=[\lambda_D]\in M_{d-6}(W)$ the [annihilator and Hilbert function proof](cyclic-prym-adjoint.md#3-saturation-and-the-jacobian-ring) applies to $W$. In particular both $\dim M_{d-6+j}(W)$ and the degree-$j$ Hilbert function of $W$ have lower bounds
$$
             1,\ 6,\ 21,\ 56,\ 121,\ 156,\ 67\qquad(0\le j\le6).
$$

### Rigidity from the pairing

Under (2) we still have (1) with this $Y'$. Indeed if a different member of $|mY'|$ exists, cancel all common divisorial components to obtain a pencil without fixed divisors. Its central member $C_0\le mY'$ must retain the strict component with positive multiplicity $r$. An effective divisor supported entirely on exceptional primes has only one section up to scaling, since its sections give regular functions off codimension two on $X$. As the exceptional components contribute zero, the pairing with $[C_0]$ equals $r$ times (2).

Here is a topological detail for the possibly singular support. A compatible triangulation of the compact algebraic pair gives a neighborhood retract onto the reduced support of $Y'$. Extend $\eta$ there by retraction. Inside this neighborhood choose a compact smooth manifold with boundary $N$ containing that support in its interior, for instance by a regular level of a bump function. Members of the pencil close to $C_0$ lie in the interior of $N$. The relative first Chern class of their line bundle with boundary trivialization given by the defining section is constant in $H^2(N,\partial N)$ by homotopy. Its Poincaré dual in $H_6(N)$ is the fundamental cycle of the divisor with multiplicities. This last identity follows by the local vanishing orders at smooth generic points of the reduced components, since the remaining singular locus and intersections have real dimension at most four. Thus the pairing of the extended class and $\pi^*\gamma_P$ with the nearby fundamental cycle stays nonzero. Pulling to the resolved general fiber preserves this integral, contrary to the pencil assertion. This proves (1) on the intermediate model.

Equivalently the degree-$md$ sections on $X$ with exceptional orders at least $mB$ are precisely the scalar multiples of $D^m$. For ordinary centers of codimension $c$ one can take the valuation of the exceptional divisor of the blowup at the smooth generic point. Its order $b$ in $B$ imposes the symbolic power $b-c+1$ in $\mathcal I_{W/X}$ when this exponent is positive. Several such valuations can be tested together by taking a common resolution and intersecting the ideal conditions.

For instance for isolated ordinary points of multiplicities $b_i$ with smooth strict transform after blowing up the points, (1) gives
$$
              h^0(X,\mathcal O_X(md))\le
                         1+\sum_i \binom{mb_i+3}{4}.
$$
Here and below $d$ is the degree of a polynomial cutting $Y$. In particular $\sum_i b_i^4\ge6d^4$ by leading coefficients. The same estimates hold on a subset of the points if (2) already holds there, or equivalently the adjoint obstruction is detected on the corresponding point powers $b_i-3$.

## A unique divisor at a successful center

Fix an integral surface $S\subset X$, possibly singular. Put
$$
      B_d=H^0(X,\mathcal I_{S/X}^{(2)}(d)),\qquad
      M_t(S)=\operatorname{coker}
         \left[\mathbb C[Z]_t\longrightarrow H^0(S,\mathcal O_S(t))\right].
$$
Here $Z$ in the polynomial ring denotes the six homogeneous coordinates. The symbolic square asks for vanishing to order at least two at the generic point. This is exactly the center condition
$$
                  D_i|_S=\lambda F_i|_S\quad (0\le i\le 5).
$$
Indeed the condition holds on a dense smooth open by the conormal criterion, then everywhere by reducedness and by gluing with the $F_i$, which have no common zero on $X$. Conversely use Euler, since $d>0$, and then the same criterion. Every section of $B_d$ lifts to a polynomial $D$. Changing the lift by $FQ$ adds only the polynomial $Q$ to $\lambda$. Hence $D\mapsto [A\lambda]\in M_d(S)$ is well defined and linear on $B_d$.

Suppose some value is nonzero. Then $D$ cuts a prime divisor $Y$. To see this, factor on $X$ by Lefschetz for $\operatorname{Pic}(X)$ and lifting of sections. If two factors through $S$ occur, counting multiplicity, differentiating gives a polynomial $\lambda$ on $S$. In the remaining case write $D=D_1 R$ modulo $F$ for the unique prime factor through $S$ and the remaining product. The divisor of $D_1$ is singular generically along $S$, so its adjoint scheme contains $S$ by the [center argument](cyclic-prym-adjoint.md#2-starting-from-a-center). On $S$ the class of $\lambda$ is that of $R\lambda_{D_1}$. If $\deg R>0$, the section $RA\lambda_{D_1}$ on the full adjoint scheme of $D_1$ interpolates by [vanishing above the degree of the divisor](cyclic-prym-adjoint.md#3-saturation-and-the-jacobian-ring). Thus the remaining product is constant.

It follows that
$$
             \dim B_d=1,\qquad B_e=0\ \ (e<d).                       \tag{4}
$$
Indeed a pencil through $D$ in $B_d$ would have nonzero obstruction for general members by linearity. These members are prime by the same argument. There is no fixed divisor since $D$ is prime and another member is independent. By the [adjoint test](cyclic-prym-adjoint.md#1-the-section-on-the-adjoint-scheme), the pullback of $\gamma_A$ to a resolution of each such member is nonzero, contrary to the pencil assertion. Multiplication by powers of linear forms gives the second vanishing from the first assertion. In particular the least degree of an equation of $S$ on $X$ is strictly greater than $d/2$, by squaring and using primeness in the equality case.

These conclusions strengthen in every symbolic order. Resolve $S$ by an embedded resolution in $X$ using smooth centers over its singular locus, with smooth strict transform $\widehat S\subset X_0$. Blow up $\widehat S$ in $X_0$ with exceptional divisor $E$, and write $\pi\colon Z\to X$ for the composite. Take
$$
                B=2E,\qquad Y_0=Y\times_X X_0,\qquad Y'=\pi^*Y-2E .
$$
The first pullback $Y_0$ retains all exceptional multiplicities. The ideal of the intermediate test is exactly $\mathcal I_{S/X}$, since the discrepancy at the generic point of $E$ is one. Thus the full interpolation consequences above apply on $S$. The only possible quartics in its ambient ideal have a factor $T^2$. Integrality and absence of equations of degrees one and two therefore exclude all quartics.

By the intermediate rigidity result,
$$
         H^0(X,\mathcal I_{S/X}^{(2m)}(md))=\mathbb C D^m
                      \qquad(m\ge1).                                \tag{5}
$$
A lower degree with that order is impossible by multiplication by polynomials. For order $b$ odd the least degree is strictly greater than $bd/2$, by squaring and using the odd valuation of $D^b$ along $Y$ in the equality case. Thus the infimum of degree divided by symbolic order for sections on $X$ is precisely $d/2$.

## The two transverse branches

Write $F^2 H^2$ for the top Hodge filtration in degree two. We have $F^2H^2(Y_0)=0$. Initially $H^2(Y)=H^2(X)$ by weak Lefschetz. At every earlier blowup the center lies in the previous full pullback of $Y$, and its full inverse image is a projective bundle. The proper modification exact sequence and the projective bundle formula preserve vanishing of $F^2 H^2$, since the only new term in degree two is of type $(1,1)$.

Now the proper modification from $Y'$ to $Y_0$ gives an injection
$$
       F^2H^2(Y')\oplus H^{2,0}(\widehat S)
                   \hookrightarrow F^2H^2(Y'\cap E) .               \tag{6}
$$
All maps are the differences of the two restrictions, using strictness. If the generic multiplicity were at least three, the entire projective bundle $E$ would lie in $Y'$. Its holomorphic two-forms come from $\widehat S$, contrary to $U^{2,0}\ne0$.

Hence the multiplicity is two. The leading transverse quadratic cuts the horizontal part of $Y'\cap E$ in this $\mathbb P^1$-bundle. Components over curves are ruled, and none over a point can have dimension two. Pullback from $F^2 H^2(Y'\cap E)$ to the resolutions of the reduced surface components is injective by the same weight-two argument as above. A repeated generic root would leave only one horizontal component birational to $\widehat S$, contradicting (6).

For distinct generic roots, take a smooth projective model $C$ of the double cover of $\widehat S$ determined by the roots, with both components in the split case. Choose an equivariant resolution so the involution interchanging the roots acts regularly and the maps to the horizontal components are defined. The invariant holomorphic two-forms on $C$ come precisely from $\widehat S$. For example generically finite trace to $\widehat S$ followed by pullback gives the sum of the two translates, as can be checked on the étale open. Thus (6) implies
$$
                  h^{2,0}(C)^-\ge \dim U^{2,0}\ge67 .                  \tag{7}
$$
For a split quadratic this requires $h^{2,0}(\widehat S)\ge67$.

The anti-invariant part in (7) also admits a nonzero map $H^2(C)^-(-1)\to V$ using the [finite cohomological constructions](cyclic-prym-middle.md#algebraic-images-at-the-fixed-member). For clarity, take the kernel presentation of the weight-two part of $H^2(Y')$ above. Use the maps to $H^2(\widetilde Y)$ and $H^2(C)^-$ obtained by including the component resolutions and the horizontal maps in the diagram. The latter map is injective on $(2,0)$ by (6). Its adjoint for polarizations is thus onto that Hodge piece. Compose this adjoint with restriction to $\widetilde Y$, Gysin to $X$ and projection to $V$. The resulting map is nonzero. Polarizations in degree two and their inverses use hard Lefschetz and the ample-line correction. Orthogonal projection onto a kernel is a rational polynomial in the adjoint times the map, by semisimplicity of this positive self-adjoint operator for the Hodge metric. These are exactly the allowed operations. In particular the [middle Frobenius result](cyclic-prym-middle.md) requires rank 372 on the anti-invariant source. This argument does not require algebraicity of a hard Lefschetz inverse.
