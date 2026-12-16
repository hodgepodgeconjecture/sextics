# Gluing the Fermat surface along a positive-genus curve

**Results for review in characteristic zero.** We test the [one-surface construction](cyclic-surface-single.md) as a component of a semistable degeneration over the arithmetic plane. When its only double curve is a smooth general fiber of one of its four curve maps, the **original surface and further blowups are excluded**, with arbitrary base ramification and arbitrary neighbor. This uses seven sets of exceptional curves. On a generically finite cover of the surface we get additional tests, including a condition on both sides of the double curve, and an exclusion for first-order motion of the fourfold. We also give tests for other assignments and more general ordered line families.

These are necessary conditions on moving correspondences. The [fixed instance](../../data/cyclic-triple-residual/instance.rec) remains open. The distinction between base ramification in the arithmetic plane and a generically finite cover of a parameter surface matters here.

## 1. A specialization identity

Use a smooth projective family of fourfolds along a good line of the [tensor test](cyclic-surface-tensor.md), or after any nonconstant local base change of that line. In particular one may use a general line in the arithmetic plane through Fermat, or the line containing the protected member. As in the [specialization setup](cyclic-surface-test.md#5-degenerating-the-surface), use a projective semistable model of the parameter surfaces over a disk, smooth total space and reduced simple normal crossings central fiber $Y=\bigcup N_i$. Write $L_i$ for the component cylinders. On flat inputs the nearby cylinders are restrictions of classes on the total space. For $a$ in the protected pair $H$ at Fermat and $u,v\in H^1(Y,\mathbb C)$ we have
$$
                    \sum_i\int_{N_i} L_i(a)\,u_i\,v_i=0.             \tag{1}
$$
Indeed, the two degree-one classes extend to a neighborhood of $Y$ by a regular neighborhood retraction of the triangulated pair, hence over a smaller disk by properness. Multiply their extensions by the total cylinder class on the flat continuation of $a$. Integration on the nearby smooth surface gives zero by the tensor test, and specialization gives the sum. With two components $N,P$ meeting along $D$, the possible pairs of restrictions are **exactly**
$$
           \ker\big(H^1(N)\oplus H^1(P)\xrightarrow{\ \mathrm{res}_N-\mathrm{res}_P\ }H^1(D)\big)
$$
by Mayer–Vietoris.

Suppose every holomorphic one-form on a component $N$ restricts to zero on each of its double curves, for example if those curves are rational. All classes of $H^1(N)$ then restrict to zero on the union of those curves. Representatives which are sums of holomorphic and antiholomorphic forms integrate to zero on paths in that union, including loops in its incidence graph. Thus one can extend by zero on the other components in (1). The protected holomorphic traces on $N$ are orthogonal to **all** products of one-forms. In particular a trace in the span of such products vanishes, by pairing it with its conjugate.

Here is a consequence independent of the choice of witness. Suppose a component carries a sum of lines on Fermat **rationally ordered on the component itself**, with arbitrary multiplicities. By the [line classification](cyclic-surface-conics.md#3-lines-and-singular-conics), only joins of sizes $2+4$ and $3+3$ can contribute holomorphic two-forms. For $300300$ the digits $c=h+\mathbf1$ are $411411$, with no pair summing to six. Only the $3+3$ joins can contribute. Their traces are products of holomorphic one-forms pulled back from their two endpoint curves, including for arbitrary endpoint maps. A rational map from a smooth surface to a positive-genus curve extends by resolving and contracting the rational exceptional trees. There are thirteen protected first-layer labels with the same no-pair property, listed by the [replay](cyclic_surface_boundary.py). All thirteen vanish on every such component satisfying the restriction condition.

Consequently a successful correspondence over the plane cannot have a limit on a general line consisting entirely of these components and components with zero source trace. This follows from the [joint injection test](cyclic-surface-test.md#5-degenerating-the-surface). It allows unrelated ordered configurations on the same component. Ordering after a finite cover of a special component alone does not justify applying (1) upstairs.

## 2. What can glue across a fiber

Use the [surface $M$ and its assigned cylinder](cyclic-surface-single.md#1-a-cover-with-two-independent-sixth-roots), or pull them back to a smooth projective surface $N$ dominating $M$ generically finitely. Set
$$
            Y_t=E_{K_t}\times E_{K_t^c},\qquad K_t=01t,\quad t=4,5 .
$$
Each factor is a plane sextic of genus ten. Choose either projection from either $Y_t$ and take the Stein factorization on $N$. Write $f:N\to C$ for the connected-fiber map, $g:N\to C_2$ for the map to the **opposite** plane sextic. Let $D=f^{-1}(p)$ be a smooth general fiber. Then $g_D:D\to C_2$ is surjective by dominance of the product map.

Assume $Y=N\cup P$ with precisely this smooth double curve. The same argument works with the rest of the fiber in place of $P$ if one uses the actual restriction image of that union. Write
$$
 U=f^*H^1(C)=\ker(H^1(N)\to H^1(D)),\qquad
 W_D=\operatorname{im}(H^1(N)\to H^1(D))\cap\operatorname{im}(H^1(P)\to H^1(D)).
$$
The kernel formula is proved in [Section 5 of the construction](cyclic-surface-single.md#5-a-cup-product-subspace-that-survives-smooth-deformation). We claim
$$
              W_D\ \perp\ g_D^* H^1(C_2)                           \tag{2}
$$
for the curve intersection form. In particular the restriction image from $P$ meets this entire 20-dimensional subspace in zero.

To check the forms needed here, use the character order $y_4,y_5,z_1,z_2,z_4,z_5$ and write the six entries as $e_4,e_5,d_1,d_2,d_4,d_5$. Put $s=9-t$. In the assigned list the first-layer images with $e_s=0$ are pulled back from $Y_t$. Indeed a $K_t$ orbit factors rationally through this product. An $I=03$ orbit factors through the four-coordinate Fermat surface $E_J$ for $J=1245$, which in turn is dominated by $Y_t$. This reasoning with rational maps is valid for holomorphic forms by resolution and birational invariance. On $Y_t$ the two curve characters, in coordinate order $01t,23s$, are
$$
        (6-d_1-d_t,d_1,d_t),\qquad(d_2,6-d_2-d_s,d_s).
$$
Each is a positive triple of sum six, specifying a unique form up to scale by adjunction. The [replay](cyclic_surface_boundary.py) includes conjugates of the last layer of $V$ and checks the following counts among the 67 holomorphic inputs.

| Product | Distinct product images | First factor forms used | Second factor forms used |
|---|---:|---:|---:|
| $Y_4$ | 51 | 10 | 10 |
| $Y_5$ | 19 | 10 | 10 |

Three images come from $E_J$ and occur in both counts. The source on $Y_4$ has factors $411$ and $141$.

For any one of the product images write $L_N(a)=f^*\alpha\wedge g^*\beta$, absorbing the nonzero scalar in $\alpha$. For $\gamma\in W_D$ take a matching pair $v$ restricting to $\gamma$ and take $u=(f^*\bar\alpha,0)$. Up to sign (1) becomes
$$
              0=\int_C\alpha\wedge\bar\alpha\ \cdot\
                         \int_D g_D^*\beta\wedge\gamma .
$$
Indeed the fiber integral of the two closed one-forms is constant over the smooth locus. The first factor is nonzero. Both choices of projection use all ten opposite forms. Taking conjugates as well proves (2). This computes exactly which classes match in terms of the neighbor's restriction map, without postulating that the full product projector survives.

Two applications require agreement of the actual effective cycle families on $D$.

* If the lines on $P$ are rationally ordered, the general $K_t$ center join on $D$ must occur as the specialization of one of them, because it occurs with positive multiplicity on $N$. The maps to the projective line space extend at the generic point of $D$. A torus join with exactly the two indicated proportionality blocks of size three can only arise from that split. The other join loci are closed, and a line in a fixed three-pair plane would have a partition into proportional pairs, impossible here. Hence the opposite endpoint extends to a map $P\to C_2$, contradicting (2). It suffices to have one such labeled continuation.
* The same contradiction holds if the cycle map of $P$ takes values in the **same closed surface of cycles** as that of $M$. In fact the map from $M$ to this surface is birational. At a general point the unique orbit with split $03$ recovers the projective sixth powers of $z_J$ from any such line. All possible preimages differ by the 7,776 coordinate scalings modulo scalar. A generic identification by one of these scalings is a stabilizer of the cycle map, since a finite union of proper closed subsets cannot cover an irreducible open set. It must fix all the nonzero trace forms. The [replay](cyclic_surface_boundary.py) checks that even the 41 first-layer characters from $V$ have trivial common kernel. Now a general $D$ meets the inverse-map open set. Compose the map from $P$ there with the inverse and the projection to $C_2$, then extend as above. The restriction agrees with $g_D$.

## 3. A rank requirement on an arbitrary neighbor

For this assertion fix the data on $N$, including its actual cycle family, over a countable algebraically closed subfield of $\mathbb C$. Take $p$ **very general relative to those data**, so it is generic on $C$ over that field. Suppose $P$ is smooth projective with an actual flat family on the fixed Fermat fourfold agreeing in cycles along the identified $D$, as in a Hilbert model. Then $L_P$ must be injective on the span of the **51** indicated holomorphic inputs for $Y_4$, or **19** for $Y_5$.

Suppose a nonzero complex linear combination $x$ in that span is killed on $P$. Spread $P$, its family and the inclusion of the varying $D$ over a smooth base $B$ mapping to $C$, holding $N$ fixed. More explicitly, take a finitely generated field of definition over the fixed countable field, choose a smooth model and shrink around its generic point. The chosen complex embedding gives a complex point $b$ lying over $p$. The base map is dominant and has surjective differential there by characteristic zero. Smoothness, properness, the family, the inclusions and equality of cycle maps along the identified fibers all spread after shrinking. Work on a small connected analytic neighborhood of $b$. The fiber cylinders on the fixed input are flat, so $L_{P_{b'}}x=0$ throughout. No field of definition for the coefficients of $x$ is needed.

The total correspondence on the spread gives a holomorphic two-form $\eta$ there, restricting on the family of double curves to the pullback of $L_N x$. For precision, compactify and resolve the total parameter space and its map to the Hilbert scheme of the fixed fourfold. Pull back the universal family and apply its cylinder to $x$. Restrictions agree by flat pullback of cycle classes, using a common resolved compactification of the family of double curves. If the families agree in cycles only on the open, the difference there is zero and the class on a compactification is supported at the boundary. In degree two such classes are of divisor type, so they cannot change the holomorphic form.

Since the restriction of $\eta$ to each smooth projective fiber $P_{b'}$ is zero, contraction with a lift of a base vector gives a well-defined holomorphic one-form on that fiber. Local lifts differ by vertical fields and give the same form on vertical arguments. Its restriction to the double curve is the pullback of a linear combination of the opposite forms $\beta$, with coefficients obtained by evaluating the corresponding $\alpha$ on the base velocity in $C$. It lies in $W_D$, hence vanishes by (2) and nondegeneracy of the curve pairing on $g_D^*H^1(C_2)$.

This argument applies throughout the neighborhood. Indeed (2) transports there as an identity between flat restriction images and pairings for smooth proper families, without spreading the smoothing. Surjectivity of the base differential then gives $L_N x=0$ on the open swept out by these fibers. This contradicts independence on $N$. The rank assertion needs the very general condition, whereas (2) holds for a smooth general fiber.

## 4. Exceptional curves detect the arithmetic motion

Here we use **any** nonconstant arithmetic arc
$$
       F=F_0+\tau^n(s_0 S+b_0 B)+O(\tau^{n+1}),\qquad
                n\ge1,\quad(s_0,b_0)\ne(0,0).
$$
This argument is independent of the tensor test. Take the specified cylinder on $M$. We describe 1,512 distinct blowup centers in constructing its smooth model. If even one of the resulting exceptional curves is disjoint from the boundary, there is a contradiction. We allow its total transform on further blowups.

### Which characters pair with a blowup

Write a point of $Y_t$ as $(a,b)$ on its two factors with coordinates $a_0,a_1,a_t$ and $b_2,b_3,b_s$ where $s=9-t$. For a two-slot neighbor $P=\{i,j\}$ with $i\in K_t$, $j\in K_t^c$, impose $Z_i=\xi Z_j$ on the center join, with $\xi^6=-1$. Its four-coordinate endpoint is
$$
                         (\xi b_j a_{\ne i},\ a_i b_{\ne j}).
$$
The 36 base points $a_i=b_j=0$ are simple, with $a_i,b_j$ local parameters. Blowing up gives a morphism to the four-coordinate Fermat surface. Each exceptional curve maps isomorphically onto a line. For another two-slot cut on this same product the base points are disjoint because no point of a Fermat curve has two zero coordinates. A swapped three-slot neighbor is regular, since the two endpoint maps just exchange the indicated coordinates between the index lists after cancellation of the respective scale factors.

For an active label $h$ the pulled class on this blowup has product character
$$
          d=c+r_{K_t}(\mathbf e_j-\mathbf e_i)\pmod6,\qquad
          c=h+\mathbf1,\quad r_{K_t}=\sum_{k\in K_t}c_k\bmod6 .
$$
An exceptional curve pairs to zero with it unless $d_i=d_j=0$, by the two independent stabilizer scalings. In that case all four other digits are nonzero. The original $H^2(Y_t)$ has no such character. The two fiber classes are invariant and every character of $H^1$ of a plane sextic has three nonzero digits by adjunction and conjugation. The nonzero pulled class is therefore entirely in the exceptional summand. Nonvanishing follows by the [join normalization](cyclic-surface-grids.md#1-curves-and-normalization) and generic finiteness of the endpoint map. The diagonal group permutes the 36 points transitively. Since the exceptional intersection matrix is minus the identity and the class is an eigenvector, it pairs nontrivially with **each** exceptional curve.

### The seven cuts on the common model

Use the following cuts. The two source columns in each row are degree-six test numerators in $V$. The adjacent entries are the unique middle hits pairing with that exceptional curve under the indicated direction. The other direction has no hit for that same test numerator. All coefficients are $+1$ except the indicated minus sign, up to a common normalization of the derivative.

| Center | Cut | Test for $S$ | Hit | Test for $B$ | Hit |
|---|---|---|---|---|---|
| 014 | 02 | 003003 | 113034 | 100014 | 133014 |
| 014 | 05 | 120111 | 223122 | 100311 | 230412 |
| 014 | 13 | 023100 | 133131 | 300003 | 430104 |
| 014 | 34 | 030300 | 133311 | 003210 | 133311 |
| 014 | 45 | 030003 | 043113 | 010113 | 043113 |
| 015 | 04 | 003003 | 313113 | 010140 | $-010443$ |
| 015 | 35 | 030300 | 043410 | 010410 | 043410 |

To verify that these pairings apply on $M$, first resolve the two product projections and the base map to $E_J$. On $Y_t$ use the representatives
$$
        (Z_{K_t},Z_{K_t^c})=(b_3 a,\ (a_0/\xi)b),\quad
        y_t=a_0 b_3,\quad z=Z_J,\quad y_s^6=-(z_1^6+z_s^6).
$$
For the six cuts involving $0$ or $3$ precisely one of $a_0,b_3$ vanishes. If $a_0=0$, then $z_1\ne0$ and $z_s=0$. If $b_3=0$, then $z_1=0$ and $z_s\ne0$. Thus $y_s$ has six unramified choices, and the other product projection is regular. For that other product the only simultaneous zero pair across the two triples comes from the two vanishing slots of the same scaled block above. Their common factor $a_0$ or $b_3$ cancels and the remaining two coordinates do not vanish together. This makes the corresponding neighbor regular too. The $03$ center and its neighbors use $z$ and permutations with fixed scalings and are regular there.

For the $45$ cut of $Y_4$ take $y_4=1$. Here $z_4=z_5=0$, $z_1^6=-1$, $z_2^6=1$, and $y_5^6=1$. Again the six sheets are unramified. The same cut on $Y_5$ also has a base point, with the same ideal $(z_4,z_5)$, but no assigned label in $V$ has both corrected digits zero for this second cut. Its contribution to the tested pairings is zero.

These local charts can be used before resolving the remaining neighbor maps. They are smooth and give $7\cdot36\cdot6=1512$ distinct points. Cuts within a product are disjoint, the two sets involving $0$ or $3$ on different products have different vanishing roots, and the $45$ set has both roots nonzero. Blow up the points and complete the resolution away from them. The [replay](cyclic_surface_boundary.py) selects all assigned middle labels with the two zero digits, checks the overlap at $45$ and multiplies the test inputs by both arithmetic velocities. The Fourier multiplicities in the [construction](cyclic-surface-single.md#4-positive-multiplicities-and-the-adjoint) multiply each assigned cylinder by 1,296.

### Persistence away from the boundary

Let $E$ be one indicated exceptional curve, or its full scheme-theoretic pullback on a further blowup. Then
$$
                           H^1(E,\mathcal O_E(E))=0.
$$
For the original curve this is $H^1(\mathbb P^1,\mathcal O(-1))=0$. For a further sequence of point blowups use the restriction exact sequence, the projection formula and $R\pi_*\mathcal O=\mathcal O$. The same argument applies on an isomorphic local sheet.

If $E$ avoids the boundary, the total family is smooth over the disk near $E$. The embedded relative Hilbert problem is unobstructed there. Indeed a Cartier equation lifts locally through a small extension, and the obstruction to gluing such lifts lies in the displayed group of the normal sheaf. Thus $E$ deforms over a small disk, also for a nonreduced total transform. For each test numerator take its varying residue in $F^3$. The nearby cylinder is of type $(2,0)$ on this input, so its integral over the moving divisor vanishes.

For every **flat** input the integral is constant, with central value the pairing on $E$, by extension of the cylinder class and specialization of the moving curve. Thus the coefficient of $\tau^n$ in the vanishing period for the varying input is its fourfold derivative evaluated by this central pairing. Only the unreduced middle terms of multiplication by $s_0 S+b_0 B$ matter, since the higher filtration pairs to zero. The two rows of the test at that cut force $s_0=b_0=0$.

Each exceptional curve contracts under both maps to $Y_4,Y_5$. A general fiber of any one projection therefore misses all of them. This proves the exclusion stated at the start for the original surface and further blowups, independently of the neighboring cylinder. With an arbitrary boundary every one of the 1,512 exceptional loci must be met on this model. On a cover the same test works wherever there is an isomorphic sheet over a neighborhood of one such curve away from the boundary, followed possibly by point blowups.

## 5. A first-order test on any generically finite cover

For $n=1$ the general-fiber exclusion holds even on a branched cover $N\to M$. Choose a curve $E'$ over one $45$ exceptional curve $E$ mapping onto it with positive degree. It is disjoint from the general double fiber. Both test inputs in the $45$ row have holomorphic image pulled back from $Y_4$ by the [assignment check](cyclic_surface_boundary.py). The map to $Y_4$ contracts $E'$. Thus each central image vanishes as an **ambient two-covector** along the smooth locus of $E'$, since the differential has rank at most one there.

Here are details for using the derivative of a period without assuming $E'$ deforms. On the punctured disk the cylinder of a varying test residue is represented by a relative holomorphic two-form. Its squared norm on each fiber is bounded near zero by the flat intersection pairing evaluated on bounded fourfold sections. On the smooth locus of the central fiber away from the other components, use local product coordinates. Fiberwise integration of the squared coefficient and then integration in the disk gives a local $L^2$ bound. The Laurent expansion therefore extends holomorphically across zero. The resulting holomorphic form on the open component has finite total norm by exhaustion and the same bound, hence extends across its boundary by the same removable singularity test. Its class agrees with the central cylinder on the open component by transport on compact subsets. The kernel of restriction in degree two is spanned by the boundary divisor classes, so the two holomorphic forms agree everywhere.

Trivialize the smooth family near $E'$ differentiably, and transport the underlying topological curve, using its normalization for integration. At a point of $E'$ where the central two-form vanishes as a covector, the first derivative of a varying $(2,0)$ form in this trivialization is itself of type $(2,0)$ at zero. This follows by differentiating a local frame times its vanishing coefficient. It integrates to zero on the central curve. On the other hand the integral on the transported curve for a flat input is constant by the total cylinder class. The first derivative for the varying input is therefore exactly the pairing in Section 4 multiplied by $\deg(E'/E)$. The two test inputs again force both velocities to vanish.

For higher base order the first derivative need not detect the motion. This last argument by itself does not exclude ramified arithmetic arcs on arbitrary branched parameter covers.

## 6. Diagonal quotients of the 45-orbit construction

One way to lose the one-forms on the central surface is to descend the family to a quotient. Let $G=(\mathbb Z/6)^5$ act on $M$ by scaling $y_4,y_5,z_1,z_2,z_4,z_5$ modulo common scalar. Let $T\le G$ be **any** subgroup. Use a smooth projective model of $M/T$ with a cylinder whose pullback on holomorphic inputs is given by any sum of translates in the 45 orbits. The assignment and the coefficients may vary. Even allowing a further generically finite pullback of this cylinder, the component cannot carry all 67 independent images if (1) tests all pairs of its one-forms separately, for instance with empty or rational boundary.

Here is the dimension test. All first-layer images upstairs lie in the sum of the two spaces of product forms from $Y_4,Y_5$, by the factorization used in Section 2. Each product has 100 distinct characters on $M$, since the two free digits of each curve character determine the third. The ten common characters have both root digits zero. Each of the corresponding lines of forms descends to $E_J$ by invariance under both root scalings. The character space on $E_J$ is one-dimensional by adjunction, so each common pair of lines coincides. In total there are **190** distinct lines, in direct sum.

For descent of invariant holomorphic forms one can use a resolved graph of a quotient map and trace on forms. The trace is holomorphic on the smooth projective target by the Hodge action of the graph correspondence, and over the finite étale open it is the sum over the sheets. Dividing by the degree recovers the invariant form by pullback. This argument works for both degrees one and two, and pullback is injective by generic finiteness.

A character must be trivial on $T$ to contribute downstairs. Discard it also if either product presentation has both factors trivial on $T$. Such factors descend individually. Pairing with the conjugate of their product extracts exactly that character coefficient by orthogonality on $M$ for the diagonal group, up to multiplication by the degree when passing between models. The same pairing works after a further generically finite pullback. Thus (1) forces this coefficient to vanish.

The [quotient replay](cyclic_surface_quotients.py) enumerates the 374 subspaces over $\mathbb F_2$ and 2,664 over $\mathbb F_3$ in dimension five by reduced echelon forms. By primary decomposition this checks all **996,336** subgroups. Only the following ten leave at least 67 characters after the two tests. For order $p$ the listed vector is multiplied by $6/p$ and a final zero appended, in the slot order above. For each of the 67 inputs list every active orbit and its [corrected output character](cyclic-surface-single.md#3-assigning-distinct-surface-characters), without the restrictions in the original matching. The last column is a rank upper bound from maximum bipartite matching. A nonzero minor needs a permutation of nonzero entries.

| Order | Generator | Eligible characters | Inputs with no option | Matching |
|---:|---|---:|---:|---:|
| 2 | 00110 | 67 | 22 | 42 |
| 2 | 00111 | 69 | 19 | 44 |
| 2 | 11001 | 69 | 13 | 47 |
| 2 | 11010 | 69 | 21 | 44 |
| 2 | 11100 | 69 | 18 | 43 |
| 2 | 11110 | 67 | 22 | 43 |
| 3 | 00111 | 67 | 26 | 38 |
| 3 | 11001 | 67 | 20 | 43 |
| 3 | 11010 | 67 | 13 | 44 |
| 3 | 11100 | 67 | 29 | 34 |

This eliminates the single quotient strategy under the stated gluing condition. The rank requirement of 67 is collective on a reducible limit, so this calculation alone leaves open mixtures of quotients on different components.

## Replay and scope

From the repository root run the [one-surface replay](cyclic-surface-single.md#replay) and the [tensor replay](cyclic-surface-tensor.md#replay), then

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 "$d/cyclic_surface_boundary.py"
python3 "$d/cyclic_surface_quotients.py"
~~~

The computations check the character lists, integer coefficients and finite ranks. The arguments about specialization and deformation are written proofs for review. They have not been formalized in Lean.
