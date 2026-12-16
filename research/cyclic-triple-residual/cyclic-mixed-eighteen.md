# Mixed degree-eighteen curves and a nearby crossing

Write $F_*$ for the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) in the order $u,v,T,x,y,w$, and set
$$
 A=u^3x^3,\qquad E=uT^3yw,\qquad G_c=7F_*+(c-5)E .
$$
Write $X$ for the hypersurface in the fiber under consideration. The fixed target has $c=5$. All five other mixed coefficients in $G_c$ are exactly five. Let $\gamma$ act on $u,w$ by opposite cube roots and fix the remaining four coordinates.

**Results.** In the mixed cubic branch chart defined below, with the four cubic forms over $\mathbb F_5$ and four sextic forms over $\mathbb F_{25}$, there are 52 normalized Gram data giving embeddings on the reduction. Each admits a lift to a one-dimensional family of smooth degree-eighteen genus-four curves on the exact target. At every such reduction the **entire** local Hilbert scheme has dimension one, allowing the symmetry to break. In particular no characteristic-zero surface of curves on the fixed target can specialize there, even with ramification. The counts are of presentations up to the stated normalizations. We do not count distinct components.

There is also an algebraic $c_0$ and a smooth embedded curve on $G_{c_0}=0$ where two actual branch tangents pair nontrivially against $A$. At a place over five,
$$
 c_0\equiv 5+2\cdot5^7\pmod {5^8}.
$$
The full completed local Hilbert ring there over $\mathbb C$ is $\mathbb C[[p,q]]/(pq)$. On setting $c=5$ the crossing smooths. We exhibit smooth Hilbert points over the exact target in the same residue class. On the integral model for the exact target the relative trace generates a torsion module of length seven. It gives no certificate.

## The chart and its trace

Over $[a:b]\in\mathbb P^1$ use cubics $B,C$ whose product has six simple zeros. Take the bidegree $(3,3)$ curve $D$ on a smooth quadric with second coordinate $h$ and equation $Ch^3=B$, homogenized in that coordinate. This is smooth and connected by the branch condition, with genus four by adjunction. Write $\pi$ for the first projection. Put
$$
 s=Ch,\qquad r=B/h,\qquad
 s^2=Cr,\quad r^2=Bs,\quad sr=BC .
$$
These sections have degree three on the base in the sense that they belong to $\pi^*\mathcal O(3)$. The algebra $\pi_*\mathcal O_D$ has basis $1,s,r$ with summands of degrees $0,-3,-3$. This follows by eliminating $r$ where $C$ is a unit and $s$ where $B$ is a unit. Let $\gamma h=\zeta_3h$.

Use nonzero cubics $U,L$ and four binary sextics $V,P,X_1,Y$ to give the map
$$
 \phi=[sU:V:P:X_1:Y:rL].
$$
We use the order $V,P,X_1,Y,L,U,B,C$ for the eight coefficient slots. The pullback bundle has degree 18 when the sections have no base point. For the equation $G_c$ the substituted result is a binary form of degree 36. Let $J$ be its coefficient differential at fixed $c$ and $J_{-1}$ the same partials acting with input and output degrees decreased by one. Their sizes are $37\times44$ and $36\times36$.

For an embedding in a smooth member the corank-one test is
$$
 \operatorname{rank}J=36,\qquad
 \dim\ker J_{-1}=2,\qquad
 \operatorname{rank}[J\mid BC^2 U^3 X_1^3]=37 .
$$
Indeed the [invariant normal argument](cyclic-character-indices.md#a-positive-pairing-test-for-the-order-three-subgroup) gives $\det\mathcal N=K_{\mathbb P^1}$ for $\mathcal N=(\pi_*N_{D/X})^\gamma$. The frame bundle in this chart fits into
$$
 0\longrightarrow\mathcal O^3\longrightarrow\mathcal B
   \longrightarrow T_{\mathbb P^1}\longrightarrow0,\qquad
 \mathcal N=\ker(\mathcal O(6)^4\oplus\mathcal O(3)^4\longrightarrow\mathcal O(36))/\mathcal B .
$$

Here are the local details for the mixed branch type. The six section variations supply all invariant projective tangent slots, by the three summands of the cover algebra and the Euler sequence. For variations of $B,C$, lift locally to the smooth source and take the normal class, which is independent of the lift. The three scalings are common section scale and the changes $r\mapsto\lambda r,\ s\mapsto\mu s$, with $B,C$ multiplied by $\lambda^2/\mu,\mu^2/\lambda$ and $L,U$ scaled inversely to $r,s$. Differentiation along a base field gives one further relation modulo these scalings. Away from branch the two generator scalings are independent on $B,C$, and injectivity of the curve differential separates the base field from the scalings. At $B=0$, $B'$ detects the base field, $U$ is a unit by immersion in the parameter $s$, and $C$ is a unit. These separate the two generator scalings, with a nonzero base section detecting common scale. At $C=0$ interchange the roles. Thus the relations span the rank-four kernel for the projective normal bundle. Passage to $X$ gives the stated formula since the map to its hypersurface normal is surjective and invariants are exact.

The frame bundle has six sections and its twist by $-1$ has two, both with vanishing $H^1$. At rank 36 the invariant normal bundle has two sections and one obstruction dimension. The twisted kernel test forces splitting $(0,0,-2)$, so the two sections wedge to a generator of the Serre dual of the obstruction space. The last column is the restriction of $A$. Its boundary pairs nontrivially with the wedge exactly when it raises the rank. This is a tangent test.

## The reduction census

The [first replay](cyclic_mixed_eighteen.py) uses $B,C,U,L$ defined over $\mathbb F_5$. It allows all four base rows over $\mathbb F_{25}$, including dependent rows. As in the [smaller-degree calculation](cyclic-character-indices.md#two-different-branch-types-on-the-same-cover), use one $B$ per Frobenius type, projective $C,U$ and all nonzero $L$. Matching the three points by Frobenius type descends the projectivity. The two generator scalings normalize $B,C$ since their exponent matrix has determinant three, invertible modulo four. A common section scaling normalizes $U$. This leaves 285 pairs of branch cubics, 156 choices of $U$ and 624 choices of $L$. Stabilizers can still cause repetitions.

At five divide by seven. The four sixth powers of the base rows must sum to
$$
 -B^2 C^4 U^6-B^4 C^2 L^6 .
$$
For their $4\times7$ coefficient matrix $M$ the Hermitian matrix $H=(M^{[5]})^\top M$ gives the sum by sending entry $(i,j)$ to power $5i+j$ in $b/a$. Separate $\mathbb F_{25}$ into the prime field and a trace-zero line. The resulting linear maps on symmetric and skew matrices have ranks 27 and 21 respectively, on 28 and 21 columns. The skew part must vanish since the right side is defined over the prime field.

Matching the two summands in the cokernel of the symmetric map leaves 24,728 choices. Test all five matrices in each affine line. The counts by rank from two to seven are
$$
 570,\quad376,\quad1146,\quad3886,\quad28948,\quad88714 .
$$
Only ranks at most four are possible. In rank four, diagonalize over $\mathbb F_5$ and keep four row forms with nonzero weights. Each weight can be absorbed by a sixth root over $\mathbb F_{25}$ by surjectivity of the norm. The matrix is realizable over $\mathbb F_5$ exactly when the product of the weights is square. Indeed nonsquare weights can then be paired, using the two orthogonal columns $(1,1),(1,-1)$ of norm two after rescaling. All full-rank Hermitian factorizations differ by a unitary change of the four base coordinates since their columns span and their pairings agree. This preserves the Fermat fiber, commutes with $\gamma$ and preserves the dimensions of the full deformation spaces. It need not preserve $A$ or the equation at higher precision.

### Dependent rows

If $H$ has rank three then $M$ must have rank three, since rank four would force $H$ to have rank four. Its rows therefore span the same space as the rows of $H$. In 372 cases there is a base point. In the other four $L,U$ vanish together at $b=0$ away from $BC=0$, identifying the three sheets.

In every rank-two case $U=C,\ L=\pm B$ and
$$
 H=-\operatorname{coeff}(B^2)^\top\operatorname{coeff}(C^2)
   -\operatorname{coeff}(C^2)^\top\operatorname{coeff}(B^2).
$$
The base rows lie in the span of $B^2,C^2$ and at most one additional sextic $Z$, since the row space of $M$ contains that of $H$ and has dimension at most three. To see why the free $Z$ cannot yield an embedding, use the second ruling $h:D\to\mathbb P^1$, a finite flat map of degree three. The sections $C^2,B^2$ have ratio $h^6$ and no common zero, identifying $\pi^*\mathcal O(6)$ with $h^*\mathcal O(6)$. Relative to $C^2$ the other two slots $sU,rL$ equal $h,\pm h^5$.

Multiplication by $Z$ on $h_*\mathcal O_D$ takes values in its twist by six. Its characteristic polynomial gives a monic cubic relation for $Z$ with coefficients of degrees $6,12,18$ on this line. Thus products of $n\ge2$ sections from the six slots span at most
$$
 (6n+1)+(6n-5)+(6n-11)=18n-15
$$
dimensions, using $1,Z,Z^2$. For a closed embedding the ambient polynomials would eventually span all $18n-3$ sections by Serre vanishing and Riemann–Roch. This eliminates even the rank-three factorizations of a rank-two Gram matrix.

### Full-rank rows

| Gram type | Base point | Branch differential fails | Stationary elsewhere | Immersed with collisions | Embedded |
|---|---:|---:|---:|---:|---:|
| Realizable over $\mathbb F_5$ | 312 | 6 | 6 | 6 | 36 |
| Requires extension | 744 | 16 | 0 | 4 | 16 |

The base-point test uses common zeros of the four rows with $BC$, or with both $U,L$. Branch immersion requires $\gcd(B,U)=\gcd(C,L)=1$. In all remaining cases the four rows have no common zero. In the embedding column the degree-four invariant monomials span the entire degree-24 system on the quotient line, separating base points and base tangents. Also $U,L$ have no common zero, separating distinct sheets off branch.

For the other immersions the base rows alone detect every base tangent by their Wronskians, including the check at infinity. To verify collisions, first solve for two distinct finite base arguments at which the four rows are proportional. The replay uses the divided minors in two variables, then directly checks proportionality on the resulting polynomial quotient. It takes a further gcd comparing $uw,u^3,w^3$ with the corresponding powers of the base-row scale. These three invariants separate the order-three orbits, so a remaining root gives two different source fibers with intersecting images. In the stationary column a common zero of the base Wronskians and the differentials of the normalized cubes occurs where $uw\ne0$. There it suffices to differentiate cubes since three is a unit.

Among the 62 immersions, ranks of $J$ equal to $37,36,35,34$ occur $34,16,8,4$ times. The respective twisted kernel dimensions are $2,2,3,4$. All sixteen corank-one data already have a nonzero quadratic equation at five, regardless of the orientation used to evaluate the source.

## Allowing all deformations

The [second replay](cyclic_mixed_deformations.py) treats deformations of the smooth source and its map, modulo frames. For embeddings this is the full Hilbert germ, since being a closed immersion is open here. For other maps we work with deformations of the map modulo source isomorphisms, with special fiber identified. A possible finite stabilizer does not affect the dimension bound.

### Coordinates

The canonical model is the given $(3,3)$ curve in the Segre quadric by adjunction. Its complete intersection resolution in $\mathbb P^3$ gives $H^1(\mathcal I_D(k))=0$. As in the [canonical chart](cyclic-genus-four.md#a-chart-covering-all-embedded-deformations), the canonical embedding and its quadric and cubic therefore lift and still cut out the curve. The unique quadric stays smooth and can be trivialized in the formal neighborhood after choosing a frame. Vary all sixteen coefficients of
$$
 C h^3+H h^2+D_1 h-B=0
$$
with $H,D_1$ binary cubics initially zero. The first projection stays finite flat of degree three. Now $s=Ch,\ r=B/h=Ch^2+Hh+D_1$. Both are regular in their twists, using the equation near $h=\infty$ for $s$ and near zero for $r$. The basis $1,s,r$ persists by reduction, and multiplication is given by
$$
 s^2=Cr-Hs-CD_1,\qquad sr=BC,\qquad r^2=Bs+D_1r+BH .
$$

Write $t=b/a$. On the overlap multiply the transition of $\pi^*\mathcal O(6)$ by $1-\rho$ for an infinitesimal linear combination $\rho$ of
$$
 s/t,\quad s/t^2,\quad r/t,\quad r/t^2
$$
in the first chart's frames. These four classes give a basis of $H^1(\mathcal O_D)$ by the free algebra description. The relative Picard space is smooth since $H^2(\mathcal O_D)=0$, so the invertible tangent map gives full formal coordinates. The same conclusion follows by correcting the transition modulo successive square-zero ideals. This choice works in characteristic five.

The line bundle and its sixth power have vanishing $H^1$. For a free section parameter $P_0$ with component lengths $7,4,4$, solve on the two charts in common frames by iteration
$$
 P_a=P_0+(\rho P_a)_{\ge0},\qquad P_b=(1-\rho)P_a.
$$
The projection keeps nonnegative powers of $t$ in each component. Thus $P_b=P_0-(\rho P_a)_{<0}$ is regular at infinity in the appropriate twists. The iteration terminates at each finite precision and gives coordinates because it is the identity at $\rho=0$. Two iterations suffice for the quadratic calculation. The analogous splitting trivializes the equation bundle. When the lower errors vanish, the next error on the first chart is already a global section in the original frame.

This gives $16+4+6\cdot15=110$ variables and $37+34+34=105$ equations. Remove the two projective line frames, scale of the curve equation and common scale of the six sections. These eight directions are infinitesimally free since a genus-four curve has no vector fields, the two projections are surjective and the equations and sections are nonzero.

### Three linear blocks and the dimension test

Use shifts $0,1,2$ from the weights $0,1,2$ of $1,s,r$. A section of weight $i$ varies in weight $i+j$ for shift $j$. The invariant variables are exactly the 44 binary coefficients of the first calculation. The six invariant frame directions can be taken as the four linear base changes and the two generator scalings. The scalar base change supplies common section scale after adjustment by generator scalings since six is invertible. The other shifts each have 33 variables, consisting of 16 base-row changes, 11 changes for $u,w$, four coefficients of $D_1$ or $H$, and two Picard variables. Each has one frame direction. The changes $h\mapsto h/(1+\epsilon h)$ and $h\mapsto h+\epsilon$ change $D_1$ by a nonzero multiple of $B$ and $H$ by a nonzero multiple of $C$ respectively. Fix one such coefficient in each block.

The replay evaluates the two other differentials by the multiplication table. In particular the coefficient of $D_1s+Hr$ from the two sixth powers is
$$
 2 B^3 C L^6-2 B C^3 U^6 .
$$
For a tangent vector, compute the actual second error of the six sections and project each block to the left kernel of its linear matrix. The linear and constant errors are checked to vanish. Polarization gives **all** the quadratic equations after solving the linear image. The following are the counts and the dimensions of the graded pieces after one additional linear slice in the remaining tangent variables. For quadratic tests the table uses the quotient by the quadrics only, an upper bound. Trailing zeros are suppressed.

| Ranks | Tangent dimension after frames | Count | Slice calculation |
|---|---:|---:|---|
| $(37,32,32)$ | 1 | 26 | $1$ |
| $(36,32,32)$ | 2 | 16 | $1,1$ |
| $(35,31,31)$ | 5 | 8 | $1,4,6,4,1$ |
| $(37,30,30)$ | 5 | 6 | $1,4,2$ |
| $(37,30,30)$ | 5 | 2 | $1,4,6,4,1$ |
| $(34,32,32)$ | 4 | 2 | $1,3,6,10,15,19,21,21,19,15,11,7,4,2,1$ |
| $(34,32,32)$ | 4 | 2 | $1,3,6,10,15,19,21,21,19,15,10,6,3,1$ |

For the last four data both transverse blocks have full column rank after fixing frames. Solving their pivot equations gives the identically zero transverse variables by uniqueness, since they vanish on invariant inputs. Thus only the binary equations remain. On a hyperplane in the four free coordinates solve the 34 pivot equations recursively in three parameters through degree fifteen. At each monomial use the negative of the pivot inverse applied to the error, and project to the three-dimensional cokernel for the residual series. Sixth powers use Frobenius in the parameter variables and the binary variable together.

For truncated series take all monomial multiples up to the cutoff and eliminate in order of increasing total degree. Nonpivot counts in each degree are the graded dimensions since the truncation retains the entire ideal modulo the next power of the maximal ideal. A zero in degree $n$ gives $\mathfrak m^n=\mathfrak m^{n+1}$ in the actual slice, hence $\mathfrak m^n=0$ by Nakayama. When using only quadrics the same upper bound follows since they are initial forms of actual equations. All slices are therefore zero-dimensional. One linear cut lowers dimension by at most one. Conversely on the invariant slice there are 38 variables and only 37 equations. This proves dimension exactly one, also when the tangent space has dimension five.

### Lifting to the fixed sextic

For a given actual orientation, work over a finite unramified extension of $\mathbb Z_5$ containing its residue field, with the exact $7F_*$ substituted in the invariant slice. Pick six transverse frame coordinates by a unit minor. The resulting 37 equations in 38 variables have special fiber of local dimension one. Cut once more by a linear parameter through that residue point making its special fiber isolated, extending the residue field if necessary. Such a hyperplane exists by avoidance of the finitely many minimal primes of dimension one.

In the completed regular local ring of dimension 39, the 37 equations, the cut and the uniformizer form a system of parameters, hence a regular sequence. The cut ring is finite free of positive rank over the complete DVR. Finiteness follows by lifting a basis modulo the uniformizer and using completeness, and freeness follows from the nonzerodivisor property. Thus there is a point on the fixed target after a finite extension, possibly ramified. Use algebraic lifts of the frame constants and the cut. The isolated special fiber makes the cut morphism quasi-finite in a neighborhood, so the resulting generic points there are algebraic over the number field of definition. The uncut binary incidence has local dimension at least one on that fiber. The frame minor stays invertible. For embeddings this gives an actual one-dimensional family of images with $A|_D\ne0$ since the base rows are independent and $U\ne0$.

Finally the special fiber bound for the **full** deformation space bounds the dimension at every generization by upper semicontinuity of local fiber dimension. One may use the Hilbert scheme for embeddings and a framed smooth-source map chart for the other immersions. The bound is geometric and survives any finite base change. This proves the claim for good reductions of the stated kind. Curves with other residue data or bad reduction remain open.

## The crossing and its smoothing

The [third replay](cyclic_mixed_crossing.py) uses the following orientation, with coefficients in increasing $b$-degree.

| Form | Coefficients modulo five |
|---|---|
| $V$ | $(3,4,0,3,0,3,1)$ |
| $P$ | $(2,2,0,0,0,4,4)$ |
| $X_1$ | $(3,3,0,1,0,0,1)$ |
| $Y$ | $(4,0,0,3,0,2,3)$ |
| $L,B$ | $(1,0,0,1)$ |
| $U,C$ | $(1,0,0,2)$ |

This is an embedding by the degree-four invariant test. The three ranks at $c=0$ modulo five are $36,32,32$. The twisted rank is 34. The sum of the coefficient functionals in degrees 12 and 24 spans the left kernel of $J$ and evaluates to $1,3$ on the columns for $A,E$ respectively.

Number coefficients from zero, flattening the eight slots in the stated order. Fix indices $32,35,36,40,41,42$ at the indicated integers. Their frame minor is a unit. Set aside the last two free coordinates $39,43$ and row 24. The other 36 rows have an invertible minor in the other 36 variables. After implicit solution write $g$ for row 24. Its two derivatives at fixed $c$ are given by the Schur complement of the pivot minor in the sliced differential.

Impose the 37 equations and those two derivatives in the 38 slice coordinates and $c$. The replay checks that this square differential has rank 39 at five and the Hessian of the residual in the two free coordinates is
$$
 \begin{pmatrix}0&1\\1&4\end{pmatrix}\pmod5 .
$$
The derivatives are exact modulo five by changing each coordinate by five, differencing modulo 25 and dividing by five. All denominators are units. The $c$ derivative of $g$ is three modulo five by the $E$ column and the normalization of the left kernel at row 24. Hensel's lemma gives a unique critical lift, algebraic by the nonsingular square system. Seven digit corrections, checked by substitution, give
$$
 c_0\equiv156255\pmod{390625},\qquad v_5(c_0-5)=7 .
$$

The curve and ambient hypersurface stay smooth and the curve stays embedded. At the lift the invariant rank is exactly 36 by the Schur equations. The twisted rank stays 34 by the minor and the two twisted frame sections. The augmented rank with $A$ stays 37. The transverse ranks stay maximal after frames, so the implicit elimination again leaves only the invariant equations. The Hessian is nonsingular. The formal Morse lemma gives the full node $\mathbb C[[p,q]]/(pq)$ after choosing a complex embedding. Its two branch tangents form a basis, giving nonzero alternating trace by the binary test. No single branch carries the two-form.

Now use the two free displacements $\xi,\eta$ from the critical lift as coordinates, keeping $g$ integral by the unit minor. At $c=5$ the constant term has valuation seven since $g_c$ is a unit. Each linear coefficient is divisible by $5^7$ since the gradient vanished at $c_0$. Consequently
$$
 5^{-6}g(5^3,5^3 z,5)\equiv z+2z^2\pmod5 .
$$
This is a convergent integral series on $\mathbb Z_5$. The replay also checks the reduction by independently solving the 36 pivot equations at all five values of $z$ modulo five. Both roots $0,2$ are simple, so each lifts on the exact sextic. The derivative in $\eta$ is nonzero there. Fixing $\xi=125$ therefore gives isolated algebraic solutions by the square differential in the other 37 coordinates. Before this final cut each Hilbert point is smooth of dimension one, with the transverse ranks still maximal. This supplies explicit lifts at the protected coefficient and explains why the nonzero pairing at $c_0$ does not persist there.

### Where the trace goes on the exact model

There is a stronger integral statement at the displayed residue point. Let $R=\mathbb Z_5$ and $\mathscr H$ be the completed local Hilbert scheme for the **fixed** equation $7F_*=0$ over $R$. Then
$$
 \mathcal O_{\mathscr H}\simeq R[[p,q]]/(pq-5^7),\qquad
 \bigwedge\nolimits^2\widehat\Omega_{\mathscr H/R}
      \simeq R/(5^7)\, dp\wedge dq .
$$
The relative normal-sequence trace of $A$ generates this torsion module.

Indeed all the frame and transverse eliminations above work over $R$ by unit minors. The character grading can be used over $R$ itself via the action of $\mu_3$, or just by the explicit algebra basis. The equation is $g(\xi,\eta,5)=0$. By the Hessian minor there is a unique critical point of this function in the residue neighborhood, with both displacements divisible by $5^7$ by Hensel applied to the gradient. Its critical **value** still has valuation seven since the adjustment changes the value only modulo $5^{14}$. As an independent check, the replay fixes $c=5$ and solves the 36 pivot equations and two gradient equations modulo $5^8$. The remaining value is $4\cdot 5^7$ modulo $5^8$, agreeing with $-2g_c$ after division by $5^7$ and reduction. Translate to that point. The quadratic part reduces to $\xi\eta+2\eta^2$, which factors into distinct linear forms. The factors lift over $R$ by Hensel, so a linear change and a unit make this part $pq$. At each degree $n\ge3$ write the homogeneous error as $pP+qQ$ and change $q,p$ by $-P,-Q$. These changes converge formally and remove all higher terms. Absorb the remaining unit into one variable. The differential relation $q\,dp+p\,dq=0$ now gives the second isomorphism, with annihilator $(p,q)$.

Here the trace is defined even on a singular base. To see this, work first on the relative Hilbert scheme near the given point with smooth universal curve $f:\mathcal D\to H$ in $X\times_R H$. The immersion is regular locally by smoothness over $H$. Write $N$ for its normal bundle. Differentiate the universal ideal in the parameter variables holding $X$ fixed. This gives a morphism $N^\vee\to f^*\Omega_{H/R}$ independent of the chosen generators. Its second exterior power, using $\det N=\omega_f$ by the sextic volume and adjunction, gives
$$
 N\longrightarrow \omega_f\otimes f^*(\bigwedge\nolimits^2\Omega_{H/R}).
$$
Apply $R^1 f_*$ to the boundary of $A$ in the relative normal sequence, then use the trace $R^1 f_*\omega_f\simeq\mathcal O_H$. The top direct image with the indicated tensor factor is $\bigwedge^2\Omega_{H/R}$, as follows by a free presentation and right exactness in degree one, using flatness of $f$. These operations commute with passage to the closed fiber and completion. Evaluating on two tangent vectors at the residue point gives precisely the wedge pairing computed above, nonzero modulo five. Hence the completed section generates by Nakayama.

In particular the trace at this germ has exact additive order $5^7$. It gives a nonzero class in relative two-forms modulo 25 and even modulo $5^7$, yet vanishes upon inverting five. A modular test must distinguish torsion from two independent motions on a characteristic-zero surface.

## Replay

From the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_mixed_eighteen.py"
python "$d/cyclic_mixed_deformations.py"
python "$d/cyclic_mixed_crossing.py"
~~~
