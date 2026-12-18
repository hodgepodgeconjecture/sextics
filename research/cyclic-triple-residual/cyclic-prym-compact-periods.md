# Holomorphic weights from a varying sixth-root curve

**Construction for review, at $k=5/7$.** The [moving potential](cyclic-prym-potential.md) has algebraic derivatives coming from periods of genus-seven curves. They yield three independent **holomorphic one-forms** on a surface cover. The forms vary genuinely with a branch parameter. On a curve slice the derivative of every nonzero constant combination leaves the holomorphic subspace. We use this variation to make closed holomorphic two-forms for the [triangle equation](cyclic-prym-triangle.md#two-unrestricted-equations).

Placing one weight on the complementary sheet gives a nonzero contribution **modulo all the compact adjoints over the algebraic closure of the shape field**. We can even put the weight in the moving point's own field over the spatial base. This differs from a nonzero result after tracing the point back down. Indeed the [sum over a whole principal divisor](#putting-the-weight-in-the-point-field) cancels on the fourfold. The missing construction needs a surviving component. The [protected problem](../../data/cyclic-triple-residual/instance.rec) is open.

The inspiration for taking a limit of holomorphic forms is the [moving wave example](cyclic-prym-wave-motion.md). The aim here is to obtain varying weights from the potential equation itself. The [replay](cyclic_prym_compact_periods.py) checks the finite calculations. Prepared with OpenAI Codex assistance.

## A definite character and algebraic derivatives

Use five distinct finite branch points
$$
    x=(p,q,\lambda_1,\lambda_2,\lambda_3),\qquad
    b=(1,2,1,1,1)/6,\qquad
    y^6=\prod_i (u-x_i)^{6b_i}.
$$
Use the smooth compact model. The genus is seven by ramification, with four simple roots and a double root. Write $\omega=du/y$. Although this form has poles at infinity, its derivatives
$$
 \omega_i=\frac{b_i}{u-x_i}\omega,\qquad A_i=\int_\gamma\omega_i
$$
have zero residues. At finite branch points use the nontrivial inertia character, and at infinity the extra factor removes the pole. Here $\gamma$ runs over flat cycles on a local chart. We use the full period space, or equivalently the three independent columns given by a cycle basis in the relevant character.

For the eigenvalue $\zeta_6^{-1}$ of $y\mapsto\zeta_6 y$ there are no holomorphic forms. A polynomial multiple of $\omega$ cannot remove the poles at infinity and finite poles of a multiplier are impossible by local orders. In the conjugate character a basis is
$$
         u^i(u-q)\,du/y^5,\qquad 0\le i\le2 .
$$
Thus the first character of compact $H^1$ is entirely of type $(0,1)$ and has dimension three. The polarization gives a definite invariant Hermitian form. Its monodromy is finite since one also preserves a full lattice over the Eisenstein integers. More explicitly, intersect the rational primitive-sixth-root part with integral cohomology and use the complex embedding. This is a real lattice of rank six in the three-space, because the other embedding is its conjugate.

The $A_i$ satisfy
$$
 \sum_i A_i=\sum_i x_i A_i=0,\qquad
 d A_i=\sum_{j\ne i}(b_i A_j-b_j A_i)\,d\log(x_i-x_j).                    \tag{1}
$$
The relations come from differentiating $1/y,u/y$ in $u$. There are no others at any smooth configuration. A primitive projects to $f(u)/y$, and a finite pole of $f$ makes too high a pole. For polynomial $f$ of degree $n\ge2$ the differential divided by $\omega$ has a nonzero term of degree $n-1$ with leading multiplier $n-1$. This proves full rank three. The connection follows by partial fractions for the other-point derivatives and simultaneous translation for the diagonal one.

The entries are **algebraic**. Indeed (1) has logarithmic poles after resolving the divisors of the differences on a compactification. On a finite cover trivializing the finite monodromy its single-valued solutions have at most polynomial growth, by integration of the logarithmic system along radii, and so extend meromorphically. One can use the Riemann existence theorem for the finite cover and projectivity for algebraicity. Equivalently (1) gives the regular singular comparison directly. All calculations with a period column can use an algebraic horizontal frame over $\overline{\mathbb Q}$ up to constant linear combination. For instance take a frame normalized to the identity in three independent rows at a rational ordinary configuration. The Taylor recursions are over $\overline{\mathbb Q}$ and an algebraic relation of bounded degree over $\mathbb C$ descends by linear algebra on the coefficients.

## From periods to closed forms

Use
$$
     L=-Z-W,\quad M=ZW,\quad p=4M,\quad q=4M-L^2=-(Z-W)^2 .
$$
Take a local potential with $H_p=A_p,\ H_q=A_q$ at fixed $\lambda_i$, denoting rows by the corresponding branch name. By (1)
$$
   (p-q)H_{pq}-H_p/3+H_q/6=0 .
$$
Consequently $U=-2L A_q,\ V=4(A_p+A_q)$ solve (1) of the [potential construction](cyclic-prym-potential.md#an-arbitrary-endpoint). One need never integrate the potential itself. The closed one-form on the first sheet is
$$
 \boxed{\quad
    \alpha=-U\,d(Z^{1/3})+\frac{V}{6 Z^{2/3}}\,dM
       =\frac{A_p\,dp+4Z A_q(dW-dZ)}{6 Z^{2/3}} .
 \quad}                                                                    \tag{2}
$$
Here $d$ holds the three $\lambda_i$ constant. Interchange $Z,W$ for the other sheet.

## Extension at the boundary

For fixed distinct nonzero $\lambda_i$, (2) extends holomorphically on a smooth projective model of a finite cover of the $(Z,W)$-plane. We first check the divisors of $\mathbb P^1\times\mathbb P^1$. Orders below use the base uniformizer and can be fractional on the cover.

For a set $J$ let $B_J$ be the sum of the pair residue matrices of (1) for pairs in $J$. On the entries indexed by $J$ this sends $A_i$ to
$b_i\sum_{j\in J}A_j-(\sum_{j\in J} b_j)A_i$, and is zero elsewhere. At a single collision of multiplicity $m$ the only possible negative leading exponent is $-m(b_i+b_j)$, with the two leading entries opposite. This follows by taking the lowest Puiseux coefficient in (1). We have finite branching throughout.

* At $p=\lambda_i$ the exponent is $-1/3$ and the corresponding differential contains $dp$. At $q=\lambda_i$ it is $-1/2$ and $dW-dZ$ is a regular multiple of $dq$. Both become regular. Entries outside the colliding pair stay bounded, by the leading-coefficient calculation or (1).
* At $Z+W=0$ the pair $p,q$ collides to order two, so the possible exponent is $-1$. The sum $A_p+A_q$ stays bounded. Indeed the other three entries have derivatives of order at least $-1$ and no logarithms. Use $4Z(dW-dZ)-dp=-4(Z+W)dZ$.
* At $Z=0$ use $dp=4W\,dZ+4Z\,dW$. The factor $Z^{-2/3}dZ$ is regular on adjoining the cube root. At $W=0$ the generic point is ordinary for (2).
* At either infinity $p$ has a simple pole and $q$ a double one. On the sum-zero subspace the residue matrix is
$$
          2I+B_{\{\lambda_1,\lambda_2,\lambda_3\}}
                   +B_{\{p,\lambda_1,\lambda_2,\lambda_3\}} .
$$
  This follows by using difference orders $-1$ for $p$ against each fixed point and $-2$ for $q$ against every other point. Its eigenvalues are $5/6,5/6,4/3,2$. The smallest eigenspace is supported on the three fixed entries, and the $4/3$ eigenspace has zero $q$ entry. In particular $A_p$ has order at least $4/3$ since lower terms from the first exponent advance by integers. The two relations in (1) then give order at least $7/3$ for $A_q$. The factors $dp$ and $Z(dW-dZ)$ have log pole orders at most one and two, respectively. In other words their coefficients in a logarithmic cotangent frame have these pole bounds. Positive remaining orders remove the logarithmic pole as well.

For completeness, these checks on the normalization suffice for a **closed one-form**. Resolve the normal projective surface and let $E$ be the exceptional union, with normal crossings. The class on the complement of $E$ extends to degree one on the resolution by the residue sequence, since exceptional curve classes are independent by negative definiteness. Its restriction to a general very ample section downstairs, disjoint from the singular set, is holomorphic. Degree one on the resolution injects upon restriction to that curve. Indeed the norm of a nonzero holomorphic form paired with the pulled-back ample class is positive, by integration on the smooth locus, and use conjugation for the other type. Hence the extended class has type $(1,0)$. Subtract its holomorphic representative. The resulting differential on the smooth open is exact and has a rational primitive, by restriction to an affine open and algebraic de Rham comparison. The primitive cannot have a pole along any divisor downstairs, and so is constant by normality and projectivity. This proves extension. Further finite pullbacks preserve it.

## A varying holomorphic three-space

Take $\lambda_2=1$, with $\lambda_1$ and $\lambda_3$ generic. Restrict to $Z=1,\ W=x$. Thus
$$
        p=4x,\qquad q=-(1-x)^2,\qquad
        \alpha=\tfrac23(A_p+A_q)\,dx .
$$
Use a common finite normal cover of the line carrying the three columns of (1). On a smooth proper model the three forms are independent. Moreover **no nonzero constant combination has Gauss–Manin derivative in the $\lambda_3$ direction still of type $(1,0)$**. These assertions hold on further finite covers by trace. Here are the rank and interpolation arguments.

### The three columns

First the finite monodromy of (1) on this slice is irreducible. Otherwise there would be an invariant line by unitarity in dimension three. A nonzero column on that line would have five entries $g P_i(x)$, with
$$
 g=(x+1)^{-1}\prod_{a\in I}(x-a)^{-1/3}
                       \prod_{a\in J}(x-a)^{-1/2} .
$$
Here $I$ is a subset of the three roots of $\prod_i(p-\lambda_i)$ and $J$ a subset of the six roots of $\prod_i(q-\lambda_i)$. Indeed at each of these collisions a scalar solution has either trivial local monodromy or the displayed exponent. At $p=q$ the monodromy is trivial with pole order at most one. After division by $g$ the entries are single-valued without finite poles. The infinity bound gives polynomial degrees at most four since $1+3/3+6/2-5/6<5$.

For each of the $2^9$ choices put the five degree-four polynomials in (1). After dividing by $g$, impose the two relations and the five differential equations at $x=2,3,4,5,6$. The resulting matrix on 25 coefficients has rank 25 in every case at
$$
       (\lambda_1,\lambda_2,\lambda_3)=(3,1,2)\pmod {1009}.
$$
The replay uses square roots $260,469,55$ of the negatives in that order. All evaluation points are ordinary. These lower bounds lift to generic characteristic zero, since the square roots are simple and all choices of subsets are tested. This proves irreducibility. The map to the one-forms is equivariant and nonzero, since $A_p+A_q$ is not forced to vanish by the two relations. This gives independence.

### Testing variation

Let $l=\lambda_3$. The derivative, dropping the common factor $2/3$, is
$$
       \left(\frac{b_l A_p-b_p A_l}{p-l}
              +\frac{b_l A_q-b_q A_l}{q-l}\right)dx .                      \tag{3}
$$
This computes the connection by the lift fixing $x$. Work over an open parameter set where the normal cover spreads to smooth compact curves with the finite group acting. This can be done over a finite cover of the parameter line by spreading the Galois closure on the geometric generic slice. The kernel of the derivative modulo holomorphic classes is invariant under that group. If nonzero it must be the whole three-space. Then (3) minus a holomorphic differential would have a rational primitive for **each column**. This follows by the field description of second-kind cohomology. We can choose the primitives equivariantly by averaging. Since $A_p,A_q,A_l$ give an invertible three by three matrix on the columns by (1), the primitives must then have the form
$$
                         f A_p+g A_q+h A_l                              \tag{4}
$$
for a single triple $f,g,h$ rational on the $x$-line. For the descent, the row of primitives and the period matrix transform on the right by the same constant representation.

At a collision, the inverse of this period matrix is bounded. In fact in the three independent coordinates the residue of the connection has rank one and eigenvalue $-1/3,-1/2$ or $-1$ on its image. The determinant has precisely that order by its scalar equation. The minors have no worse order since the leading singular part has rank one and all its remaining terms are bounded. This includes $x=-1$ where the order is $-1$. Away from collisions use invertibility. Primitives of (3) have at worst orders $-1/3,-1/2$ at $p=l,q=l$ respectively, and no other finite poles. At $p=q$ the singular parts cancel in (3). Thus the three rational coefficients have no finite poles.

At infinity (3) is regular by the previous bounds, so the primitives are bounded. In the row basis $A_p,A_{\lambda_1},A_{\lambda_2}$ the coefficients of (4) are
$$
    f-h-\frac{(g-h)(p-l)}{q-l},\qquad
          -h-\frac{(g-h)(\lambda_i-l)}{q-l}\quad(i=1,2).
$$
These rows have orders $4/3,5/6,5/6$ with independent leading row vectors. Indeed the exponent 2 is excluded by the $q$ order and the residue eigenspace at 2 has nonzero $q$ entry. The first two eigenspaces give the stated coordinates by (1), with the two lowest exponents independent on the first two fixed entries. Equivalently, take solutions with independent leading vectors at each exponent, possible by eliminating equal leading terms and using finite branching. Thus the last two coefficients are bounded and the first grows at most linearly. Consequently
$$
                     \deg f\le1,\quad \deg g\le2,\quad \deg h\le0 .
$$

Now $f$ must vanish at $p=\lambda_1,\lambda_2$, since (3) has no primitive poles there and the singular part pairs $A_p$ only with the corresponding fixed row. Similarly $g$ vanishes at the four roots for $q=\lambda_1,\lambda_2$. The singular direction occurs at every such collision by the determinant calculation. Hence $f=g=0$. At $q=l$ comparison of the leading derivative of (4) with (3) would require $h=1/q'$ at **both** roots. These values are opposite and nonzero. This is impossible. The replay also gives ranks 6 and 7 for the corresponding interpolation and augmented matrices. This proves the variation assertion. In particular the three forms cannot all come by pullback from a fixed collection of curves with constant holomorphic subspace.

## Holomorphic two-forms

Put
$$
       \lambda_1=\epsilon,\qquad \lambda_2=1,\qquad \lambda_3=t+1 .
$$
We may take $\epsilon$ transcendental over the algebraic numbers. Use a smooth projective model of the finite extension of $\mathbb C(Z,W,t)$ with the periods and both cube roots, mapping to the $t$-line. The relative one-form (2) gives $\alpha\wedge dt$, regular over the generic fiber by the preceding extension argument. This is closed by (1)–(2). There are polynomials $P,D_0$ and a second independent parameter $\delta$ for which
$$
     \boxed{\qquad
      \sigma=\alpha\wedge
              \frac{P(t)\,dt}{\sqrt{(t-1)^2 P(t)^2+\delta D_0(t)}}
             \qquad}                                                    \tag{5}
$$
is holomorphic on a smooth projective cover. To see this choose $P$ vanishing to sufficiently high orders at the finite images of all vertical poles and include all finite bad fibers. Take $D_0$ squarefree, prime to $(t-1)P$, of sufficiently large even degree. The square root is generically simply branched at good fibers and unbranched above the bad ones and infinity. This follows also by looking at the pencil of its squares on the line. At the new simple branch points the differential $dt$ absorbs the inverse square root. At infinity the denominator degree can remove arbitrary fixed pole orders, including the contribution of $P$. This proves the claim. One can choose $P,D_0$ over the algebraic closure of $\overline{\mathbb Q}(\epsilon)$ by using models over this field. Further finite pullbacks preserve holomorphy by resolving the map to this model.

Multiplying both $U,V$ by the same scalar in $t$ allows (5) directly in (2) of the potential calculation. In the next application we **exchange the marking**. We keep (5) from the first sheet and put it on the point from the second sheet, using the full eight coefficients.

## A nonzero class before the final trace

Use the triangle base $(r,s,e)$ and take $t=s-r$ with
$$
 L=r+kt,\qquad M=e+st+t^2+t^{-2},\qquad Z+W=-L,\quad ZW=M .
$$
The parameters $Z,W,t$ are independent, since they recover $r,s,e$. Take the point $P_*=(t,W^{1/3})$. For **some period column** in (5), the term
$$
                      \Theta(P_*)\wedge\sigma                            \tag{6}
$$
is nonzero modulo the compact connection image over $\overline{\mathbb C(r,s,e)}$. Equivalently its scalar in (7) of the [triangle calculation](cyclic-prym-triangle.md#two-unrestricted-equations) is nonzero modulo all six adjoint images. The proof uses two successive limits and a collision on one line.

### Limits of the weight

If all columns gave zero we could work over algebraic closures of the indicated parameter fields. Indeed an identity with finitely many algebraic functions descends to an algebraically closed field of definition of its data. Spread the finite equations and a finite separable extension over a finite type algebra of constants, keeping denominators and discriminants nonzero in the function field, and specialize at a closed point. One can also apply normalized trace to keep the inputs in a finite field containing the outputs. In this argument only the compact connection is being quotiented out. Its matrices in the triangle frame are independent of $\epsilon,\delta$.

First let $\delta$ go to zero, taking the root with leading value $(t-1)P(t)$. Then take $\epsilon$ to zero. In each step use the constant coefficient of Puiseux series over the algebraic closure of the remaining function field. Arbitrary poles on the primitive side are allowed, since the spatial derivatives commute with taking the coefficient. At $\epsilon=0$ the period system (1) is regular at the generic shape and the specialized frame is still full by the determinant equation. The weight in the limit is
$$
                    \alpha\wedge dt/(t-1),\qquad
                   (\lambda_1,\lambda_2,\lambda_3)=(0,1,t+1).
$$

Near $Z=0$ choose the cycle from the interval between $0$ and $p$, taking the difference of two lifts to close it. The integral of $\omega$ has expansion
$$
   c\,p^{2/3}(-q)^{-1/3}(t+1)^{-1/6}(1+O(p)),\qquad c\ne0 .
$$
Indeed substitute $u=pv$ on the interval. The leading integral is a nonzero multiple of the beta integral with both arguments $5/6$. Differentiating at fixed $q$ or $p$ gives the two rows in (2). This is a constant linear combination of the specialized columns. Since $p=4ZW$ and $q$ tends to $-W^2$, the residue of $\alpha$ at $Z=0$ is a nonzero constant times $(t+1)^{-1/6}$. In particular after taking the second residue at $t=1$ the multiplier is constant and nonzero. The complementary point stays ordinary generically along this line.

To apply these residues to an alleged compact connection identity, first descend by trace to the field of the displayed data. At the generic line in coordinates $Z,t-1,r$, use the branch of the period column just described. Its expansion is in fractional powers of $Z$ with coefficients regular in $t-1$ after adjoining algebraic functions of $r$, by the interval expansion. The other marked root is a unit here. The curve connection is regular on the smooth locus and can be trivialized in the two normal directions by solving the two formal linear systems with identity initial matrix. Flatness makes the tangential connection independent of the normal coordinates in that frame. Thus taking the two residues of a compact connection image gives a connection image on the line. In detail use the coefficient of $Z^{-1}(t-1)^{-1}$ in the iterated Laurent expansions, times the tangential differential. Each normal derivative has zero such coefficient. This is the [two-residue argument](cyclic-prym-wave-motion.md#taking-the-two-residues-on-the-base), allowing finite ramification. The map from $Z,t,r$ to the shape coordinates is étale at the generic line since $W\ne0$ there.

### The remaining curve calculation

The resulting line and marked point are
$$
              s=r+1,\qquad e=-r-3,\qquad
              P_*=(1,h),\qquad h^3=-r-k .
$$
We claim that the projected third-kind lift $\nu$ of this point has $\nabla_r[\nu]$ outside the image of the proper connection on the line, even after finite extension. Here $\nabla_r$ denotes differentiation **along the line**.

First there is no nonzero constant part in the two rotation characters after any finite base change. For the first character the four level-one numerators of the triangle calculation are the holomorphic basis. For example the differential for $(i,j)$ is $a^{i-1}T^{3j}da/F_T$, regular by the orders at both ends and smoothness on the torus. Their derivatives along the line multiply by $-(T^3+a-1)$ at pole two. Together with the four holomorphic columns and the eight gradient rows these have rank 16 at $r=2$ modulo 1009. Thus the map from the holomorphic subspace to the quotient by it under the connection is invertible. In the conjugate character use the negative transpose by the flat pairing and isotropy of the holomorphic subspace. In particular the restriction of $\operatorname{Pic}^0$ of a smooth projective compactification of the total surface has zero projection here up to isogeny. Indeed its degree-one classes restrict to flat sections, and their holomorphic part would be in this kernel. The rank statement persists on a generically étale cover. The replay checks smoothness both at $r=2$ and at $r=-k$ by the two quartic discriminants.

If $\nabla_r[\nu]$ were a proper connection image, subtracting a proper class would give a flat lift of the three specified residues. We recall the [collision argument](cyclic-prym-wave-motion.md#a-transverse-collision-gives-the-obstruction). On an affine open of a finite base cover with disjoint sections the flat class lifts to degree one of the total punctured surface by Leray, since the base has no second cohomology. The residue sequence on a smooth projective compactification places the cohomology class of the horizontal residue divisor in the span of vertical classes. Adding the coefficientwise conjugate uses that this span is defined over the rationals. Clearing denominators and possible integral torsion puts a positive multiple of
$$
             2P_*-\zeta P_*-\zeta^2 P_*
$$
in the restriction of $\operatorname{Pic}^0$, where the last two points denote rotation in $T$. The zero constant-part calculation makes this a torsion divisor class.

At $r=-k$ all three points coalesce at $(1,0)$ with $F_a=1-k\ne0$. A torsion section through zero must vanish identically by étaleness. Yet integrating $da/F_T=-dT/F_a$ along the fiber from $(1,0)$ to the three points with these coefficients gives leading term $-3h/(1-k)$. This is a local Abel integral through zero and contradicts identically zero. This proves the claim and hence nonvanishing of (6).

## Putting the weight in the point field

The preceding nonvanishing need not rely on adjoining an extra cover **after** choosing the point. Let $Y$ be a finite model over $t,L,M$ carrying the radicals, period column and weight in (5). Use a primitive element $f$ integral over $\mathbb C[t,t^{-1},L,M]$ by clearing denominators. On the spatial base with coordinates $y,x,v$ from (1) of the triangle calculation, use instead the implicit position
$$
                       s-r-t=\eta\, v f                                    \tag{7}
$$
with $\eta$ a further independent parameter. Use the same definitions of $L,M$ and the same marking $W^{1/3}$. Take a branch through the chosen data at $\eta=0$. It exists over the algebraic closure of the function field by simple implicit lifting, since the cover is étale at the generic starting point and the initial derivative in $t$ is $-1$. Dominance over $Y$ persists by independence at the limit. The weight pulls back holomorphically, and now $f$ can be recovered from the point and the spatial coordinates. Thus it belongs to the point field. The class over the algebraic closure is still nonzero, by the same coefficient argument at $\eta=0$.

There is an important cancellation. On $uw=1$, take a finite cover of the fourfold obtained by adjoining the indicated data with $t=a,\ W=T^3$. On the open slice the left side minus the right side of (7) is integral over the coordinate ring. The **sum over its whole zero divisor with multiplicities**, weighted by pullback of (5), has zero Gysin image on the projective fourfold. Indeed take the normalization and a smooth projective resolution also resolving the map to the model carrying the form. Cup product with a principal divisor is zero. Pole components lie over the boundary $uw=0$ since the function is integral on the open. Exceptional components mapping into codimension at least two have zero $(3,1)$ pushforward, for instance by pairing with a $(1,3)$ form pulled back from the fourfold. The boundary hyperplane sections are smooth by reduction at five and have zero holomorphic two-forms by weak Lefschetz. They cannot contribute either. This argument applies to each finite ambient cover taken with the specified marking.

Thus nonzero **before** the final point trace, even with holomorphic weights defined over the point field itself, does not give a protected certificate. A useful next step is to split such a relation or construct a divisor class on the cover on which the weighted pushforward is nonzero. The [single-support theorem](cyclic-prym-single.md) only requires one surviving projection.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_potential.py"
python3 -B "$d/cyclic_prym_compact_periods.py"
~~~

Use Python 3.10 or later with SymPy. Keep the triangle replay beside both programs. The second replay checks the residue spectra and coordinates, all 512 rank calculations, the variation interpolation and the slice determinant and discriminants. The period, extension, variation and Gysin arguments are for review.
