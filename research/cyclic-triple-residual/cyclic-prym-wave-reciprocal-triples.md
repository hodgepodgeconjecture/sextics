# Moving the three reciprocal sheet values

**Results for review at the fixed coefficients.** Use the curve, elliptic map $p$, differential $\eta$, and physical scales in the [triple correspondence](cyclic-prym-wave-triples.md#moving-the-triples). Over $\mathbb C$ we obtain the following.

* The [equal-$W$ calculation](cyclic-prym-wave-triple-boundary.md) cannot give a nonzero compact trace from its 43 choices with a common two-form. Four critical points force this conclusion. It uses the small dimensions of the spaces of two-forms on the individual boundary surfaces.
* Requiring collinearity in **$(u,1/W)$** gives a new correspondence. It transfers any successful compact input with multiplier **168**. Allow the projective incidences and multiplicities specified below.
* Inside this family take $W_i(1-\lambda u_i/x)=W_*$, where $\lambda$ moves with $z$. We construct a formal lift of all five tests with the prescribed six residues, regular through all four critical points and with vanishing restriction to $s=1/x=0$. The verified ranks at each point are five for the individual residues and four for the other two tests with two constraints. Only the mixed part of the two-form is used for the residues.

As before we can realize the five identities over the field, with arbitrarily many terms of these expansions at general points of $s=0$. This statement about meromorphic forms gives no global holomorphic extension. The [protected instance](../../data/cyclic-triple-residual/instance.rec) remains open. [Replay](cyclic_prym_wave_reciprocal_triples.py). Prepared with OpenAI Codex assistance.

## Why a second velocity matters

In the [boundary coordinates](cyclic-prym-wave-triple-boundary.md#the-branches-at-infinity) write
$$
 w=z^2-4,\quad k=5/7,\quad G=27z^2,\quad T_z=6z(w+2k),\quad
 F=T_z+4q(w+k^2),\qquad \psi=\frac{\partial_q a}{Z^2\theta}.
$$
Here $\psi^6=6^3(w+2k)^3/(q^4 z w F^5)$. The four critical points for the projection of $F=0$ to $q$ are
$$
             q=-\frac{T_z}{4(w+k^2)},\qquad
             f(z)=343z^4-2709z^2+3078=0.                              \tag{1}
$$
They are simple, with $F_q\ne0$. At any of these points on the local cover with parameter $\tau=F^{1/6}$, $dq=0$ as a cotangent vector in the $z,\tau$ plane. But $\psi\,dq\wedge dz$ is a unit volume form. This is the reason the [absolute lift](cyclic-prym-wave-triple-boundary.md#regularity-over-a-complete-curve) involved a division by $F_z$.

On the ordinary 40 choices of equal-$W$ triple the differential $\eta_i$ restricted to $s=0$ is a multiple of $dq$. The Hensel calculation there remains valid at (1). The replay checks that $D_S,C_S$ and $1+q\xi$ are units at every point, for all root triples $S$ and all six slopes $\xi$. The last three choices have $s^2R$ a unit. Indeed a failure of $1-\lambda_0^6\ne0$ in their limiting sets $\lambda_0 S$ would give $D_{\lambda_0 S}=0$. On these choices $\eta_i$ vanishes at $s=0$ even in the normal direction, by $I/R^2=O(s^2)$ with $J/R^3$ a unit. Thus these local charts after taking the sheet and extracting the indicated units are smooth. The only ramification needed at (1) is the sixth root of $F$.

### Small boundary surfaces

Suppose there is a compact input giving nonzero physical trace on the 43 triples. Use proper trace first to descend any extra field extension, keeping the three positions summed. Work on a smooth projective model $M$ of the unordered triples with common sheet, allowing disjoint components. We claim that one could choose such an input whose two-form restricts to zero on **every** ordinary component over $s=0$.

To see this, on such a component the field over $q,z$ is given by
$$
 g_0^2=4D_S,\qquad y=\psi/r,\qquad
 y^6=\frac{27\cdot 6^3 (w+2k)^3D_S}{q^4 z w F^5 C_S}.
                                                                         \tag{2}
$$
Indeed $y=k(\partial_q a)/(z(sW)(0))$. Use either constant sign when $D_S$ is constant. The sixth-root extension has full degree by the order along $F$. Deck rotation of $W$ acts inversely on $y$.

The two primitive sixth-root characters together have dimension **at most 36** on holomorphic two-forms of each such surface. We give just an upper bound, checking generic divisors on the $(q,z)$ product of projective lines. A form in these characters is a sum of terms
$$
                   A(q,z)\,g_0^e y^{\pm1}\,dq\wedge dz,\quad e=0,1 .
$$
Separate the signs of $g_0$ by the involution when necessary. If the order of the factor after $A$, counting the ordinary top differential on the base, is $\alpha$ in base units, a pole of $A$ of order $b$ requires $b<1+\alpha$. This follows from the ramification contribution $m-1$ at index $m$. It also bounds the zero needed at a negative order. Here $D_S$ and $C_S$ are coprime and squarefree with $\deg C_S=\deg D_S+3$, checked by reduction.

For $y$ the only possible finite poles of $A$ are simple at $D_S=0$ and $w+2k=0$. No poles are possible at infinity in either variable. This gives at most $(1+1)(2+1)=6$ coefficients for each $e$. For $y^{-1}$ allow simple poles at $q=0,D_S C_S=0,zw=0,F=0$. The denominator has bidegree at most $(7,6)$, and the orders of $A$ at both infinities must be at least four. Thus at most $(3+1)(2+1)=12$ coefficients occur for each $e$. Further conditions from resolving the surfaces can only decrease the bound.

Apply the [correspondence argument for the slopes](cyclic-prym-wave-slopes.md#sufficiency-and-necessity) to the sum of the three marked positions. It is linear in the correspondence. A nonzero compact moment gives a projected correspondence from $H^2(M)(-1)$ to the protected pair with full image in type $(3,1)$, of dimension 67. Only the two primitive characters of the input are needed. In this argument surjectivity on the negative sign lets us prescribe the $Ru^3$ symbol, hence a nonzero moment. Indeed the companion map to the product of the lines and the elliptic curve lands in the known 26-dimensional space in that character and the projected transpose is injective there.

Now intersect the source successively with the kernels of restriction to smooth models of the ordinary boundary components. Use the graphs of their maps to $M$ after resolution, with the character projections. All these kernels and images are comparison-compatible over a number field. The [projected rank proof](cyclic-prym-single.md#the-projected-rank) applies unchanged to the resulting image. It uses Galois-stable subquotients after finite extension and strictness, which also hold for kernels of these maps on the source. At each intersection we lose at most 36 of the 67 dimensions by strictness, so the projected rank must return to 67. This proves the claim. Equivalently one can use [absolute irreducibility in the two signs](cyclic-prym-global.md) with the rational pairing of signs. All covers and correspondences here are defined over number fields.

For this input, near (1) the restriction of each $\sigma$ to $s=0$ vanishes. Also the tangential part of $\eta_i$ vanishes at the point there. Consequently every $\eta_i\wedge\sigma$ vanishes there. Use the same reasoning at the parity translate, since (1) is invariant. This is impossible for the nonzero compact $u^2$ moment. In the local coordinates that moment requires the sum with $v_i^2=(su_i)^2$ to give a nonzero constant times $\psi\,ds\wedge dq\wedge dz$, a unit. Common reference scales and the six conjugate sheets can be evaluated on the same local cover. This proves the stated limitation on the 43 triples. It explains why prescribing a nonzero boundary restriction merely on the surfaces (2) would not suffice.

## A transfer with reciprocal coordinates

Let $P$ be a mark on the proper wave curve $C$ with nonconstant elliptic image. Take ordered $Q_1,Q_2$ with
$$
                   p(P)+p(Q_1)+p(Q_2)=O .
$$
On this curve $\Gamma\subset C\times C$ intersect with the determinant of $1,u,1/W$ at the three marks, divided by the three diagonals as in the [original transfer](cyclic-prym-wave-triples.md#proof-of-4). Use the complete divisor of the resulting section, including multiplicities and points at infinity. Then for $\nu_j=u^j\eta$, $j=1,2$,
$$
       \frac12\sum_{\rm ordered}
             \left(\nu_j(P)+\nu_j(Q_1)+\nu_j(Q_2)\right)=168\,\nu_j(P).
                                                                         \tag{3}
$$

Here the linear series has degree 18. There are six simple poles of $u$ at infinity and twelve of $1/W$ at branch points. Its three sections have no common zero after these poles are allowed. The pencil through $P$ is the slope
$$
                  f_P(Q)=\frac{1/W(Q)-1/W(P)}{u(Q)-u(P)}
$$
of degree 17. Its poles are the twelve branch points and the five other points over $u(P)$. In particular the zero of the determinant outside the diagonals means equality of the two slope values.

No component of $\Gamma$ can be contained in this equality. Each projects onto $C$ by both projections, since these maps are finite. No component lies on a diagonal. Take $Q_1$ at each of the twelve branch points. Then $p(Q_2)=-p(P)$, so $Q_2$ must be over $u(P)$ if the slopes are equal. Of the five candidates only the opposite sheet $W(Q_2)=-W(P)$ works, by nonconstancy of $p(P)$. Thus the second projection on that component has degree at least twelve, already its full degree on $\Gamma$. This would make the component all of $\Gamma$, generically reduced by separability. For general $Q_1$ the slope would then be constant on a full $p$-fiber, forcing $f_P$ to factor through the degree-twelve map, impossible by its degree.

The divided section has degree $2\cdot12\cdot18-12-12-48=360$. On projection to either copy of $C$, both positive terms in the divisor class give zero trace of $\nu_j$. Indeed its restriction to each pole section of the series is zero, at the branch points because $p=O$, and it has zero absolute trace on the $p$-fibers. The diagonals contribute $-12\nu_j(P)$ on each projection as in the original transfer. This gives $(360-24)/2=168$, proving (3) by evaluation on linearly equivalent divisors.

Thus existence of a compact input with nonzero moment is equivalent to existence on these reciprocal triples with a common form and the stated projective conventions. Pull back the form from $P$ and take the ordinary traces, including parity. The converse simply sums allowed contributions. This statement does not require any fixed prescription of the slope of the line.

## A motion through the critical points

Use $s=1/x$, $v_i=su_i$. Choose a nonzero constant $\epsilon$ and put
$$
              \lambda=\epsilon z f(z),\qquad
              W_i(1-\lambda v_i)=W_* .                                 \tag{4}
$$
Thus the three positions lie on one reciprocal line. The choice is compatible with parity. We first work with the 40 ordinary branches deformed as below. Their sheet orbits are kept in full.

For $S$ as above, indexed by $\xi$, define
$$
 \begin{aligned}
  X_\xi&=(1+q\xi)(1-\lambda\xi)^2,
       & D&=\sum X_\xi,\quad P=\sum_{\xi<\nu}X_\xi X_\nu,\quad V=\prod X_\xi,\\
  C_*&=4VD-P^2,\qquad
       & g_*^2&=4D,\quad b_*=-2P/g_*,\quad r^6=C_* /(27D).
 \end{aligned}                                                         \tag{5}
$$
Here $P$ is the pair sum. At $\lambda=0$ the $D,C_*$ recover precisely $D_S,C_S$. The limiting elliptic points
$$
           (X_\xi/r^2,(g_*X_\xi+b_*)/r^3)
$$
are collinear. The corresponding limits $r_\xi=(sR_i)(0)/k$ are $r/(1-\lambda\xi)$.

For the lift in $s$, take $i(v),j(v),t$ as in [the scaled equations](cyclic-prym-wave-triple-boundary.md#the-branches-at-infinity). Use (5) now with $X_i=i(v_i)(1-\lambda v_i)^2/k^2$. Solve
$$
       j(v_i)=t k^3 (g_* X_i+b_*)/(1-\lambda v_i)^3 .
$$
These equations start with the distinct simple roots $\xi$ of $v^6+1$. The implicit solve and the six sheet choices are regular at (1) by the unit checks. They give (4) with $sR_i=k r/(1-\lambda v_i)$ using the lifted $r$. At the general point the elliptic images are distinct and all $W_i$ finite and nonzero.

### The two matrices

Use the derivation $\mathcal T=F_z\partial_q-F_q\partial_z$, so $\alpha\wedge dF=\alpha(\mathcal T)dq\wedge dz$ in the two base variables. In this paragraph (5) means the limiting values only. Set
$$
 \begin{aligned}
 \ell &=\tfrac16(\mathcal T\log C_*-\mathcal T\log D),\\
 A_{S,\xi}&=\frac{D C_*}{2 D X_\xi-P}
                         (\mathcal T X_\xi-2X_\xi\ell),\\
 Z_{h,S}&=\sum_{\xi\in S}\frac{\xi^h}{1-\lambda\xi},\qquad h=1,2 .
 \end{aligned}
$$
Set $A_{S,\xi}=0$ off $S$. These entries are rational in $q,z$. In particular
$$
                    \eta_\xi(\mathcal T)=\frac{2r A_{S,\xi}}{g_*C_*}.
$$
The six entries sum to zero in each column. The replay also gives the polynomial form of the velocity by clearing the denominator.

At each of (1) the 20 columns of $A$ have rank **five** and the 20 columns
$$
        \left(Z_{1,S},Z_{2,S},\mathcal T Z_{1,S}+\ell Z_{1,S},
                                      \mathcal T Z_{2,S}+\ell Z_{2,S}\right)
                                                                         \tag{6}
$$
have rank **four**. Here $\lambda=0$, but $\mathcal T\lambda=-F_q\epsilon z f'(z)\ne0$. Thus we can use just the derivative in $\lambda$, with $X_\xi'= -2\xi(1+q\xi)$. This is the extra velocity missing for equal $W$.

For the exact lower bounds the replay reduces at 1009 and works over the four-dimensional algebra cut out by $f(z)$ after substituting (1). Multiplying each column also by $z,z^2,z^3$ gives ranks 20 and 16 over the prime field. The polynomial is separable there. This proves the assertions at all four characteristic-zero points. Indeed restriction of scalars before reduction gives at least the same ranks over the cyclotomic number field, by lifting nonzero minors, and these attain the sum of the four individual upper bounds. The required units lift by the same argument with norms.

### Lifting to every order

Work over the semilocal ring of the four points in the $q,z$ plane, extending by the indicated units as needed. The matrix maps onto the sum-zero space and onto four coordinates are surjective there by the ranks at the maximal ideals. Our order $n\ge0$ correction to the two-form is
$$
             d\left(s^{n+1}\frac{\psi}{r} H_S\,dF\right),              \tag{7}
$$
where $H_S$ is regular there and may have an even and an odd part in $g_*$. All primitives are regular on the covering charts because $\psi\,dF$ is regular. The data use actual scales, as $\psi/r=k(\partial_q a)/(z(sW_*)(0))$. Evaluate the [five tests](cyclic-prym-wave-triple-boundary.md#a-frame-for-the-five-tests) by summing the three positions and all 40 choices, dividing the sheet sum by six and averaging parity.

The limits of the first four forms in that frame are $\xi^m\eta_\xi$, $0\le m\le3$, with $\eta_\xi$ restricted to the boundary. The two other limits in the log basis for the individual positions are
$$
      -2k^3\xi^h \left(r_\xi(ds/s-\tfrac13 d\log G)+dr_\xi\right),
                 \qquad h=1,2.                                        \tag{8}
$$
This is the same reduction as [formula (7) at equal sheets](cyclic-prym-wave-triple-boundary.md#a-frame-for-the-five-tests), using the scale of the individual position. It uses only $I/R_i^2,J/R_i^3$ for that position. In particular no equality of their scales is needed.

Use units $ds\wedge dz\wedge da/(Z^2\theta)=-\psi\,ds\wedge dq\wedge dz$. At order $s^n$ the correction to the six entries before combining by $\xi^m$ is
$$
                4(n+1)\sum_{S\ni\xi}
                      A_{S,\xi}\,\frac{H_S^{\rm odd}}{g_*C_*}.
$$
For $n=0$ prescribe $-1/(54\xi^2)$ to obtain the desired positive residues with the residue convention. This agrees with the target in orders $m=0,1,2,3$. For later steps solve for the three errors in $m=1,2,3$ by interpolation in the sum-zero space. The unweighted term vanishes identically by collinearity. The odd solves can use $H_S^{\rm odd}$ equal to $g_* C_*$ times a rational function.

For the even solve impose $\sum Z_{h,S} H_S^{\rm even}=0$ for $h=1,2$. Summing (8) against (7) first gives a term with $r Z_{h,S}$ multiplying the differential of the weight, and one with $-(n+1)d(r Z_{h,S})$ multiplying the weight. The $d\log G$ terms vanish by the imposed conditions. Differentiate the zero sums to combine the two terms. This leaves the order $s^n$ correction
$$
         -4 k^3(n+2)\sum_S H_S^{\rm even}
                             (\mathcal T Z_{h,S}+\ell Z_{h,S}).
$$
This supplies the two missing values by (6). The targets are the [functional (8) of the boundary calculation](cyclic-prym-wave-triple-boundary.md#a-frame-for-the-five-tests), in particular $2k^3[h=2]/9$ initially. At subsequent steps the errors after dividing by the stated units are still regular. The factors from the reference scales cancel, and differentiation of $\psi$ in (7) only uses its log derivative wedged with $dF$, eliminating the pole at $F$. All remaining terms come from series with unit denominators there. This proves the induction. Each branch has zero tangential restriction of the two-form along $s=0$.

All sheet products used in the tests are independent of the sheet choice. The two signs were summed in the displayed corrections. Parity takes $z,q,\xi,\lambda$ to their negatives, preserving the conditions and the prescribed residues as a set. As in the [descent of the weights](cyclic-prym-wave-triple-boundary.md#back-to-algebraic-weights), the solves may be averaged over parity and the permutations from the field extensions, using the common reference scales at evaluation. This proves the formal assertion with the full physical trace.

## Field identities for the same motion

For general constant $\epsilon$ the [exact correction of the five tests](cyclic-prym-wave-triple-rank.md#matching-the-five-tests) works on (4) as well. For clarity, deform the ordinary generic-base equal-$W$ triples in $\epsilon$ at zero. The implicit equations in the paragraph after (5) are simple at $\epsilon=0$ on the 40 formal branches for general $s$. The claim for all 43 generic choices follows also by the [irreducible degree-43 calculation](cyclic-prym-wave-triples.md#forty-three-triples-with-a-common-sheet-value). The nonvanishing of the implicit Jacobian is independent of ordering and common sheet. At zero the formulas merely eliminate the line and scale by the symmetric functions of its three distinct roots. The lifted positions are algebraic, and differentiation in the base commutes with this specialization since the Jacobian is a unit. Thus the nonzero minor spanning the primitive space **including the wave symbol** persists for general $\epsilon$. This is exactly the spanning condition used for matching the five tests. In particular this correction accounts for the seven third-order adjoints too.

Use the union of the finite generic orbits giving these lifts and those of the ordinary boundary branches, without duplication. As in [the approximation argument](cyclic-prym-wave-triple-boundary.md#back-to-algebraic-weights), approximate the formal primitives on the ordinary branches to any required order, prescribing zero to sufficiently high order at all other places over $s=0$. The ordinary prescription is stable under the local Galois action by the split root limits and the formulas for the lifts. Correct the high-order errors exactly over the field using the preceding spanning condition. The fixed differential operator used for this loses a bounded number of orders. Descent and the trace then give algebraic exact weights with both the field identities and any fixed initial terms of the formal construction at general $q,z$.

There are two limitations. The approximation need not be regular on an entire neighborhood of (1), even though the chosen formal coefficients are regular there. Also the exact forms used for the match give zero moving class modulo the adjoints. The purpose of the moving factor in (4) is to supply a direction compatible with compactness at points that force vanishing for constant sheet values. The remaining problem is to obtain a compact class with such a direction, or a genuinely non-exact solution of the full scalar identity.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_reciprocal_triples.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. The replay verifies the critical polynomial, velocity formula, units and ranks, using the earlier triple modules. The correspondence, rank argument on cohomology, formal lift and generic deformation are for mathematical review.
