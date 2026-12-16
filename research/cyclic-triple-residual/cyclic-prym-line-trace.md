# One surface detects every first-order direction in characteristic five

**Exact rank calculation and transfer argument for review.** On the Fermat reduction $X_5$ of the protected fourfold, take the [surface of ordinary lines](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic) $\mathcal S$. The coherent trace to two-forms on the single smooth component through the displayed point
$$
      H^1(X_5,\Omega^3_{X_5})\longrightarrow H^0(\mathcal S,\Omega^2_{\mathcal S})
$$
has rank **426**, the entire source. The rank on the protected labels alone is **67**. A determinant of a power series matrix of size 426 reduces the proof to a small calculation over $\mathbb F_5$.

We give a sufficient mixed-characteristic lifting test below, allowing nodal unions. There is no lifting assertion for the family. A single line on this open is obstructed. In particular the ranks in this note do **not** establish a solution of the protected characteristic-zero problem.

## A formula on the surface

Use the four undivided and three divided equations of the [surface chart](cyclic-prym-frame-surface.md), with $r=0$, reduced modulo five. Take $a,b$ in the spatial order $u,v,x,y,w$, with $a_y=0,b_y=1$. The two variations $\delta_1,\delta_2$ are in the coordinates $b_w,p$. In the record order $u,v,T,x,y,w$ denote by $A_0$ the vector $a$ with $T=1$ inserted and by $B_0$ the vector $b$ with $T=0$ inserted. These are independent, and span the line. Write
$$
 D(s)=\det[a,b,\delta_1 b+s\delta_1 a,\delta_2 b+s\delta_2 a,\mathbf e_y] .
$$

For a degree-six homogeneous polynomial $P$ the desired coefficient of the trace in $db_w\wedge dp$ is, up to a common sign,
$$
        \boxed{\qquad [s^4]\,P(B_0+s A_0)\,D(s) .\qquad}             \tag{1}
$$
Indeed use the volume trivialization and the connecting map of the normal sequence to pass from $P$ to a class in $H^1(\Omega^3)$. Pull back to the universal line and take the relative trace on $H^1$ of its canonical bundle. The normal lifts are $P\partial_T/F_T$ and $P\partial_y/F_y$. In the chart $y=1$ one has $T=s$ and the two partials are $s^5$ and 1. Contracting the projective volume by the two normals as in the [individual trace computation](cyclic-prym-frame-surface.md#identification-with-the-line-trace) gives the numerator of (1) divided by $s^5$, with $ds$ and the base volume. Taking the coefficient of $ds/s$ proves (1). In particular the protected source $u^3 x^3$ uses the very same formula as $2T^4vx$, the reduction of the dual numerator.

For completeness, the 426 monomials with exponents at most four form a basis for these normal classes. The Euler sequence restricted from $\mathbb P^5$ gives $H^1(T_{\mathbb P^5}|_{X_5})=0$ by the hypersurface sequence. Its global sections are the linear vector fields modulo Euler. They contribute the monomials $x_i^5x_j$ in the degree-six quotient by the equation, since $6=1$ in the field. The equation itself belongs to their span. Thus the quotient giving $H^1(T_{X_5})$ consists of precisely the box monomials. Use the nonvanishing residue volume for the identification with $H^1(\Omega^3_{X_5})$.

## One arc and two independent tangent columns

Work over $\mathbb F_5[z]/(z^{426})$ at the point
$$
        a=(0,2,1,0,2),\qquad b=(3,3,4,1,0),\qquad p=2 .
$$
Prescribe
$$
                     b_w=z,\qquad p=2+z+z^5+z^{13}.
$$
The unit Jacobian minor $J=2$ at the origin gives a unique lift of the remaining seven variables. Evaluate the **two surface tangent columns** along this arc, solving with the same minor. The calculation does not differentiate the arc in place of either tangent column. Such a pullback of a two-form to a curve would be zero.

The [replay](cyclic_prym_line_trace.py) uses Newton doubling, then checks the equations and both linearized systems through order 425. At $z=0$ the determinant is $D(s)=1+4s+s^2$. For each monomial take the coefficients of (1) in increasing powers of $z$. Order the rows by putting the protected exponents first, then sorting within each part by the exponent of $T$ modulo three and finally lexicographically by the six exponents. The protected rule for $(i,j,k,l,h,n)$ is
$$
                 2i+3l+3h+n+3=0\bmod 6,\qquad k\ne2\bmod3 .
$$
These are the [two characters](cyclic-prym-fixed.md#labels-and-consequences) including the volume shift. The leading square submatrices for this sign convention give

| Rows | Size | Determinant modulo five |
|---|---:|---:|
| First protected sign | 41 | 1 |
| Both protected signs | 67 | 1 |
| Entire box | 426 | 4 |

Thus no constant linear combination over an algebraic closure can vanish identically on the component. It suffices to evaluate the local coefficient functions by a ring homomorphism to the truncated ring. The rank is a statement about actual regular two-forms on the surface open. No independence assertion in its de Rham cohomology is used.

## Projecting before a proposed lift

Over a field containing the sixth roots let $K$ act on points with weights $(2,0,0,3,3,1)$ mod six. The sum of the six translates of each line still has rank 67 on these labels. Indeed on the indicated component of the base form the trace of the family obtained by translating the map is the original trace preceded by pullback by that element. Summing gives six times the original trace on invariant classes and zero on the other characters. This kills the holomorphic volume character. The six translates in this assertion are taken **over the same parameter**. One may further project away the invariant part for the cubic rotation by subtracting its average, giving precisely the 67 labels on $H^1(\Omega^3)$.

Here is a lifting test that allows components besides these lines. Work over a discrete valuation ring of mixed characteristic $(0,5)$, for instance the integers of a finite extension of $\mathbb Q_5$. Use the smooth protected model $\mathcal X$. Suppose the following data are available.

* A smooth relative surface $U$ over the ring, which may be affine.
* A proper flat family of nodal curves $f\colon\mathcal C\to U$ smooth on the generic fiber of the valuation ring, with a map $g\colon\mathcal C\to\mathcal X$. Shrinking the base is allowed. Assume over the special base that the nodes are sections with smooth simultaneous normalization, with local node equation $xy=0$ there. Étale localization for these conditions suffices.
* On the smooth special components the sum of the traces of **one** of the protected degree-six numerators is nonzero as a two-form on the base.

Then the protected characteristic-zero certificate exists. In particular the last condition holds if the special components map as the six translated lines above, on a separable dominant base change of the indicated surface, with any further components contributing zero for the chosen label. This statement requires an actual lift of the whole family as specified. An abstract cycle sum over the residue field does not provide that lift.

To prove the test, use the normal-sequence class on the integral fourfold with the indicated numerator. Its construction via the simple-pole volume and the normal sequence is integral, with the desired reduction. There is a trace map
$$
    H^1(\mathcal X,\Omega^3_{\mathcal X/R})\longrightarrow
                         H^0(U,\omega_{U/R})
$$
for valuation ring $R$. Pull back, take the natural map from top differentials to the dualizing sheaf
$\omega_{\mathcal C/U}\otimes f^*\omega_{U/R}$ and apply the map induced on $H^1$ by $Rf_*\omega_{\mathcal C/U}\to\mathcal O_U[-1]$ tensored by $\omega_{U/R}$. These operations commute with reduction. Explicitly, the top differential map is the adjunction determinant, obtained at a node $xy=h$ by wedging with $d(xy-h)$ in smooth local coordinates and using the equation as conormal frame. The relative trace for proper flat Gorenstein curves is the duality trace, dual to the constants map. One may use a complex computing $Rf_*$ and its dual for relative duality, with the trace dual to the unit under derived base change. The base change is Tor-independent by flatness.

On the special fiber the trace is the sum on the normalization. The top differential map there factors through the top differentials on the normalization followed by inclusion into the dualizing sheaf. This can be checked on the smooth locus of each component, since the dualizing sheaf is invertible and the fiber reduced. In the nodal coordinates the inclusion allows the two regular differentials with zero residues in the description by opposite residues. The trace then sums by duality with restriction of constants. Thus the integral trace has nonzero reduction. Smoothness of the base implies the two-form cannot vanish generically.

In characteristic zero pass to complex coefficients by embedding the field of definition of the finite data. Compactify and resolve the base and total curve family to smooth projective varieties, keeping the given smooth open, and resolve the maps. The generic trace on this open is the restriction of the compact cylinder on the $(3,1)$ piece, by functoriality of pullback and integration along the smooth proper family. Equivalently use the map on coherent top forms and relative Serre trace there. The normal-sequence class is the top symbol of the degree-six numerator. Hence the pullback from the protected sector to the projective threefold is nonzero. Duality and the [single-support argument](cyclic-prym-single.md) give the assertion.

## Replay and remaining construction

Use Python 3.10 or later, python-flint, PyYAML and SymPy.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_frame_surface.py"
python3 -B "$d/cyclic_prym_line_trace.py"
~~~

The finite checks are the three displayed determinants and the surface calculation. The transfer test requires mathematical review. The next question is whether the line obstruction (2) of the [surface chart](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic) can be canceled at nodes without canceling the trace. No smoothing with the required trace is known. Prepared with OpenAI Codex assistance.
