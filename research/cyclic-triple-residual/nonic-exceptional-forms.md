# A target-character surface over the \((X_0,Y_0)\) line

Use the [27-parameter base-denominator family](nonic-integral-support.md) and coordinates \(X=X_0,x=X_1,w=X_2,y=Y_0,a=Y_1,z=Y_2\). The protected polynomial is \(F=w^6+\beta w^3+C_0\), the denominator on the sextic is \(d(X,x,y,a,z)\), and the source is \(A=X^3 y^3\).

## An explicit surface with two protected-character forms

Let \(L=\{x=a=z=0\}\) in the base. Its preimage is the smooth plane sextic
\[
C:\quad w^6+\tfrac57 X^3w^3+X^6+y^6=0.
\]
It is smooth by the Fermat reduction at five and has genus ten. Asking for multiplicity at least three along this line cuts the affine denominator parameters from 27 to 18. The [exact replay](nonic_target_elliptic.py) constructs their ordered chart and specifies an integral parameter vector with its last coordinate zero.

Blow up the protected sextic along \(C\). The three linear normal coordinates give the projectivized normal bundle \(C\times\mathbb P^2\). On the exceptional divisor the strict transform cuts out the ternary initial cubic \(T(x,a,z)\), whose coefficients are binary sextics in \(X,y\). For the example the coefficient of \(x^3\) is zero. The point \([1:0:0]\) is a section. Write \(T=x^2 L_1+xQ_2+P_3\). Projection from this point gives the binary quartic \(H=Q_2^2-4L_1P_3\), with relative differential proportional by a constant to the residue differential on the ternary cubic. On the chart \(z=1\) it is \(da/(2xL_1+Q_2)\).

For the classical invariants \(I,J\) of \(H\), the discriminant \(4I^3-J^2\) is nonzero. Their degrees are 24 and 36, and their monic gcd is \(X^2y^4\). The valuation pairs \((\operatorname{ord}I,\operatorname{ord}J)\) at \(X=0\) and \(y=0\) are \((2,6)\) and \((4,6)\). The cover \(C\to\mathbb P^1_{[X:y]}\) is unramified over both points. Hence the Weierstrass model requires exactly one rescaling at each point above \(y=0\). The fundamental line bundle changes from \(\mathcal O_C(6)\) to \(\mathcal O_C(5)\). The different orders of \(I^3\) and \(J^2\) at \(X=0\) also show that the fiber's \(j\)-invariant varies. [Binary quartic invariants](https://people.maths.bris.ac.uk/~jb12407/ANTS-XV/papers/ANTS-XV_fisher.pdf)

The smooth relatively minimal elliptic model has a section. Its holomorphic two-forms are parametrized by \(H^0(C,K_C\otimes\mathcal O_C(5))=H^0(C,\mathcal O_C(8))\), of dimension 39. In the original adjunction presentation these are degree-nine numerators vanishing on \(y=0\). [Schütt–Shioda, Theorem 6.8](https://arxiv.org/pdf/0907.0298)

The base and normal volume forms together have the determinant character of all six original coordinates. Division by the cubic \(T\) subtracts the denominator character 010. Since the protected residue has character 100, its adjunction numerators have character 011. In the degree-nine numerator space the two monomials of this character are
\[
X^4y^5=A\,Xy^2,\qquad Xw^3y^5 .
\]
Both vanish on \(y=0\) and both have \(w\)-degree below six, so they survive minimalization and are linearly independent on \(C\). They span the protected-character two-forms on this surface. Extending a form to a resolution of the whole denominator divisor and identifying its global image with the specified target are still open. A section having a multiple of \(A\) as numerator does not establish that global pairing.

## Global tests in the same family

For a nonconstant \(j\)-invariant and smooth generic transverse cubic, a necessary linear condition cuts the affine dimension from 18 to 17. Indeed, the ordinary identities make both numerator fields logarithmic for \(d\): each field sends \(d\) to a multiple of itself. The first normal term forces its normal components to vanish along the line, since a smooth ternary cubic has independent partials. At the next order its tangential part differentiates the cubic by a linear change of normal coordinates and a scalar. It therefore annihilates \(j\). As \(j\) varies on the projective line, both tangential fields are radial on the affine cone. Write their restrictions as \(sE,tE\), with \(E\) the Euler field. The first two ordinary identities along the line give \(2s=\beta t\) and \((\beta^2-4C_0)t=0\). Both fields vanish there. Their normal linearizations must now be scalar: subtract the Euler part from an infinitesimal linear symmetry of the cubic and obtain a linear syzygy of its three quadratic partials. Smoothness makes the partials a regular sequence, with first Koszul relations in degree two.

The replay imposes these linear restrictions on the entire first-equation solution space. The resulting matrix has rank 41 on 259 homogeneous coordinates; its denominator projection has vector dimension 18. In the ordered triple chart the only additional linear condition on the denominator is \(v_{18}=0\). The explicit example already satisfies it.

The explicit example fails the global Jacobian test modulo 101. The earlier 21 necessary quadrics have no common zero on a projective 13-plane through it. Their cubic multiples span all 8568 quintics there. This bounds the candidate dimension by four in the full triple family.

### Complete exclusion when the elliptic fibers vary

Impose the two remaining ordinary identities on the same numerator, including all numerator directions allowed by the linear jet equations. The resulting space has 18 homogeneous denominator coordinates and 200 further numerator coordinates. Expanding the two identities gives 1737 coefficient equations. Treat the 3600 mixed products of denominator and numerator coordinates as independent unknowns. Their coefficient matrix has rank 1696 over the rationals. Fraction-free elimination gives 37 independent necessary quadrics involving only the denominator. Their primitive integer rows retain rank 37 at 101.

The [quintic replay](nonic_varying_cubic_obstruction.py) proves that these quadrics have no common projective zero. Modulo 101 the dual of the degree-four quotient has dimension 324. A linear functional on degree five annihilating the ideal gives 18 elements of this dual by multiplying quartics by the 18 coordinate functions. The resulting functionals must agree on every way of writing the same quintic monomial as a coordinate times a quartic. These compatibility equations have rank \(18\cdot324=5832\), their full column count. Hence the cubic multiples of the 37 quadrics span all quintics. Since the quadrics are integer consequences obtained over the rationals before reduction, a nonzero maximal minor at 101 proves the same spanning statement over the rationals and over the complex numbers.

This excludes every certificate in the ordinary denominator construction whose generic transverse cubic over this line is smooth with nonconstant \(j\). The explicit surface retains both protected-character forms. The obstruction concerns the global identities required to produce the protected target from this construction. Smooth cubics with constant \(j\) and singular generic cubics require a test without the varying-fiber jet equations.

### Complete exclusion for every generic fiber type on this line

Return to the full 18-dimensional affine family with multiplicity at least three on the line. Keep all 231 independent numerator directions and impose both ordinary identities. In the integral homogeneous chart, two of the 1816 coefficient equations add to a nonzero multiple of \(v_0v_{18}\). Every actual denominator has \(v_0\ne0\), hence \(v_{18}=0\) for every solution, including isotrivial and generically singular cubics. This algebraic argument imposes no condition on the numerator jets. On that hyperplane the 4158 mixed products have rational rank 1783. Fraction-free elimination leaves 31 denominator quadrics that are independent modulo 101.

The [unrestricted replay](nonic_triple_line_obstruction.py) computes the quartic dual, of dimension 1149, and tests its compatibility in degree five. For any quintic monomial having a quartic divisor that is a leading term, one quartic relation rewrites it in terms of lexicographically later quintics. The replay checks the strict ordering at every substitution. Only 3417 quintic monomials have no such divisor. Additional quartic relations on these remaining values have full rank 3417 at 101. Exact elimination of the mixed products before reduction therefore gives the characteristic-zero obstruction by the same maximal-minor argument as above.

Consequently **no member of the 27-parameter ordinary base-denominator family with multiplicity at least three over the \((X_0,Y_0)\) line can give a certificate**. This includes a singular generic cubic, a constant-\(j\) smooth cubic, and vanishing cubic initial form. It settles this line independently of the character of the exceptional forms. Other centers and denominators of lower multiplicity along this line remain possible.

## The fixed surface and a completed multiplicity test

Set \(Z=\{X=z=0\}\) in the five-variable base. All denominators contain \(Z\), and their only possibly nonzero first normal derivative there is \(h=\partial_X d|_Z\), an octic in \(x,y,a\). The linear combination of its coefficients at \(a^8,y^6a^2,x^2ya^5,x^6a^2\) with weights \(1,1,42/5,1\) is always 222139. Thus the geometrically irreducible base hypersurface is smooth at the generic point of \(Z\). Its local ring there is a discrete valuation ring. [Stacks Project, Lemma 10.119.7](https://stacks.math.columbia.edu/tag/00PD)

On \(Z\) the restricted sextic surface \(S\) has equation
\[
w^6+x^6+y^6+a^6+\tfrac57 xya w^3=0 .
\]
It is smooth: at a singular point with all coordinates nonzero the four logarithmic derivatives would force \((5/7)^6=6^3 2^3\); a zero coordinate forces them all to vanish. It is therefore geometrically integral, and its monic equation in \(w\) is irreducible over the function field of the affine base plane. A monic factorization of \(F\) over the fraction field of the base hypersurface would specialize at the discrete valuation ring to a factorization of the same degrees on \(Z\). This proves that the entire divisor on the protected sextic is geometrically integral for every denominator in the affine family. Monicity gives the required injection into the quotient over the fraction field.

The singular scheme of this divisor restricts to \(h=0\) on \(S\), by the Jacobian minors and smoothness of \(S\). This complete-intersection curve has degree 48 and arithmetic genus 241, counting its scheme structure. At a generic simple zero of \(h\) away from ramification, with nonzero coefficient of \(z^2\) in \(d\), the normal quadratic term is \(Xh+kz^2\). Its rank is three. The [fixed-surface replay](nonic_transverse_cubic.py) checks these generic conditions for the distinguished base representative.

For comparison, the triple center over \(a=0\) inside \(Z\) also has an 18-parameter family. One transverse cubic is \(pUt^2+qV^2t+rU^2V\), where \((U,V,t)\) are the normal coordinates \((X,z,a)\). In its degree-three Jacobian ring a functional with value one on \(UVt\) takes \(A\) to \(-2qy^3/r\), equal to \(631/3\) at \(x=y=1\). The generic fiber of its exceptional surface has Weierstrass equation \(Y^2=X'^3+(4pqr)^2\), obtained by completing the square in \(t\) on \(U=1\) and inverting \(V\). Removing \(y^6\) from \(pqr\) gives a degree-12 binary form of maximum root multiplicity two, away from the branch values of the genus-ten Fermat curve. Its minimal fundamental line bundle is \(\mathcal O_C(4)\), and its geometric genus is \(h^0(C,\mathcal O_C(7))=33\). The cubic symmetry fixing \(Z\) acts on the three normals with weights \((1,2,0)\) and on the equation with weight one. The fiber residue has weight two. The base is fixed, so every holomorphic two-form on this surface has weight two, while the protected target has weight zero under this generator. This symmetry obstruction applies to every smooth generic transverse cubic of this character over a center fixed pointwise by the generator.

### All curve centers of multiplicity at least four on the fixed surface

The [classification replay](nonic_fourfold_centers.py) works over the algebraic closure. At an unramified generic point a center of order four projects to a plane curve whose defining polynomial occurs at least three times in \(h\). Thus the plane curve is a line or an irreducible conic.

* For lines \(y=ta\), the linear order-four jet equations give the necessary polynomial \(t(t^6-1)^4P(t)\), where \(P=21t^{10}+20t^7-70t^6-45t^5+105t^4+10t-14\). The roots of \(t(t^6-1)\) fail exact augmented rank tests. The ten conjugate roots of \(P\) give affine six-dimensional families. Modulo 101 at the simple root 52, the jet matrix retains its number-field rank 21. Its seven homogeneous kernel coordinates therefore lift through a unit minor. The necessary quadrics span all 84 cubics after multiplication by linear forms. This rules out every one of the ten families in characteristic zero.
* For a mixed line \(x=uy+va\), parity also imposes its conjugate \(x=-uy-va\). An irreducible conic with multiplicity three in \(h\) must be fixed by parity, as the two conjugate cubes would have degree twelve. An odd quadratic has an \(x\) factor. An irreducible even quadratic has equation \(x^2-Q(y,a)=0\). Both cases consequently require \(h=(x^2-Q)^3 H_2\) with \(H_2\) even in \(x\). For \(Q=U y^2+Vya+Da^2\), exact four-by-four minors and their Gröbner basis force \(U=V=0\) and \(D(D-1)(D^2+D+1)(125D^4+1332834D^3-6001128D^2+250D+666417)=0\). Thus no irreducible conic survives. The full jets for \(x=va\) exclude every remaining nonzero slope, using exact ranks in the relevant number fields.
* The lines \(a=0\) and \(x=0\) do admit order-four denominators. Their global obstruction quadrics span all quintics in 13 variables and all quartics in ten variables, respectively, of ranks 6188 and 715. This excludes both full families.
* The only branch values on the plane are the sextics \(c=x^6+y^6+a^6=0\) and \(\delta=(5xya/7)^2-4c=0\), both smooth. The octic \(h\) is never divisible by \(\delta\), by exact ranks 14 and 15. Over \(c=0\), the sheet \(w=0\) is ramified. Reducing by the monic equation in \(x\) and imposing normal order three in \((X,w,z)\) gives ranks 20 and 21. Higher order there is impossible. The remaining sheets over the generic point of \(c=0\) are unramified.

Consequently a certificate in this denominator family cannot have multiplicity at least four along a curve on \(S\). Isolated singularities, degenerate cubics and centers outside \(S\) are outside this conclusion.

## Replay

Run from the repository root with NumPy, SymPy, the project dependencies and a C++17 compiler.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_transverse_cubic.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_fourfold_centers.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_target_elliptic.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_varying_cubic_obstruction.py
OPENBLAS_NUM_THREADS=2 python research/cyclic-triple-residual/nonic_triple_line_obstruction.py
~~~
