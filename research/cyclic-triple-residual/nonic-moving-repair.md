# Moving the representative of the explicit degree-nine class

Fix the 25-term denominator \(D_*\) and the 13-term numerator \(N_*\) in [character 010](nonic_sparse_corrections.py). They satisfy \(N_*(F)=A D_*\) for the pinned sextic. The whole projective family considered here is
\[
D=tD_*+V(7F),\qquad N=tN_*+7AV+K,\qquad K(F)=0.
\]
The 59 coefficients of the Euler-reduced quartic field \(V\) are free. The affine chart \(t=1\) is the specified class. The remaining certificate identity is \(B_D(N)=FC\), with \(B_D(N)=D\operatorname{div}N-N(D)\).

## Four and five changes of representative

On every coordinate support of four or five of the 59 fields, the necessary Jacobian equations have empty projective zero set, including the points at \(t=0\). The coefficients of the chosen fields can belong to any characteristic-zero extension. Consequently a repair of this class needs **at least six** of the specified monomial fields.

| Fields | Supports | Full space of quadrics | First full in degree 3 | First full in degree 4 | First full in degree 5 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 455,126 | 430,835 | 24,226 | 65 | 0 |
| 5 | 5,006,386 | 4,403,748 | 600,545 | 2,088 | 5 |

The [support replay](nonic_repair_supports.py) reconstructs the 21 obstruction quadrics at 101. The target Jacobian rank at this prime is its rational complete-intersection rank. For each support the [elimination](nonic_repair_supports.cpp) multiplies the restricted quadrics by all monomials of the indicated degree difference. Full row-space dimension in the monomial space proves geometric emptiness in that degree. A unit minor gives the same spanning assertion over the rationals.

## The two extra ordinary obstructions

The product relaxation allows independent coefficients for \(B_{D_i}(K_j)\), with \(D_i\) denominator directions and \(K_j\) numerator Koszul generators. Let \(U\) be their span together with the allowed \(F\)-multiples, initially using only the 59 Jacobian denominator directions. Previously its rank at 101 was 2267, two below the characteristic-zero dimension 2269 of \(J(7F)_{18,\gamma}\), where \(\gamma=(0,2,1)\).

Both missing directions have an intrinsic description. Set \(Z=\{X_0=Y_2=0\}\), \(f=(7F)|_Z\), and \(T=\mathbb Q[X_1,X_2,Y_0,Y_1]/J(f)\). Use \(G_i=\partial_i(7F)\). There is a surjection
\[
J(7F)_{18,\gamma}\longrightarrow T_{13,(0,0,1)},\qquad
\sum_i G_i P_i\longmapsto [P_{X_0}|_Z].
\]
The two normal partials restrict to zero, and the four tangential partials restrict to the derivatives of \(f\). Koszul generation of relations among the six partials therefore makes the map well defined. Multiplying \(G_{X_0}\) by a lift of a surface polynomial proves surjectivity. The restriction is smooth by its Fermat reduction at five. The regular-sequence character series gives dimension two in the indicated degree. A basis integral at five reduces to \(X_1^3X_2^3Y_0^3Y_1^4\) and \(X_1^3X_2^3Y_0^4Y_1^3\).

Every denominator of character 010 vanishes on \(Z\). Its first partials other than \(\partial_{X_0}D\) also vanish there. Indeed, under the second cubic character the only normal linear term it can have is a multiple of \(X_0\). For a monomial Koszul field \(M(G_j\partial_i-G_i\partial_j)\), the \(G_j\) coefficient of \(B_D\) is \(D\,\partial_iM-M\,\partial_iD\); the \(G_i\) coefficient is its counterpart with the opposite sign. The \(G_{X_0}\) coefficient restricts to zero. Euler's identity gives the same vanishing for the allowed \(F\)-multiples. Thus \(U\) lies in the kernel of the surface map. Its previously attained rank 2267 proves **equality over \(\mathbb Q\)**. Adding any other denominator of this character leaves this span equal to the kernel. The full relaxed quotient has exactly **23** polynomial conditions before any dependencies upon restricting parameters.

### Exact lifts and the common-numerator check

The [5-adic replay](nonic_repair_padic.py) computes the 21 Jacobian coordinates and the two surface coordinates together. In the usual reduction of a fifth power by \(G_i\), retain the \(G_{X_0}\) term as its multiplier restricted to \(Z\) and reduced in \(T\). The other five gradient terms vanish in the quotient. Each substitution of a mixed monomial gains a factor of five, so eight iterations give the quotient table modulo \(5^8\). The replay multiplies the result against all the integral nuisance columns of the fixed family, including those for \(D_*\). Primitive row elimination on the resulting quadratic forms loses three base-five digits.

Two specified vectors solve the 23 primitive equations modulo five. At \(t=1\) there are 49 nonzero correction coordinates; the derivative in the 59 correction variables has rank 23. Holding 36 free coordinates fixed and lifting a nonsingular minor gives a smooth **36-dimensional** local family of corrected representatives satisfying the full product relaxation. At \(t=0\) another vector has derivative rank 23 for the primitive homogeneous equations. For any rational first-equation lift in this 19-dimensional character block, scale the lift to make it integral at five. Taking \(t\ne0\) sufficiently divisible by five preserves the integral equations, residue and unit derivative minor after applying the homogeneous row operations. Hensel lifting and rescaling produce a representative of that class over \(\mathbb Q_5\). A rational polynomial system soluble over this field has a solution over \(\overline{\mathbb Q}\). Thus **every rational class in 010 passes the full product relaxation**.

At each displayed residue, now hold \(D\) fixed and allow just the columns \(F S_{12}\) and \(B_D(K_j)\). Their rank is 679, the [uniform characteristic-zero ceiling](nonic-certificate-tests.md#restoring-a-single-numerator). Appending the required \(B_D(tN_*+7AV)\) raises it to 680 at five. The unit augmented minor excludes a common numerator on both residue neighborhoods, including the new affine family through the 49-field point. This exclusion permits nonintegral Koszul coefficients. It leaves other points of the relaxed locus available for the genuine equations.

## Denominators independent of \(X_2\)

In the [double-cover equations](nonic-certificate-tests.md#an-equivalent-global-test-on-the-surviving-invariant-sector), put \(u=X_2^3\), \(F=u^2+\beta u+C_0\) and write the denominator remainder as \(d+ue\). Imposing \(e=0\) on the full 60 projective parameters leaves a 28-dimensional vector space, with a nonempty \(t=1\) chart of affine dimension **27**. These ranks are rational. They allow dense changes of representative.

In this chart the last of the four ordinary identities becomes
\[
H_d(b):=d\,\operatorname{div}b-b(d)=0,
\]
where \(b\) is a degree-seven field in the five base variables. Moreover \(b\ne0\) for every certificate in the affine family. If it vanished, the first two identities would require \(a(C_0)=Ad,\ a(\beta)=0\). Allow all 827 coefficients of \(a\) and all 27 changes of \(d\). Over the rationals the resulting matrix has rank 770, rising to 771 upon adjoining the right side for the selected class. The [base-family replay](nonic_base_denominators.py) constructs the entire affine space and verifies these ranks.

The field map \(H_d\) has 270 columns and 645 rows. Its coefficients are linear in \(d\). At the explicit base representative \(d_0\) its rank is 270. For each of the 27 basis directions \(d_j\), the rank of the concatenated matrix \([H_{d_0},H_{d_j}]\) at 101 equals 270 plus the **exact rational rank** of \(H_{d_j}\). Its two rational images therefore intersect trivially. Every finite member \(d_0+s d_j\) has injective field map, eliminating all 27 whole pencils over \(\mathbb C\).

There is also a projective four-plane on which \(H_d\) is injective at every geometric point. The replay multiplies its 645 linear rows by all quadratic monomials in five parameters. The resulting rows span all \(270\binom{7}{3}=9450\) cubic field-coordinate vectors at 101. For any point of that plane some cubic coordinate is nonzero, so a common kernel vector must vanish. This gives a separate test using the common-numerator equation.

Confining the numerator further is unnecessary for a global dimension bound. Inside the projectivized 28-dimensional base family the replay specifies a projective 13-plane. The restrictions of the 21 necessary Jacobian quadrics, multiplied by cubic monomials, span all \(\binom{18}{5}=8568\) quintics on this plane at 101. The same rank holds over \(\mathbb Q\). Its disjointness from the closed obstruction locus bounds the dimension of that locus inside \(\mathbb P^{27}\) by **13**. Inside the full \(\mathbb P^{59}\) the same plane bounds the dimension by **45**. These are upper bounds on the loci of possible denominators; neither establishes existence.

### Testing every base denominator against the same numerator field

The allowable \(b\)-fields after the first two identities form a **single affine space of dimension 174**, independent of which of the 27 denominator parameters is chosen. The matrix of \(a\mapsto(a(C_0),a(\beta))\) already has rank 770 without any denominator changes. Adjoining the 27 homogeneous changes keeps that rank at 770, so each such change admits a lift with \(b=0\). For fixed \(d\) there are 231 first-equation numerator freedoms, of which \(827-770=57\) have \(b=0\). Their images in the \(b\)-space therefore have dimension 174. The [field replay](nonic_base_fields.py) constructs this exact space by reducing the ordinary Koszul fields in the double cover.

In the ordered base variables \(X=X_0,\ x=X_1,\ y=Y_0,\ a=Y_1,\ b'=Y_2\), its reduced affine representative has three terms:
\[
1470X^2xy^3b'\,\partial_a
-\left(12348Xy^3a^2b'+\tfrac{111307}{3}X^3y^3a\right)\partial_{b'}.
\]
For this fixed field, \(d\mapsto H_d(b)\) has rank 28 on all 28 homogeneous denominator coordinates. In a recorded projective 22-plane of fields through this representative, all \(28\cdot23=644\) bilinear coefficient columns are independent at 101, so every nonzero field on that plane fails for every nonzero base denominator, over \(\mathbb C\).

Exact first-equation elimination also excludes every field with a single nonzero component. Among choices of two components only \((X_0,X_1)\), \((X_1,Y_1)\), and \((Y_1,Y_2)\) are initially possible. Their affine field spaces have dimensions 30, 27 and 31. The common-field equation eliminates all three, as detailed below.

### Removing every two-component numerator

For each surviving support, write the denominator and field as affine linear functions of two independent lists of scalars. The 645 coefficient equations of \(H_d(b)=0\) are then bilinear. Eliminate their quadratic monomials by rational row operations. Every remaining affine linear equation holds on the whole solution set. Parametrize these linear equations, substitute into the original polynomials and repeat. A row equal to the nonzero constant one proves emptiness over every characteristic-zero extension. The [exact elimination](nonic_field_elimination.py) records the equation subsets that suffice.

| Allowed nonzero components of \(b\) | Field parameters after the first two identities | Outcome with all 27 denominator parameters |
| --- | ---: | --- |
| \(X_0,X_1\) | 30 | Rational contradiction |
| \(X_1,Y_1\) | 27 | Rational contradiction |
| \(Y_1,Y_2\) | 31 | Rational contradiction |
| \(X_0,X_1,Y_0\) | 73 | Rational contradiction |
| \(X_1,Y_0,Y_2\) | — | First two identities already inconsistent |

Thus any certificate in this affine denominator family needs at least three nonzero components of \(b\). Of the ten choices with three components, two are excluded here. This calculation imposes the same field across all coefficients of the ordinary equation.

### A test directly on the five partial derivatives of the denominator

Let \(E=\sum x_i\partial_i\) be the Euler field on the five base variables. A degree-seven field solving \(H_d(b)=0\) gives a degree-seven gradient syzygy, meaning a polynomial vector field \(s\) with \(s(d)=0\). The following maps are inverse:
\[
s=b-\tfrac19(\operatorname{div} b)E,\qquad
b=s-\tfrac12(\operatorname{div}s)E.
\]
Indeed \(E(d)=9d\) and \(\operatorname{div}(hE)=11h\) for homogeneous \(h\) of degree six. Thus a gradient syzygy supplies a candidate for the common-field equation, and that candidate can be checked against the known affine field space and the remaining identity. This reformulation retains the full degree-seven field space.

A lower-degree syzygy can generate degree-seven ones by multiplication. The [low-degree replay](nonic_gradient_syzygies.py) tests all linear and quadratic fields against all 27 denominator parameters. Since each denominator has a fixed character, each character component of a syzygy is again a syzygy. Within each such block, split projective field space by the first nonzero coefficient and normalize it to one. The resulting bilinear systems admit the same rational elimination as above. The prime 101 only chooses which equations to try. Each reported exclusion ends in the exact rational row \(1=0\).

* All 25 linear-field charts are empty. This also excludes constant syzygies by multiplication by a variable.
* Of the 75 quadratic-field charts, 70 are empty. The five unresolved charts all have character 001. In their common order the first five coefficients multiply \(X_0Y_1\partial_{X_0}, X_0Y_0\partial_{X_0}, X_1Y_1\partial_{X_1}, X_1Y_0\partial_{X_1}, X_0Y_2\partial_{X_1}\). At least one must occur in a quadratic syzygy. Later coefficients remain free on each chart.

### A quintic multiple of one quadratic syzygy cannot supply the numerator

Suppose \(s=hq\), where \(q(d)=0\), \(q\) has degree two and \(h\) has degree five. The preceding calculation forces \(q\) into character 001. Since \(s\) has a fixed character and the polynomial ring is a domain, \(h\) also has a fixed character. This leaves 16 coefficients of \(q\) and 19 of \(h\).

Project \(2hq-E\operatorname{div}(hq)\) to the quotient by the 174 homogeneous allowed field directions. It must equal twice the affine origin there. Allow independent coefficients for all products except those using the multiplier monomial \(X_0^2X_1Y_0Y_2\). Their exact rank is 86, rising to 87 upon appending the required origin. Its coefficient in \(h\) must therefore be nonzero. Normalize it to one and absorb its scalar in \(q\). The [factor replay](nonic_factored_fields.py) eliminates the resulting 34 variables over the rationals and reaches \(1=0\). This contradiction uses only the affine field requirement, so it applies simultaneously to every denominator in the family. A sum built from several independent quadratic syzygies is a separate possibility.

### Common monomial factors of the degree-seven syzygy

For each possible monomial factor \(m\), impose divisibility on all five components of \(9s=9b-E\operatorname{div}b\) in the full affine field space. This is exact linear algebra. If the resulting space is nonempty, impose \((s/m)(d)=0\) with all 27 denominator parameters free.

| Degree of \(m\) | Fail divisibility in the affine field space | Fail the joint equation | Factors still open |
| ---: | ---: | ---: | --- |
| 4 | 68 | 2 | None |
| 3 | 32 | 2 | \(X_0Y_0^2\) |
| 2 | 12 | 1 | \(Y_0^2,\ X_0Y_0\) |
| 1 | 3 | 0 | \(Y_0,\ X_0\) |

In particular the only open cubic **monomial factor** yields an explicit smaller system. Write \(s=X_0Y_0^2q_4\). The quartic field \(q_4\) has 23 affine parameters after source compatibility. With the 27 denominator parameters, rational linear consequences of \(q_4(d)=0\) remove three variables in the first pass and one in the second. The replay leaves 283 coefficient equations in 46 variables. The [joint ordinary test](nonic-integral-support.md) subsequently excluded the entire case and both quadratic monomial factors. A degree-seven syzygy can also have no common monomial factor.

## Replay

Run from the repository root with NumPy, SymPy, PyYAML and a C++17 compiler. The first command also supplies the modular lower bound used in identifying the surface map's kernel.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_ordinary.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_repair_supports.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_repair_padic.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_base_denominators.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_base_fields.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_field_elimination.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_gradient_syzygies.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_factored_fields.py
~~~
