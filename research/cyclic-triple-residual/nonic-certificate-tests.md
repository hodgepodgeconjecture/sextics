# Degree-nine denominator classes and the common-numerator test

Write \(S=\mathbb Q[Z_0,\ldots,Z_5]\), \(R=S/J(F)\), \(w=X_2\), and \(A=X_0^3Y_0^3\) for the pinned cyclic-triple-residual instance. For a denominator of degree \(d\), the ordinary equations are
\[
 N(F)=AD,\qquad B_D(N):=D\,\operatorname{div}N-N(D)=FC,\qquad F\nmid D.
\]
The numerator components have degree \(d+1\). The following results concern the actual protected source. The certificate remains open.

## A global descent for nontrivial \(w\)-characters

Let \(\mu_3\) act by multiplying \(w\) by a cube root of unity and fixing the other five coordinates. No symmetry in those five coordinates is needed. At fixed \(D\), both equations are linear in \(N,C\), so the numerator and quotient can be projected to the matching characters. If \(D\) has \(w\)-weight \(s\), the five tangential components of \(N\) have weight \(s\), and \(N_w\) has weight \(s+1\bmod3\).

* **Weight one descends by one degree.** The denominator and all six components are divisible by \(w\). Cancelling gives a weight-zero denominator of degree \(d-1\).
* **Weight two descends by two degrees.** The denominator and the five tangential components are divisible by \(w^2\). The ordinary equation forces the remaining component to become divisible after a polynomial change of numerator, as follows.

First divide \(D\) by \(F\) in the variable \(X_1\), in which \(F\) is monic of degree six. Replace \(D\) by its remainder, subtracting \(HF\), and replace \(N\) by \(N-(AH/6)E\), where \(E=\sum Z_i\partial_i\). Euler's formula preserves the first equation. In the second the additional terms cancel modulo \(F\), using \(N(F)=AD\) and \(\deg(AH)=d\). The remainder is nonzero and preserves the character. Write it as \(w^r L\) with \(w\nmid L\). Then \(r\ge2\) and the nonzero specialization \(L(0)\) has \(X_1\)-degree less than six. Here and below \(G(0)\) means setting only \(w=0\).

The restriction \(F(0)\) is geometrically irreducible. Its integral model \(7F(0)\) reduces at five to a nonzero scalar times a Fermat sextic in five variables. The five partials there have no common projective zero, so the generic projective hypersurface is smooth by properness of the closed singular locus. Two distinct factors of a hypersurface in projective four-space must meet, and a repeated factor would give singularities. In particular \(F(0)\nmid L(0)\).

The polynomial \(B_D(N)\) is divisible by \(w^{r-1}\). Since \(w\nmid F\), divide the identity \(B_D(N)=FC\) by this power and specialize at \(w=0\). This gives \(F(0)\mid rL(0)N_w(0)\), hence \(F(0)\mid N_w(0)\). Put
\[
 W=\frac{N_w(0)}{6F(0)}\partial_w,\qquad K_W=6F W-W(F)E .
\]
This is a polynomial correction with \(K_W(F)=0\). Also \(\operatorname{div}K_W\equiv-dW(F)\pmod F\) and \(K_W(D)\equiv-dW(F)D\pmod F\). Thus subtracting \(K_W\) preserves both ordinary equations. The corrected \(w\)-component vanishes at \(w=0\) and has only powers divisible by three, so it is divisible by \(w^3\). All other components remain divisible by \(w^2\), because \(F_w\) is divisible by \(w^2\). Cancel \(w^2\), using \(B_{HM}(HP)=H^2 B_M(P)\) and \(w\nmid F\). The new denominator is still coprime to \(F\).

In degree nine this **excludes the whole weight-two sector** by the [unrestricted degree-seven exclusion](unrestricted-septic-and-octic-section.md). The nine first-equation directions in this sector cannot produce a certificate even after arbitrary Jacobian corrections. Weight one in degree nine is equivalent to the weight-zero degree-eight problem, with the converse given by multiplication by \(w\). In degree eight both nontrivial weights are excluded. These statements also cover linear combinations of the other two characters within a fixed \(w\)-weight.

The [descent replay](nonic_descent.py) checks the pinned branch specialization and exercises both polynomial changes on a Fermat solution for which the \(w\)-component initially has a nonzero constant term in \(w\). It verifies the ordinary equations before and after cancellation.

## Exact first-equation dimensions

Use the character order \((m_w\bmod3,(m_{X_0}+2m_{Y_2})\bmod3,\sum m_Y\bmod2)\). A class admits a first-equation lift exactly when it lies in \(\ker(A:R_9\to R_{15})\). Each table entry is its rational dimension. The last column gives the dimension of the linear multiples of the [known octic class](first-octic-direction.md), summed over the two parities.

| \(w\)-weight | Second weight | Even | Odd | Inherited |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 19 | 19 | 3 |
| 0 | 1 | 19 | 17 | 0 |
| 0 | 2 | 20 | 16 | 0 |
| 1 | 0 | 1 | 0 | 1 |
| 1 | 1 | 0 | 0 | 0 |
| 1 | 2 | 0 | 0 | 0 |
| 2 | 0 | 1 | 2 | 0 |
| 2 | 1 | 0 | 3 | 0 |
| 2 | 2 | 0 | 3 | 0 |

The total is 120, with four inherited directions and 116 new ones. Of the latter, 107 have \(w\)-weight zero. The [rank replay](nonic_classes.py) uses a full-rank minor at 101 and the regular-sequence Hilbert series to choose a rational monomial basis of the domain. It computes the target quotient and the inherited ranks over the rationals.

The [moving-representative calculation](nonic-moving-repair.md) identifies the two extra ordinary obstructions in character 010, proves product-relaxed existence for each rational class there, and tests the distinguished class with sparse and dense corrections.

## Corrections in the six weight-zero blocks

Fix a rational lift \(N_0(F)=AD_0\) in character \(h=(0,b,c)\). Write
\[
 D=tD_0+V(F),\qquad N=tN_0+AV ,
\]
where the entries of \(V\) are quartics of the appropriate weights. Remove multiples of the Euler field, which are changes by multiples of \(F\). Any other numerator for the same denominator adds a Koszul field \(K\) satisfying \(K(F)=0\). Both its entries and its divergence belong to \(J(F)\). Indeed mixed second partials cancel in the divergence of each Koszul generator. Consequently \(B_D(N)=0\) in \(R_{18}\) is necessary and independent of that choice.

At \(t=0\) the condition is \([A\,\mathrm{Hess}_F(V,V)]=0\). The [5-adic replay](nonic_curvature.py) computes its primitive equations and tests the [six residue points](nonic-smooth-points.json). Monomials with every exponent at most four give a basis of the Jacobian quotient over \(\mathbb Z_5\), by the Fermat reduction and the Koszul Hilbert series. Rewriting a fifth power using the corresponding gradient of \(7F\) gains at least one factor of five per iteration. Eight iterations determine all coefficients modulo \(5^8\). Row elimination over \(\mathbb Z_5\) divides by at most three powers of five. The displayed points solve the resulting primitive quadrics modulo five and their Jacobian matrices have full row rank there.

| \(h\) | First-equation dimension | Primitive rows / derivative rank | No-zero subspace width | Independent-product rank at 101 | Single numerator / augmented rank at 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 000 | 19 | 26 | 11 | 2360 | 721 / 722 |
| 001 | 19 | 26 | 14 | 2360 | 721 / 722 |
| 010 | 19 | 21 | 12 | 2267 | 679 / 680 |
| 011 | 17 | 21 | 13 | 2265 | 680 / 681 |
| 020 | 20 | 22 | 14 | 2258 | 678 / 679 |
| 021 | 16 | 22 | 13 | 2264 | 681 / 682 |

Apply the same characteristic-zero row operations to the full quadrics in \(t,V\). After scaling the starting lift to be 5-adically integral, taking \(t\ne0\) sufficiently divisible by five makes the added terms integral and zero modulo five. The full-rank derivative minor lifts the specified residue by multivariate Hensel, holding the free coordinates fixed. Rescale to \(t=1\). Existence over \(\mathbb Q_5\) implies existence over \(\overline{\mathbb Q}\) for this rational polynomial system by the Nullstellensatz. This proves that **every rational class in each of the six blocks separately has a representative passing the Jacobian-ring condition**.

For the product relaxation, write the general denominator in a basis \(D_i\), and choose Koszul generators \(K_j\). Allow independent coefficients for \(B_{D_i}(K_j)\) in the ordinary equation, as well as the full \(FS_{12}\) term. All these columns lie in \(J(F)_{18}\). The [ordinary replay](nonic_ordinary.py) uses only \(D_i=V_i(F)\) for its modular lower bounds. In 000 and 001 it already reaches the rational ceiling \(2386-26=2360\), so this relaxation equals the Jacobian condition in these two blocks. Every rational class in either 19-dimensional block therefore has an algebraic representative passing the product relaxation.

The other four blocks have 2290 ambient rows each, leaving at most 23, 25, 32 and 26 quadrics, respectively. To see that the relaxation also represents nonzero classes here, take a rational linear space of lifts of a basis of the first-equation kernel and add a subspace \(W\) of Jacobian denominators of the width in the table. The curvature replay constructs \(W\) by choosing a nonzero restricted quadratic form, keeping a vector on which it is nonzero and continuing inside its radical in characteristic five. On the span of the chosen vectors its first equation forces the first coefficient to vanish, and successive equations force the others to vanish, even over the algebraic closure. Integer lifts of the vectors therefore have no common projective curvature zero on \(\mathbb P(W)\) in characteristic zero, by projective specialization at five using the primitive rows.

In this restricted parameter space of projective dimension \(k+\dim W-1\), the product quadrics have a common locus of dimension at least \(k+\dim W-1\) minus their number, by the projective dimension theorem. It misses \(\mathbb P(W)\). Projection to the first-equation class space thus has finite fibers, since each fiber is projective inside an affine space. This gives families of distinct projective classes of dimensions at least **7, 4, 1 and 2** in 010, 011, 020 and 021, respectively.

## Restoring a single numerator

For fixed \(D\), the allowed nuisance space is the image of \(FS_{12}\) and \(B_D(K_j)\) with the *same* \(D\) in every column. There is a uniform upper bound on its dimension. The degree-five multiples of Koszul pairs have the constant triple relations in the appropriate character, independent by exactness and the absence of fourth relations in this degree. In addition, quartic fields \(W\) of the numerator character give \(K_W=6FW-W(F)E\), with \(B_D(K_W)\in(F)\) as above. The kernel of \(W\mapsto K_W\) is exactly the polynomial multiples of \(E\), since its components are the relatively prime coordinates. Subtract the dimension of these quartic fields modulo Euler and the number of triple relations from the total count of multiples and pairs. This gives precisely the first number in each rank pair in the table as an upper bound for every \(D\) of that character.

At the six smooth residues, evaluate with \(F=\sum_i Z_i^6\), \(D=V(F)\), \(N=AV\) modulo five. In all six cases the coefficient matrix reaches the uniform ceiling and appending \(B_D(N)\) raises its rank by one. The augmented minor stays nonzero on each entire 5-adic residue neighborhood, while the characteristic-zero coefficient rank cannot rise. This excludes a common numerator throughout those neighborhoods, even allowing nonintegral Koszul coefficients. The remaining degree-nine problem concerns other points of the weight-zero sectors and denominators mixing \(w\)-weights.

## An equivalent global test on the surviving invariant sector

Put \(u=w^3\). Write the protected polynomial as \(F=u^2+\beta u+C_0\) over the five other variables, with \(\deg\beta=3,\deg C_0=6\). Every \(w\)-invariant degree-nine denominator has a unique remainder \(D=d+ue\) modulo \(F\), with \(\deg d=9,\deg e=6\). It meets the sextic properly exactly when \((d,e)\ne(0,0)\).

There is an exact test using just two five-component polynomial fields \(a,b\) of degrees 10 and 7. All differentiations in the following identities use the five base variables. Put \(g=b(\beta)\) and \(H=e\operatorname{div}b-b(e)\). Then a certificate with denominator \(d+ue\) exists if and only if
\[
\begin{aligned}
a(C_0)-C_0g &= A d,\\
a(\beta)+b(C_0)-\beta g &= A e,\\
d(\operatorname{div}a-g)-a(d)&=C_0H,\\
d\operatorname{div}b+e(\operatorname{div}a-g)-a(e)-b(d)&=\beta H .
\end{aligned}
\]
These are four identities in five variables with the same fields throughout. For fixed \(d,e\) they are linear in \(a,b\).

To derive them, allow \(P(F)=AD+FG\) and impose \(B_D(P)-DG=0\bmod F\). Subtracting \(GE/6\) from \(P\) recovers both normalized equations exactly modulo \(F\), since \(B_D(GE/6)=DG\). The conditions are invariant under subtracting any multiple of \(E\) from \(P\), under subtracting a multiple of \(F\) independently from each component, and under replacing \(D\) by its remainder modulo \(F\). Indeed \(P\mapsto P-FV\) changes \(G\) by \(-V(F)\) and \(B_D(P)\) by \(-D V(F)\) modulo \(F\). Replacing \(D\) by \(D-FL\) changes \(G\) by \(AL\) and \(B_D(P)\) by \(L P(F)\equiv LAD\bmod F\).

Since \(P_w\) is divisible by \(w\), subtract \((P_w/w)E\) to set this component to zero. Reduce the other five components modulo the monic quadratic in \(u\), giving \(P=a+ub\). The coefficient of \(u^2\) in \(P(F)-AD\) is \(g\), so the first two identities are exactly \(P(F)-AD=Fg\). The coefficient of \(u^2\) in \(B_D(P)-Dg\) is \(H\), so the last two say \(B_D(P)-Dg=FH\). Conversely the normalized numerator with base components \(a+ub\) and zero \(w\)-component, followed by subtraction of \(gE/6\), directly supplies the certificate.

The [global replay](nonic_global_test.py) passes a genuine degree-nine Fermat join with a nonzero original \(w\)-component. On the protected polynomial it tests a [25-term denominator](nonic_sparse_corrections.py) outside the Jacobian ideal in character 010. The code supplies its exact 13-term first-equation numerator and checks the reduced residual against the original polynomial. With **all 1097 numerator coefficients** allowed in the equivalent global system, the coefficient matrix has rank 1097 at 101, rising to **1098** upon appending the right-hand side. This excludes every common numerator for that representative over \(\mathbb C\). It also gives a nonzero augmented minor on the first-equation-admissible denominator space for 010. Any certificate in this space must lie in the proper closed locus where all such minors vanish. Further Jacobian corrections change the representative and can move it into that locus.

For this same class, the [sparse correction replay](nonic_sparse_corrections.py) allows the denominator to move. Among the 59 Euler-reduced monomial quartic fields in its character, choose any three, with arbitrary coefficients, together with the original first-equation lift. At 101 the degree-18 target Jacobian rank equals its rational ceiling. On each resulting projective 3-plane, reduce the ten coefficients of the curvature quadrics modulo that Jacobian ideal. In 31,836 of the 32,509 choices the quadrics span every quadric, in 672 more their variable multiples span every cubic, and in the last case their degree-four multiples span every quartic. Projective specialization excludes every one of these coordinate 3-planes over \(\mathbb C\), including all their subspaces. **Any repair of this representative needs at least four of the 59 monomial fields.** Five specified fields also give an empty projective 5-plane. The arbitrary-support Jacobian condition on this class does have solutions by the 5-adic argument above.

## Eliminating the first equation for a moving denominator

The first two double-cover identities determine \(d,e\) uniquely from \(a,b\). Their only compatibility condition is divisibility of both left sides by \(A=X_0^3Y_0^3\). This is linear: discard every coefficient whose monomial is divisible by \(A\) and require all remaining coefficients to vanish. The [joint chart](nonic_joint_chart.py) performs sparse rational elimination, retaining the pivot rows for back substitution. It recovers \(d,e\) by exact polynomial division and evaluates both remaining quadratic residuals with the same \(a,b\). A point is a certificate precisely when those residuals vanish and \((d,e)\ne(0,0)\).

| Character | Field coefficients before elimination | Free parameters after elimination | Denominator parameters | Free numerator parameters for fixed denominator | Coefficients of the two residuals |
| --- | ---: | ---: | ---: | ---: | ---: |
| 000 | 1138 | 324 | 87 | 237 | 1902 |
| 001 | 1135 | 325 | 88 | 237 | 1902 |
| 010 | 1097 | 309 | 78 | 231 | 1842 |
| 011 | 1094 | 309 | 77 | 232 | 1842 |
| 020 | 1098 | 308 | 78 | 230 | 1842 |
| 021 | 1093 | 310 | 77 | 233 | 1842 |

The fixed-denominator dimension is the nullity when both full left sides are set to zero. The difference of the two nullities gives the dimension of the denominator image. The entries in the last column count coefficient equations, including possible dependencies. For example, a global search in 010 can work over 78 denominator parameters and eliminate 231 linear numerator unknowns. After this elimination the explicit failed representative has coefficient and augmented ranks 231 and 232, by rank additivity and consistency of its first equation. For a fixed nonzero class in 010, only its 59 Jacobian changes of representative remain as denominator variables.

For direct rational evaluation, call `chart(character, c, beta)` to get the columns, pivot rows and ordered free positions. Feed the latter two and a rational parameter vector to `evaluate` to recover the denominator pair, the two fields and the two residuals. The replay tests these operations on all six charts. The zero-denominator subspace satisfies the homogeneous residual equations automatically and must be removed in a projective search.

## First-order deformations of Fermat joins

Start with the Fermat sextic \(F_0\) and one of the twelve coordinate triples \(I\) containing exactly one of \(X_0,Y_0\). Multiply its denominator \(\sum_{i\in I}Z_i^6\) and its numerator \(A\sum_{i\in I}Z_i\partial_i/6\) by a monomial cubic. This gives 672 exact degree-nine seeds. On the deformation \(F_0+tM\), with \(M\) the sum of the six mixed monomials of \(F\), **none has a first-order ordinary lift over \(\mathbb Q\)**. None of the 672 reductions lifts to the pinned system modulo 25 either.

The [deformation replay](nonic_fermat_lifts.py) allows arbitrary first-order changes of \(D,N,C\). At each seed the initial quotient \(C\) is zero. The linearized equations have left sides \(\delta N(F_0)-A\delta D\) and \(B_D(\delta N)+B_{\delta D}(N)-F_0\delta C\). The only inhomogeneous term is \(-N(M)\) in the first equation. The six mixed monomials give distinct diagonal exponent classes modulo six. The replay lists all homogeneous correction monomials in each matching class and finds an inconsistent block for every seed, both rationally and at five. The deformation coefficient \(5/7\) has valuation one at five, so the nonzero residue scalar in the pinned first-order problem leaves consistency unchanged. This deals with those specific specializations and first-order lifts.

## Replay

Run from the repository root with Python, NumPy, SymPy, PyYAML and a C++17 compiler.

~~~sh
python research/cyclic-triple-residual/nonic_classes.py
python research/cyclic-triple-residual/nonic_descent.py
python research/cyclic-triple-residual/nonic_curvature.py
python research/cyclic-triple-residual/nonic_ordinary.py
python research/cyclic-triple-residual/nonic_sparse_corrections.py
python research/cyclic-triple-residual/nonic_global_test.py
python research/cyclic-triple-residual/nonic_joint_chart.py
python research/cyclic-triple-residual/nonic_fermat_lifts.py
~~~
