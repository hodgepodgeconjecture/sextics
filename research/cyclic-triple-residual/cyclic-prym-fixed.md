# One relation at the protected member suffices

**Theorem for review.** Work on the single complex fourfold $X$ in the [protected record](../../data/cyclic-triple-residual/instance.rec), with $k=5/7$ throughout. In record order put $Z=(u,v,T,x,y,w)$. Let $V^+,V^-$ in $H^4(X)$ be the two characters of order three under scaling $T$, trivial under both
$$
 (u,w)\longmapsto(\omega u,\omega^2 w),\qquad
 (x,y,w)\longmapsto(-x,-y,-w).
$$
Here $\omega$ is a primitive cube root of unity and we take the pullback eigenvalues $\omega,\omega^2$, respectively, under $T\mapsto\omega T$. Write $V=V^+\oplus V^-$. Its $(3,1)$ dimensions are $41,26$. The kernel
$$
 \ker\left(F^3 V_{\rm dR}\longrightarrow
             H^4_{\rm dR}(\mathbb C(X)/\mathbb C)\right)
$$
is either zero or **all 67 dimensions**. The second alternative is equivalent to existence of a protected certificate. It is enough to give one nonzero linear combination of the 67 double-pole labels below whose class vanishes at the generic point of this fixed $X$. Arbitrary rational poles and finite extensions of the function field are allowed.

This strengthens the [one-parameter test](cyclic-prym-line.md) for the top Hodge pieces. For instance the simple right side $\ell(9n-p)/(p-b)$ in that test now suffices **at $5/7$ itself**. There is no proof here that the kernel is nonzero, nor a claim of irreducibility of the fixed Hodge structure. A class of type $(2,2)$ alone is outside the test.

The method was prompted by the [four-plus-two discussion](https://github.com/hodge-computer/sextics/discussions/120#discussioncomment-20010230) by `benediamond`, including the [Frobenius calculation](https://github.com/hodge-computer/sextics/discussions/120#discussioncomment-19872207) by `DiamondJM` and [geometric work](https://github.com/hodge-computer/sextics/discussions/120#discussioncomment-19835416) by `Robertboy18`. Here we take **all conjugate supports together**. This permits a split-prime argument using only factor degrees modulo the prime, with no need to control what happens to the degrees under arbitrary powers. A rectangular calculation at an inert prime links the two characters. This note and the replays were prepared with OpenAI Codex assistance.

## Labels and consequences

The 67 labels are $Z^m$ with
$$
 |m|=6,\quad 0\le m_i\le4,\quad m_u+2m_w=0\bmod3,\quad
 m_x+m_y+m_w=1\bmod2,\quad m_T=0\ \text{or}\ 1\bmod3 .
$$
Take residues with denominator $F^2$ and the usual projective volume. The determinant character of the volume supplies the extra one on $T$ and on parity. There is no $(4,0)$ in $V$ by parity, and the labels are a basis of $F^3 V$ by the [Griffiths description](../../docs/01-certificates.md) and the degree-six Jacobian calculation below. Indeed the nonbox monomials in either character are pivots of the corresponding linear multiples of the gradient. In particular the given $A=u^3x^3$ is one of these nonzero classes.

For a smooth variety, vanishing at the generic point means vanishing on a dense open, by taking the direct limit of the algebraic de Rham complexes on affine opens. On a function field a top form vanishes in cohomology exactly when it has a rational primitive. Finite pullback and normalized trace preserve this criterion since derivations extend uniquely and commute with trace. For the precise link between this test and the homogeneous [contract](../../formal/README.md) see the [generic residue argument](cyclic-quartic-pairs.md#why-field-exactness-is-the-required-test) and [degree extraction and reconstruction](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate). These involve only the original fixed polynomial once exactness for $A$ is known.

Thus every nonzero combination in the [five graph formulas](cyclic-prym-graphs.md) at the fixed member is an equivalent test. This closes the fixed-member gap mentioned in that note. Further, for the [product with an elliptic curve](cyclic-prym-fano.md) use the component through the seed directly at $5/7$. On that fixed product, (1), (6) and the existence of a pairing (7) are also equivalent tests. In fact the trace there gives $A_{\rm tr}\gamma$ nonzero and primitive, writing $A_{\rm tr}=p_*e^*$ for the correspondence. Consequently its projected transpose image $B_0 A_{\rm tr}\gamma$ is nonzero by pairing with $\overline\gamma$, and is in $F^3 V^-$. Field exactness on the product transfers to this class. Conversely a protected certificate makes $\gamma$ field exact by the theorem and so gives (1). The argument for (7) works with the same transpose, now using just the nonzero $F^3$ image. There is no use of Schur's lemma at the fixed member. The further restrictions on fiber genera in the generic calculation use variation and are not asserted at the single member.

## A kernel defined over the rationals

Suppose a nonzero complex class $\beta\in F^3V$ vanishes on a dense open. Then it lies in a sum of images of maps
$$
               f_*\colon H^2(Y)(-1)\longrightarrow H^4(X)
$$
on complex cohomology for smooth projective threefolds $Y$ mapping to $X$. Resolve the complement to simple normal crossings and use the normal crossings weight sequence in degree four. The kernel on the compactification is the sum of the first Gysin images from the components, by degeneration at the second page. Push back by the birational morphism. See [Deligne, Théorie de Hodge II, Sections 3.2.4–5 and 3.2.17](https://www.numdam.org/item/PMIHES_1971__40__5_0/) and the same [boundary argument](cyclic-prym-total.md#proof-of-the-two-identities-in-1).

We may take the maps over number fields. Spread the finitely many smooth projective threefolds and maps over a smooth connected base over $\overline{\mathbb Q}$, shrinking to the smooth projective locus. This can be done starting with a finitely generated field of definition in $\mathbb C$ over $\overline{\mathbb Q}$. On the connected complex base the images in the **constant** $H^4(X)$ are locally constant by compatibility of pullback and its Poincaré dual with transport. Take an algebraic point of this base. In particular the original complex coefficients of $\beta$ need no arithmetic hypothesis.

Add all translates by the order-18 diagonal group and all Galois conjugates of the maps. Equivalently take the models over a common number field containing the group elements and regard the disjoint union of translated sources as a smooth projective scheme over $\mathbb Q$ by composition. Its geometric components include all conjugates, with repetitions harmless. Denote the resulting morphism by $f\colon Y\to X$. Consider
$$
           K=\ker\left(V\xrightarrow{f^*}H^4(Y)\right),\qquad Q=V/K .       \tag{1}
$$
The sum $V$ and these maps have rational realizations. The projection to $V$ uses just the averages for the two trivial characters and one minus the average for $T$. In particular this projection is Galois stable and self-adjoint. The kernel is stable under the whole group. Its annihilator in $V$ under cup product is exactly the projection to $V$ of the sum of Gysin images, by duality. This annihilator contains $\beta$, and every element of it vanishes off a proper closed subset, using the finite union of the images and their translates.

Write $h_-(D),h_+(D)$ for the dimensions of $\operatorname{gr}^1_F$ in characters $-,+$ for $D=V,K,Q$. For $V$ these are $41,26$ by duality. The paired spaces $H^{3,1}(V^\pm)$ and $H^{1,3}(V^\mp)$ are in perfect duality, and $K$ is a Hodge substructure. It will be enough to show
$$
                   (h_-(K),h_+(K))\in\{(0,0),(41,26)\}.                \tag{2}
$$
Indeed the second pair would force the $(3,1)$ part of the annihilator to vanish. The first pair puts all of $F^3 V$ in the annihilator.

## From first slopes to (2)

The good primes we use are $37,67,11$. Write $p$ for the prime only in this argument. Work locally over $\mathbb Q_p$ at the split primes and over the unramified quadratic extension at 11, so all the diagonal group elements are defined. We use the following standard comparison results.

* The étale cohomology of the smooth proper $X$ with good reduction is crystalline, with Frobenius given by crystalline cohomology of the reduction. See [Beilinson, On the crystalline period map, Sections 3.2–3.4](https://arxiv.org/abs/1111.3316), in particular Section 3.3(iii).
* The filtered de Rham comparison for both smooth proper varieties, functorial for $f^*$, needs no good reduction of $Y$. See [Beilinson, p-adic periods and derived de Rham cohomology, Section 3.6](https://arxiv.org/abs/1102.1294).
* Crystalline representations are closed under subquotients. Their filtered modules are weakly admissible, and the comparison functors are exact, with strict filtrations. See [Brinon–Conrad, CMI Summer School Notes on p-adic Hodge Theory](https://math.stanford.edu/~conrad/papers/notes.pdf), Theorem 5.2.1, Proposition 6.3.3, Propositions 9.1.6 and 9.1.9 and Theorem 9.3.4.

Apply these statements to (1) on étale cohomology with $\mathbb Q_p$ coefficients. The crystalline subobject and quotient are available even if the map to $Y$ is only a map of de Rham representations. Their Hodge numbers are exactly the ones above. Indeed the de Rham kernel is obtained by base change from the same algebraic map, and the character projections can be made over $\mathbb Q(\omega)$. Use the same generator and eigenvalue convention at all primes. Inverting the chosen primitive cube root in both the generator and the eigenvalue leaves the projections unchanged.

Normalize slopes so $\varphi=p$ has slope one. For any of the three filtered modules $D$ we have $F^1D=D$. On the slope-one subspace $U$ the Newton number $t_N(U)$ is $\dim U$. Weak admissibility applied to the $\varphi$-stable subspace $U$ says $t_H(U)\le t_N(U)$ for the induced filtration. Thus
$$
                     U\cap F^2D=0,\qquad U\hookrightarrow\operatorname{gr}^1_F D .
                                                                         \tag{3}
$$
The injection respects the characters. Slopes can be read from the eigenvalue valuations of linear Frobenius over $\mathbb Q_p$, or half those of its square over the unramified quadratic field. Their multiplicities add over the exact sequence.

Here are the finite data justified below. On a free integral lattice in $V$, $\varphi/p$ is integral. Modulo $p$ it factors through the quotient $\operatorname{gr}^1_F$ and induces on it a matrix $H$. The characteristic polynomial on the full lattice modulo $p$ thus adds only zero roots. At 11 first compute over $\mathbb F_{11}$ on the direct sum, with the two character spaces given by their monomial labels, then extend scalars.

| Prime | Character input on $\operatorname{gr}^1_F$ | Finite calculation |
|---:|---|---|
| 37 | $-$ | $H$ invertible, squarefree characteristic polynomial with factor degrees $3,7,8,23$ |
| 67 | $-$ | $H$ invertible, squarefree characteristic polynomial with factor degrees $2,39$ |
| 11 | both | $H$ exchanges the pieces, $H^2$ on the 26-dimensional space has determinant 6 and trace 1 |

At a split prime this gives 41 slopes one in $V^-$, since the nonzero roots of the reduced characteristic polynomial count exactly the unit eigenvalues of $\varphi/p$ with multiplicity. Apply (3) to $K,Q$ and add. Both inequalities must be equalities in this character, so the number of slopes one in $K^-$ is $h_-(K)$. It is a subset sum of the stated factor degrees. Indeed the monic characteristic polynomials on the two subquotients multiply to the original one, and each has integral coefficients because all roots are integral. After reduction remove the powers of the variable from both factors. This argument uses no compatibility of a chosen integral basis of the support with its filtration. Intersecting the two subset-sum lists leaves just $0,41$.

At 11 semilinear Frobenius exchanges the two characters. The action of each group element over the unramified quadratic extension commutes with semilinear Frobenius, which conjugates its eigenvalues. In our monomial coordinates the matrix entries before scalar extension are in $\mathbb F_{11}$, so the two-step product is the ordinary matrix product. For rectangular blocks $A,B$ the characteristic polynomials of $AB,BA$ differ by a power of the variable. Thus $H^2$ has exactly 52 nonzero roots, with multiplicity. This gives 52 slopes one in $V$. For either $D=K,Q$ the two parts of its slope-one space have equal dimensions, since Frobenius exchanges them bijectively. By (3) its dimension is at most
$$
                         2\min(h_-(D),h_+(D)).
$$
One of $K,Q$ has $h_-=0$ by the split calculation. The other must account for all 52 slopes and hence for all 26 dimensions in the smaller piece. This proves (2).

## Good reduction and the first graded piece

Use the integral equation $P=7F=7T^6+LT^3+M$, where $L$ now includes the integral coefficient 5. At our primes $P_T=3T^2(14T^3+L)$. A singular point would therefore give a common projective gradient zero in the five other coordinates for $M$ or $28M-L^2$. The point with all five coordinates zero is off $X$. In the second case substitute $14T^3=-L$ into the other derivatives.

For each five-variable polynomial $B$ in this test use the $12650$ degree-21 monomials in lexicographically increasing exponent order in $(u,v,x,y,w)$. For each $Z^a$ take the last index $i$ with $a_i\ge5$ and use as row the coefficients of $Z^{a-5e_i}B_i$ in the same ordered basis. Such an index always exists. The determinants are

| $B$ | 11 | 37 | 67 |
|---|---:|---:|---:|
| $M$ | 5 | 9 | 62 |
| $28M-L^2$ | 2 | 6 | 26 |

Thus every degree-21 form lies in each gradient ideal, which rules out projective zeros over the algebraic closure. We have smooth proper lifts over the indicated unramified rings.

Here and below a character computation may be made after unramified scalar extension. The Euler sequence and its exterior powers on $\mathbb P=\mathbb P^5$ give $H^j(\mathbb P,\Omega^i(-s))=0$ for $s>0,\ j<5$. Restriction to $X$ and induction in the exterior conormal sequence
$$
    0\to\Omega_X^{i-1}(-6-s)\to \Omega^i_{\mathbb P}(-s)|_X
                              \to\Omega_X^i(-s)\to0
$$
give $H^j(X,\Omega_X^i(-s))=0$ for $s>0,\ i+j<4$. For $s=0$ below total degree four this gives the ambient cohomology, trivial under the group. Duality gives the same character vanishing above total degree four. These arguments apply over the residue field as well as in characteristic zero. Thus in $V$ the Hodge spectral sequence is concentrated in total degree four. The integral de Rham group in this degree is free and commutes with reduction, by the multiplication-by-$p$ sequence and the vanishings in degrees three and five, using finite generation and Nakayama. The same argument applies to the graded pieces. Also $H^4(\mathcal O_X)$ is excluded by parity, so $F^1$ is the whole group.

For the quotient by $F^2$ one gets $H^3(X,\Omega_X^1)$ in these characters. By conormal and restriction it injects into
$$
       H^4(X,\mathcal O_X(-6))\simeq H^5(\mathbb P,\mathcal O(-12)),
$$
with image annihilated by all $P_i$. More explicitly $H^3(\Omega^1_{\mathbb P}|_X)=0$ and $H^4(\Omega^1_{\mathbb P}|_X)$ injects into $H^5(\Omega^1_{\mathbb P}(-6))$, which in turn injects into the six copies of $H^5(\mathcal O(-7))$ by Euler. The induced map is multiplication by the gradient, via the conormal sequence and the boundary maps. In the Laurent basis
$$
              Z^{-b},\qquad b_i\ge1,\quad |b|=12 ,
$$
this says exactly that the coefficient rows annihilate every $Z_jP_i$ under the degree-six monomial pairing $m=b-\mathbf1$. The character of a row is the inverse of that on the corresponding double-pole label. This gives 45 possible indices for $-$ and 28 for $+$. The replay takes all 36 products $Z_j P_i$ and checks the nonbox blocks of the active constraints are invertible, of sizes four and two. The same nonzero minors work over characteristic zero. Thus the box entries are free coordinates and the annihilator dimensions are $41,26$.

## The divided Frobenius formula

Here is a derivation to specify the lattice and precision in the computation. Take the $p$-adically completed divided power envelope of the special fiber in projective space over $\mathbb Z_p$, compatible with the base divided powers on $(p)$. Write $\mathcal D$ for its ring and $I$ for the kernel of restriction to the **lift** $P=0$. Use the ambient de Rham complex $C^\bullet=\mathcal D\otimes\Omega^\bullet_{\mathbb P}$ with completed coefficients. It computes crystalline cohomology, and restriction to the smooth lift gives the de Rham comparison. See the Stacks Project [affine computation](https://stacks.math.columbia.edu/tag/07LG), [smooth presentations](https://stacks.math.columbia.edu/tag/07LH), [Čech computation](https://stacks.math.columbia.edu/tag/07MN) and [complete comparison](https://stacks.math.columbia.edu/tag/07MZ).

Concretely one can use the standard affine charts and their intersections in the same ambient projective space. In the product-of-charts Čech description, restriction to the diagonal gives the same complexes up to quasi-isomorphism. The extra normal coordinates are divided power variables with contractible relative complexes, since $d z^{[j+1]}=z^{[j]}dz$. Likewise, étale locally along the lift its equation is a smooth coordinate, and the completed envelope is the divided power extension in that coordinate. This gives $p$-torsion-free terms and the comparison by restriction. These local comparisons commute with the restriction maps. The endomorphism $Z_i\mapsto Z_i^p$ of the ambient charts represents crystalline Frobenius by functoriality, since it lifts Frobenius of the special fiber.

In degree $j$ filter $C^\bullet$ by $I^{[r-j]}$ at step $r$, interpreting nonpositive indices as the whole ring. For steps one and two, restriction gives the usual Hodge truncations up to quasi-isomorphism. Indeed the quotient by step one is $\mathcal O_X$, and by step two it is
$$
      [\,\mathcal O_{\mathbb P}/(P^2)\xrightarrow{d}
                                \Omega^1_{\mathbb P}|_X\,].
$$
This maps to the ordinary two-term truncation on the lift with acyclic kernel by conormal injectivity. These assertions also hold after reduction.

Put
$$
              D_p=\frac{P(Z^p)-P(Z)^p}{p}.
$$
Its coefficients are integral. Frobenius carries $P$ to $P^p+pD_p\in p\mathcal D$ since $P^p=p!\,P^{[p]}$. It carries step one into $pC^\bullet$ and step two into $p^2 C^\bullet$. In fact the image of a divided power of order $j$ is divisible by $p^{j-v_p(j!)}$, which gives at least two factors for $j\ge2$ at our primes, and each differential contributes a factor $p$. Locally the statement uses a trivialization of the equation and its transform under $Z_i\mapsto Z_i^p$. It follows that $\varphi/p$ on $V$ is integral and modulo $p$ factors through step one modulo step two. Here inclusion of step one induces an isomorphism in degree four in the specified characters by the vanishings for $\mathcal O_X$. The image in the quotient by step two can be read in $H^4(\mathcal O_{\mathbb P}/(P^2))$ by degree-zero projection, injectively since $H^3(\Omega^1_{\mathbb P}|_X)=0$. The connecting map identifies the latter group with $H^5(\mathcal O(-12))$.

Over the residue field let $v$ be a Laurent Čech representative in this last group, satisfying the gradient constraints. Choose a degree-four cochain $u$ of $\mathcal O(-6)$ with $\partial u=Pv$, where $\partial$ is the Čech differential. It exists since $P$ is a linear combination of the $Z_iP_i$ by Euler. The degree-zero component in step one modulo step two is represented by $Pu\bmod P^2$ under the preceding identification. In the two-term complex its differential is canceled by the Čech coboundary of a degree-one component, precisely by the gradient constraints. After divided Frobenius, degree-zero projection modulo $p$ and $P^2$ gives $D_p u^p$. Indeed $P^p/p=(p-1)!P^{[p]}$ is in step two. Taking the coboundary and dividing by $P^2$ now gives
$$
                       v\longmapsto P^{p-2} D_p\, v^p .                \tag{4}
$$
This direct computation takes place on the whole character pair and is valid also when the individual characters are exchanged.

In row-input convention the ambient entry from $b$ to $b'$ is therefore
$$
     [Z^{pb-b'}]P^{p-2}D_p
        =-\frac{[Z^{pb-b'}]P^{2p-2}}p \pmod p .                         \tag{5}
$$
In fact any monomial $Z^e$ of $P$ contributing through $P(Z^p)$ would satisfy $e_i\le b_i-1$ for all $i$. Equality throughout follows from the degree, impossible by parity. This proves also that every count in a contributing multinomial of $P^{2p-2}$ is strictly less than $p$. A negative target exponent gives zero. Formula (5) is computed on ambient indices, then restricted to the annihilator **on the input side**, retaining the box coordinates on output. The replay verifies all output constraints as well.

## Exact replay and independent calculation

Run from the repository root with Python 3.10 or later, SymPy, PyYAML and a C++17 compiler.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_frobenius.py --cross-check
~~~

The [driver](cyclic_prym_frobenius.py) checks the protected input, both degree-21 minors at all three primes, the gradient spaces and characteristic polynomials. The [coefficient kernel](cyclic_prym_frobenius.cpp) uses Pascal multinomials modulo $p^2$. Put $U=u^3,\ T_0=T^3,\ V_0=vxy$. Group
$$
        G=7(U^2+T_0^2)+5(UT_0+UV_0+T_0V_0).
$$
Tabulate the coefficient at $(i,j,s)$ of $G^{(i+j+s)/2}$ recursively by removing one factor, using zero for odd sums. For target $(u',v',t',x',y',w')=pb-b'$ let $a,b_0,h$ count $u^2xyw^2,uvy^3w,uT^3yw$. Then $i=(u'-2a-b_0-h)/3$, $j=t'/3-h$, and the remaining four pure counts are
$$
      (v'-b_0-s,\ x'-a-s,\ y'-a-3b_0-h-s,\ w'-2a-b_0-h)/6.
$$
Their residues force the steps of six in the loops. All input coordinates are at most six, giving $i,j\le2p$. The kernel checks divisibility before taking the negative quotient by $p$.

The optional cross-check computes every entry again by a different expansion modulo $p$ itself. Normalize by 7, harmless by Fermat's little theorem after the division. For each choice of six mixed counts less than $p$, subtract their exponents from $pb$. The positive residues in $\{1,\ldots,6\}$ uniquely determine a possible $b'$, and the remaining multiples of six give the pure counts. Wilson's theorem gives $-(2p-2)!/p=1\bmod p$. Thus the contribution is $(5/7)^{\text{sum of mixed counts}}$ divided by all twelve count factorials. The two arrays agree entry by entry.

Finally the driver checks squarefreeness and uses gcds with $z^{p^j}-z$ to obtain the split degrees. It verifies the inert product in both orders. These are exact finite checks. The support, comparison and crystalline arguments above require mathematical review. The result reduces the search for a certificate to a nonzero class, without furnishing such a class or a Lean proof.
