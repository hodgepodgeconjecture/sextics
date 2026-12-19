# A quadratic return and one spatial trace

**Results for review.** There is a way to use *two different values of the cube* on the [protected sextic](../../data/cyclic-triple-residual/instance.rec). The full return from a pair of roots, summed over the three possible partners of one specified root, acts by **three** on each of the eleven [contact probes](cyclic-prym-contact.md). This gives an equivalent threefold test. For the more specific route by a surface parametrizing curves, one can work on a fixed Fano fourfold independent of the cubic coefficient. One needs a section of a cubic on the normalized curve, and just one residue sum. Both statements include all sheets.

For a presentation by a determinant or by two products the test takes a particularly simple form. The motions of the sum and product of the two roots give a two by two determinant. Multiply it by one explicit polynomial and reduce in a spatial quotient with a one-dimensional top. This last test is for the matrix correspondence.

We obtain nonzero complete returns on the [comparison member](cyclic-prym-spatial-family.md) missing the term $kT^3uwy$. We have no such nonzero result on the protected member. The [wave equation](cyclic-prym-wave.md#the-moving-term) remains open. This note and the [replay](cyclic_prym_complementary_pair.py) were prepared with OpenAI Codex assistance.

## The two projections

Work over $\mathbb C$ with $z=(u,v,x,y,w)$, $k=5/7$ and
$$
 \begin{aligned}
 F&=T^6+LT^3+M,             &X&=(F=0),\\
 M&=u^6+v^6+x^6+y^6+w^6+k(u^3vxy+u^2w^2xy+uvy^3w),\\
 L&=k(u^3+uwy+vxy).
 \end{aligned}
$$
For comparison we also allow $L=L_0=k(u^3+vxy)$. Smoothness of both fourfolds and of the spatial sextic follows by reduction at five. Introduce
$$
       U=(b^3=M),\qquad Y=(b^3=M,\ t^3-3bt+L=0),
$$
with $b$ of weight two and the other variables of weight one. The spatial coordinates never vanish simultaneously. Thus $U$ is smooth with $K_U=\mathcal O_U(-1)$ by adjunction. We will use smooth projective sources mapping to $Y$ and make no smoothness assumption on $Y$.

Over $Y$ take the quadratic algebra with roots $T,T'$ of
$$
                        D^2-tD+b=0.                                  \tag{1}
$$
Then $T^3+T'^3=-L$ and $T^3T'^3=M$, so both roots give points of $X$. Conversely over $X$ take $T'^3=-L-T^3$ and put $t=T+T'$, $b=TT'$. This is the same ordered incidence. The first map from the incidence has degree two and the second has degree three. In particular we do not choose a cube root by a local analytic branch.

## The complete quadratic trace

Write $\Omega_4$ for Euler contraction of spatial five-volume. For $j=1,2$ take a spatial polynomial $Q$ of degree $j+1$ and let
$$
 \gamma_{j,Q}=[Q T^{2-j}(2T^3+L)]_X\in H^{3,1}(X)
$$
in double-pole notation. Use the common normalization of the [normal lift formula](cyclic-prym-contact.md#proof-of-2), up to one fixed sign. Given $p:P\to Y$ from a smooth projective integral threefold, suppose $b$ is generically nonzero. Put $B=\operatorname{div}(p^*b)$.

On opens $M_i=\partial_i M\ne0$ near $B$ take the following principal parts, pulling all expressions back to $P$:
$$
 \boxed{\quad
 \theta_{j,Q}=
    \frac{Q}{3}\frac{\iota_{\partial_i}\Omega_4}{M_i}
       \begin{cases}
         t/b & j=1,\\
         (t^2-2b)/b^2 & j=2 .
       \end{cases}
 \quad\bmod\omega_P .\quad}                                           \tag{2}
$$
Take zero away from $B$. They give a section of $\omega_P(jB)/\omega_P$. Denote its boundary in $H^1(P,\omega_P)$ by $\Theta_{j,Q}(p)$.

For the full quadratic algebra take smooth projective models $q:P'\to P$ of the components dominating $P$, with the maps $g:P'\to X$ given by the chosen root. Include generic multiplicities. Then
$$
                     q_* g^*\gamma_{j,Q}=\Theta_{j,Q}(p).               \tag{3}
$$

Here is a verification including ramification. The opens in (2) cover $B$ by smoothness of $M=0$. The spatial forms with denominators $M_i$ restrict identically on that threefold, with compatible signs. In local trivializations their differences are of the form $M\eta+dM\wedge\xi$. On $P$ these have factors $b^3$ and $b^2$ respectively. This proves the principal parts assertion even over multiple components and on exceptional divisors.

On each smooth model upstairs consider **both** maps $g,g'$ given by $T$ and $t-T$. For $g$ the principal parts for the pulled-back class use $1/T^j$ times the spatial factor of (2), originally with $F_i=M_i+T^3L_i$ in the denominator. Replacing $F_i$ by $M_i$ changes this by regular forms near $T=0$ since $j\le2$. Where $M_i$ is a unit and $T$ is a unit the new representative is itself regular. The same applies to $g'$. Now
$$
       1/T+1/T'=t/b,\qquad 1/T^2+1/T'^2=(t^2-2b)/b^2.
$$
Consequently $q^*\Theta_{j,Q}(p)=g^*\gamma_{j,Q}+g'^*\gamma_{j,Q}$ on each component, by pullback of the cochains of top forms. Push down and use $q_*q^*=2$ with the stated multiplicities. The involution on the ordered incidence interchanges the two contributions, using common resolutions if necessary. This proves (3) without differentiating a square root at its branch divisor.

### Returning to a specified root

Conversely take $d:D\to X$ from a smooth projective integral threefold with $M$ generically nonzero. On the full partner algebra take smooth projective models $r:P\to D$ with maps $p:P\to Y$ as above. Then
$$
                 \boxed{\quad r_*\Theta_{j,Q}(p)=3d^*\gamma_{j,Q} .\quad}  \tag{4}
$$
In fact before pushing, each summand is the sum of the two pullbacks just computed. The first gives three copies after pushdown. The pushdown of the other is zero since rotation of $T'$ permutes the cover and acts on $\gamma_{j,Q}$ by a nontrivial cube root of unity. Equivalently the sum of $1/T'^j$ over all partners is zero. This proof applies to a disconnected cover as well.

Sources with $M=0$ identically cannot help these probes. On the component $T=0$ use the rotation character. On $T^3=-L$ with $T$ generically nonzero the spatial factor of (2) comes from a global twisted residue on $M=0$. Dividing it by $T^j$ supplies one global meromorphic top form with the prescribed principal parts. Hence the boundary vanishes. The same argument gives zero on $2T^3=-L$ using $M-L^2/4=0$. Its partials on the source agree with $M_i$ modulo $T^3$, and this spatial equation is smooth since a singularity away from $L=0$ would lift to a singularity of $X$.

## Two existence problems

Return to the protected $L$. For $j=1$ take $Q=uw,vx,vy$. For $j=2$ take
$$
                 Q=w^3,y^3,xy^2,x^2y,x^3,v^2y,v^2x,uvw .
$$
For **any one** of these inputs, existence of $p$ with $\Theta_{j,Q}(p)\ne0$ is equivalent to existence of the protected certificate. One direction follows from (3) by duality and the [single-support theorem](cyclic-prym-single.md). Conversely a successful prime support gives a resolution $D$ with nonzero pullback of each probe. Apply (4) and retain a contributing component. Equivalently one needs failure of simultaneous lifting of (2) to a section of $\omega_P(jB)$.

For the [surface condition](cyclic-prym-surface-trace.md#the-test) there is a more restrictive version that removes extra covers altogether. This condition suffices for the certificate. We make no assumption of its necessity for general divisor support.

Take a smooth projective surface $S$, up to generically finite change, and the normalization $C$ of an integral curve in $U$ over $\mathbb C(S)$ with $b$ generically nonzero. One may take $C$ geometrically integral. Seek
$$
 \begin{gathered}
           t\in H^0(C,\mathcal O_C(1)),\qquad t^3-3bt+L=0,\\
 \boxed{\qquad
       \sum_{P_0\in C,\ b(P_0)=0}
             \operatorname{Tr}_{\kappa(P_0)/\mathbb C(S)}
                  \operatorname{Res}_{P_0}\theta_{j,Q}\ne 0 .
 \qquad}                                                              \tag{5}
 \end{gathered}
$$
Here $\mathcal O_C(1)$ is the pulled-back hyperplane bundle. The residue uses the absolute top forms in (2), so the output is a rational **two-form** on $S$. For instance divide by a base volume, take the ordinary relative one-form residue and restore the volume. One can instead sum over all geometric points without the field trace. For a simple zero and $j=1$, use a local frame, take $b$ as parameter and read the value of
$$
             \frac{tQ}{3M_i}
                  (\iota_{\partial_i}\Omega_4)
                   (\partial_b z,\partial_s z,\partial_r z)
$$
against $ds\wedge dr$ in base coordinates $s,r$, with compatible orientation. For higher orders use the full coefficient of the logarithmic differential. In particular for $j=2$ even a simple zero can require the first derivative.

To see the test, spread out the curve and its section and resolve a projective model $P$ with maps $f:P\to S$ and $p:P\to Y$. The pushforward $f_*\Theta_{j,Q}(p)$ is a holomorphic two-form. Over a smooth open of the base it is computed by relative Serre trace on $H^1$ of the relative dualizing sheaf, after taking out the base volume. On a smooth proper curve this trace on a principal-parts boundary is the sum of residues, by Serre duality against $1$. This gives (5), up to the overall sign. Thus (3) yields a surface correspondence to $X$ when (5) is nonzero.

Conversely start with a contributing correspondence to $X$. By the [single-support theorem](cyclic-prym-single.md) the transpose is injective on the protected $(3,1)$ piece. Take a component with nonzero output on the specified probe. It dominates $S$, since a component over a proper subset kills holomorphic two-forms in the other direction. Its map to $X$ can be taken to have three-dimensional image by duality and the same theorem, or by factoring through a resolution of a lower dimensional image, which kills $(3,1)$. Apply (4) and push to $S$. At least one component over $Y$ gives a nonzero answer. We may pass to a finite extension of the base field to separate geometric components, since this pulls back the total output and some individual summand remains nonzero.

Project the resulting generic curve to $U$. It cannot contract since $Y\to U$ and $U\to\mathbb P^4$ are finite and the spatial image has dimension three. Work over the function field of the normalized image $C$. The curve upstairs gives a root of the cubic for $t$. Extra cover degree over the corresponding factor just multiplies its trace by the degree, by projection formula. We can discard the discriminant case $4M=L^2$ by the preceding vanishing. For the three roots of the separable cubic we have
$$
                \sum t=0,\qquad \sum (t^2-2b)=0 .
$$
Thus the whole cubic gives zero in (2), including over collisions. For instance pass to a splitting cover, use pullback of the principal parts, then push back. If irreducible this contradicts the nonzero output. If it has a quadratic factor, that factor contributes exactly the negative of the remaining linear factor. In every case one can take a rational root with nonzero output. A rational root is regular as a section of $\mathcal O_C(1)$ by the monic equation and normality. This proves (5).

### A nonzero check with the last term omitted

On $L=L_0$ apply (4) to the actual surface correspondence of the [38-coefficient construction](cyclic-prym-spatial-family.md#computing-the-complete-rank). The correspondence there detects the five probes with $Q=uw$ for $j=1$ and $Q=x^3,y^3,w^3,uvw$ for $j=2$. They are independent members of its 32-dimensional input by their highest powers of $T$. Decompose the cycle into integral components with coefficients and use resolutions. Components over $M=0$ have zero response as above. On every remaining component take the three partners and perform the full quadratic return. The weighted sum therefore gives **five independent** responses on the very same parameter surface, multiplied by three. In particular each of the five probes individually admits a curve as in (5) for the comparison polynomial, by the reduction to a section. The choices of components or covers can depend on the probe.

This uses the full trace, including all moving and ramified points. It does not continue the given section across the change of $L$. At the protected coefficient a contributing resolved curve in $X$ must move in [both pencils](cyclic-prym-spatial-pencil.md#consequence-for-a-family-of-curves). In (5) it is the quadratic algebra (1) that supplies these curves.

## A spatial calculation for moving sums and products

Here is a separate constructive test for a matrix correspondence. Work locally on a smooth algebraic parameter surface with coordinates $s,r$ and **fixed** $F$. Try a spatial linear form $a$, a spatial quadric $q$ and
$$
 \begin{aligned}
 h&=L+a^3-3aq,\\
 M-q^3&=D+h i,\qquad
 D=\det N\quad\text{or}\quad D=d_1 e_1+d_2 e_2 .                       \tag{6}
 \end{aligned}
$$
Here $i$ is cubic, $N$ is three by three with quadratic entries and each product in the second version has complementary positive degrees adding to six. All the entries in (6) may vary on the surface. On $D=h=0$ the pair has sum $a$ and product $q$. In the spatial ring $S_z=\mathbb C[z]$ put
$$
 A=S_z/(h,I),\qquad
 I=I_2(N)\quad\text{or}\quad I=(d_1,e_1,d_2,e_2).
$$
Assume $A$ has finite length at the test point. Write
$$
                J=a_s q_r-a_r q_s.
$$

For **any** sextic numerator $P(z,T)$ test the coefficient of $T$ in
$$
      \boxed{\qquad J(a-T)^2 P(z,T)
                    \quad\bmod (T^2-aT+q)\quad\text{over }A .\qquad}    \tag{7}
$$
This coefficient belongs to $A_{10}$, of dimension one. It is nonzero exactly when the full alternating matrix trace below pairs nontrivially with $P$. For the eleven probes (7) reduces to
$$
       J Q(a^2-q)
       \begin{cases}
               aq & j=1,\\
               a^2-2q & j=2 .
       \end{cases}                                                     \tag{8}
$$
Thus a nonzero (8) for an actual surface on the protected member would suffice. In particular one can try to construct a family varying $q$ along a curve of presentations for fixed $a$ and then vary $a$ transversely. Any proposed lift must be checked on an actual surface.

### Proof of (7)

Let
$$
 f=T^2-aT+q,\qquad m=i+T^3,\qquad
 g=T^4+aT^3+(a^2-q)T^2+aqT+q^2 .
$$
Then $F=D+hm+fg$. Indeed $fg=T^6-(a^3-3aq)T^3+q^3$. Use the tensor sum of the determinant or product factorizations of $D$ with $(h,m),(f,g)$. The degree offsets in the [matrix trace argument](cyclic-prym-determinant-pair.md#why-the-trace-gives-support) are the degree of each upper entry minus three. The same proof applies since they are constant. The corresponding [homotopy detection](cyclic-prym-determinant-pair.md#detection-by-a-regular-sequence) identifies the multiplied trace with the nonvanishing test for the product of the two variation homotopies on $1$, multiplied by $P$, in second homology. In the two-product version use just Koszul complexes with exterior multiplication for the homotopies. In both versions multiplying by $P$ commutes with the connecting maps and puts the final alternating trace in the degree-24 socle of the sextic Jacobian ring.

First resolve $A$ by the [Gulliksen–Negård complex](cyclic-prym-determinant-pair.md#a-complex-and-its-homotopies) or the four-slot Koszul complex, tensored with the one-slot complex for $h$. To check exactness in positive degrees, the ideal $I$ kills homology in the four-slot part. In the matrix case use the nine homotopies for differentiation in individual entries. Thus the length-five total complex over $S_z$ has finite length homology and is exact in positive degrees by the descending depth argument. Its last rank is one with shift $12+3=15$ in either version. The resolutions are minimal here, so $\operatorname{Tor}^{S_z}_5(A,\mathbb C)$ is one-dimensional of degree 15. By the Koszul complex of the five coordinates the socle is therefore one-dimensional of degree ten.

Extend scalars by $T$ and eliminate $f$ as well, using monicity. The whole complex becomes quasi-isomorphic to the two-slot Koszul complex on $m,g$ over $A[T]/(f)$. Indeed eliminating the first slots by augmentation is a quasi-isomorphism preserved by tensoring with bounded complexes of free modules before reduction. Second homology is now a subspace of the last module, with **no** boundaries. Only the variations of $h$ and $f$ contribute to the coefficient there. Up to sign it is
$$
      P ( h_s f_r-h_r f_s )
          =3 P J (a^2-q-aT)
          =3 P J (a-T)^2\pmod f.
$$
This homogeneous degree-eleven expression has no constant coefficient in $T$ after reduction since $A_{11}=0$. This proves (7). Finally $2T^3+L=(a^2-q)(2T-a)$ modulo $h,f$. Taking the indicated coefficient gives (8).

For example with $P=u^3x^3$ expression (7) is simply $-aJ u^3x^3$. The [fixed test](cyclic-prym-single.md) lets us use this as well. These formulas require no choice of a root of $f$ and still apply if $f$ has a repeated root. They are tests of the tensor construction, without a claim that every section in (5) is of this form.

### Independent determinant identity for the product version

For the two-product version one can keep even the scalar normalization. List the eight functions in order
$$
           E=(d_1,e_1,d_2,e_2,h,m,f,g),\qquad
           v=(e_1,d_1,e_2,d_2,m,h,g,f)^t .
$$
Use the six variables $Z=(z,T)$ in order, then $s,r$, and let $K$ be the matrix with the eight derivative **rows** of $E$. Then $Kv=(F_{Z_1},\ldots,F_{Z_6},0,0)^t$. The alternating supertrace is a fixed nonzero multiple of $\det K$, by the exterior product of four two-slot traces. Using ordered Grothendieck residues at the origin with common volume $dZ$,
$$
       \operatorname{Res}_{(F_{Z_l})}(P\det K)
       =-\operatorname{Res}_{(d_1,e_1,d_2,e_2,h,f)}
                         \big(P(h_s f_r-h_r f_s)\big).                \tag{9}
$$

Indeed keep the last two rows and use any six rows $l_i$ above them such that the six $l_i v$ form a system of parameters in the local ring at the origin. Form the generalized fraction with the determinant upstairs and those six parameters downstairs in order. It is unchanged by replacing one row while retaining the parameter condition. To check this, put the old and new denominator in that slot over their product. This is still a system of parameters, and multiplying the numerator by the added factor is the usual refinement of the Čech fraction. The difference of the two numerators is in the ideal of the other five parameters by expansion of the row dependence of the nine rows against $v$, since the last two rows give zero. Such terms vanish in top local cohomology. Any two choices can be connected this way by first passing to six general constant rows. Choose them successively to work for both orders of replacement from the original two matrices, replacing their first rows first. At each step the two lists of five unchanged parameters have only finitely many minimal primes of height five. The ideal of the entries of $v$ is primary to the maximal ideal, so avoiding each prime costs only a proper linear subspace. This proves the assertion over $\mathbb C$.

Now take the coordinate rows selecting positions $2,1,4,3,6,8$ of $v$. Their determinant with the last two rows is the negative of the indicated minor by the permutation sign. This proves (9) after taking the residue functional. The argument works with any other regular selection or row combinations as well, even if the particular $A$ in (7) does not have finite length.

## An actual check of (7) and (9)

Here take a different polynomial, the Fermat sextic in $(z_0,z_1,x,y,z,T)$, so $L=0$. Use $P=z_0^4x^2$. Choose constants
$$
         \mu^6=-1,\quad A_0^6=81,\quad D_0^3=2,\quad
                     \omega^2+\omega+1=0 .
$$
For parameters $s,c$ near zero put $H=1+(1+c)^6$. Use the two roots $r_1,r_2$ near $1,\omega$ respectively of
$$
       H+r^6=3(r-s)^6
$$
and choose $\delta$ near $D_0$ with $\delta^3(s-r_1)^3(s-r_2)^3=H+s^6$. These define an étale algebraic surface locally since the two root derivatives at the center are $-12r_i^5$ and the scale equation is simple. Take
$$
 \begin{aligned}
      a&=A_0(z-sx), & q&=a^2/3+\delta(z-r_1 x)(z-r_2 x),\\
      d_1&=z_1-\mu z_0, &d_2&=y-(1+c)x .
 \end{aligned}
$$
Use the complementary quotients for $z_1^6+z_0^6$ and $y^6-(1+c)^6x^6$ respectively. Since $h=-3a\delta(z-r_1 x)(z-r_2 x)$, the three root equations say exactly that $h$ divides $H x^6+z^6-q^3$. Use this quotient for $i$. The full identity (6) holds for both parameters varying.

At the center the spatial quotient eliminates $z_1,y$ and imposes $z_0^5=x^5=h=0$ with $h$ of degree three in $z$ and invertible leading coefficient. The derivatives are $r_{i,c}=r_i/2$, $r_{i,s}=3/2$, $\delta_c=0$, $\delta_s=-D_0(1+\omega^2)/2$. We get
$$
     J=\tfrac12 A_0 D_0 x^2 ((1+\omega)z-2\omega x).
$$
Thus (7) is the monomial $z_0^4x^4z^2$ times the nonzero scalar
$$
                 C=-A_0^2 D_0(1+\omega)/2 .
$$
For the coefficient $V$ of the Fermat socle monomial in $P\det K$, (9) predicts
$$
                       V\mu^5 A_0 D_0=1296 C .
$$
Indeed after eliminating the two linear forms the complementary quotients are $6\mu^5 z_0^5$ and $6 x^5$. The two exchanges in the variable order cancel. The last two equations have leading coefficients $-3A_0D_0$ in $z$ and one in $T$. The residue of the top monomial in this triangular system is the inverse product of the leading coefficients, by successive monic reduction or the one-variable residue at infinity. Use the factor three from the minor in (9) and $6^6$ from the six Fermat partials.

The replay uses the eight-slot Jacobian directly, including both derivatives of the cubic quotient, keeping all terms dividing the requested monomial. It checks the presentation derivatives before computing the determinant.

| prime | $\mu,A_0,D_0,\omega$ | $C$ | $V$ |
| ---: | ---: | ---: | ---: |
| 997 | 91, 100, 114, 304 | 878 | 805 |
| 1021 | 171, 220, 159, 368 | 135 | 565 |
| 1093 | 241, 27, 206, 151 | 975 | 132 |

These are nonzero full traces in a model with an actual moving relation. This particular Fermat construction uses a different input from (8).

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_complementary_pair.py"
python3 -B "$d/cyclic_prym_spatial_family.py"
~~~

Use Python 3.10 or later, SymPy, NumPy and python-flint 0.9. The first script verifies the reciprocal, cubic and quadratic identities and the Fermat table. The second replays the comparison ranks. The cohomological arguments, residue identities and extensions over the parameter spaces require mathematical review.
