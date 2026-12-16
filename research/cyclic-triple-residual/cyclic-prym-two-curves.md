# A finite test for two complete intersection curves

This note concerns the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) $X=(F=0)$ in $\mathbb P^5$ and $A=u^3x^3$. It gives a sufficient test for a support, a reduction to prime divisors and a degree obstruction for two nonlinear curves. The test has no successful example here. The arguments are for review. Prepared with OpenAI Codex assistance.

## The two lifts of a divisor

Let $S=\mathbb C[u,v,T,x,y,w]$. Take two homogeneous triples
$$
      I=(f_1,f_2,p),\qquad J=(g_1,g_2,q)
$$
whose six entries form a regular sequence in $S$. Suppose the intersections $C_I,C_J$ of these triples with $X$ are smooth integral curves. They are disjoint. For fixed $a,b\ge3$ and $d\ge6$, the test is to find $C\in S_{d-6}$ with
$$
  FC\in I^a+J^b,\qquad
  AC\notin I^{a-2}+J^{b-2}+(F).                                      \tag{1}
$$
All powers are ordinary. Equivalently take the kernel in degree $d-6$ of multiplication by $F$ on the Artinian ring $S/(I^a+J^b)$ and test whether multiplication by $A$ has nonzero image in the degree-$d$ part of the smaller quotient $S/(I^{a-2}+J^{b-2}+(F))$.

Write $FC=P+Q$ with $P\in I^a_d$ and $Q\in J^b_d$. On $X$, let $D$ be the section cut out by $P$, equivalently by $-Q$. Conversely every degree-$d$ section vanishing along the two curves to orders at least $a,b$ gives such a pair of lifts. Indeed the ideals $I^k+(F)$ and $J^k+(F)$ are saturated for $k\ge1$. The successive quotients in the filtration by powers of a complete intersection ideal are sums of twists of its coordinate ring, so $F$ acts as a nonzerodivisor and the quotients after adjoining $F$ are Cohen–Macaulay of dimension two. The powers on $X$ are the sheaves of ordinary orders along the smooth curves, also determined at their generic points.

Put
$$
      W=V_X(I^{a-2})\sqcup V_X(J^{b-2}).
$$
The six derivatives $P_i$ restrict on $W$ to $F_i\lambda_D$, where $\lambda_D=(0,C)$ has degree $d-6$. This follows by differentiating the two lifts. Changing $P$ by a multiple of $F$ adds only a polynomial restriction to $\lambda_D$. By saturation the section $A\lambda_D$ fails interpolation by a degree-$d$ polynomial exactly when the second condition in (1) holds. In particular $D=0$ cannot work. This obstruction is linear in $D$ on the section space with the prescribed orders.

## Prime components and a pencil

Success in (1) gives **a prime component** supporting the protected class. The following argument allows multiplicities on the original divisor. Factor its section on $X$ into prime factors $D_i$, listing repeats separately, and lift the factors to homogeneous polynomials. This uses weak Lefschetz for $\operatorname{Pic}(X)$ and the restriction sequences. Write
$$
          P=FH+\prod_i D_i,\qquad R_i=\prod_{j\ne i}D_j.
$$
Write $a_i,b_i$ for the actual orders of $D_i$ along $C_I,C_J$. If $a_i\ge3$ then the [adjoint scheme of the prime](cyclic-prym-adjoint.md#2-starting-from-a-center) contains $V_X(I^{a_i-2})$. Use the analogous statement for the second curve. Let $W_i$ be the union of the indicated thickenings, omitting each for which the order is less than three.

If $A\lambda_{D_i}$ interpolates on $W_i$ by a polynomial $B_i$ of degree $\deg D_i$, then $R_iB_i$ interpolates the contribution of this factor to $A\lambda_D$ on $W$. Indeed the error on the first curve has order at least
$$
        \operatorname{ord}_{C_I}R_i + \max(a_i-2,0)\ \ge\ a-2 ,
$$
as is seen by writing the derivatives on each chart $F_j\ne0$. This covers even an omitted curve. The second curve works the same way. When both are omitted take $B_i=0$. Summing and adding $AH$ gives interpolation on $W$ if all factors pass. Therefore a failure yields a prime factor for which interpolation already fails on $W_i$. Its resolution has nonzero pullback of $\gamma_A$ by the [adjoint test](cyclic-prym-adjoint.md#1-the-section-on-the-adjoint-scheme). In fact both curves occur in this $W_i$, since interpolation on a single thickening always holds by the Cohen–Macaulay property above. The [intermediate rigidity result](cyclic-prym-rigid.md#a-pairing-on-an-intermediate-model) applies to this prime with its own orders.

Write
$$
     (\deg f_1,\deg f_2,\deg p)=(e,e',n),\quad
     (\deg g_1,\deg g_2,\deg q)=(h,h',m),
     \quad e\le e'\le n,\quad h\le h'\le m.
$$
Assume $Z_I=V_X(f_1,f_2)$ and $Z_J=V_X(g_1,g_2)$ are smooth integral surfaces. Then (1) implies
$$
                            d<ea+hb .                                 \tag{2}
$$
Otherwise take the section $f_1^ag_1^b L^{d-ea-hb}$ for a general linear form $L$. Every prime appearing in it has order at most one along each curve. In fact the divisor $f_1=0$ is smooth along $Z_I$, and its singular set misses the ample divisor $f_2=0$, so is finite. The same holds for $g_1$, and the general hyperplane section is smooth. Hence the displayed section passes interpolation by the factor argument.

If $D$ is independent of this section, form their pencil and cancel the fixed components. Each fixed prime has both orders at most one. A general moving member, resolved component by component, has zero pullback of $\gamma_A$ by the [pencil argument](cyclic-prym-rigid.md#a-pencil-cannot-retain-a-nonzero-pullback). All its primes therefore pass interpolation on their $W_i$. A general member of the original pencil passes by the factor argument. By linearity so does $D$, proving (2).

## Counting along the axis surfaces

Suppose additionally that $Z_I$ and $Z_J$ meet transversely in $N=6ee'hh'$ points. Define
$$
   r_I=\#(C_I\cap Z_J),\qquad r_J=\#(C_J\cap Z_I),\qquad
   \theta_I=\frac{h r_I}{N},\qquad \theta_J=\frac{e r_J}{N}.
$$
Assume both denominators below are positive. Then (1) requires
$$
                 \frac{e}{n-\theta_I}+\frac{h}{m-\theta_J}>1 .        \tag{3}
$$

Indeed let $c,t$ be the actual orders of a nonzero $D$ along $Z_I,Z_J$. Take any nonzero coefficient $R$ of its leading term along $Z_I$. In the basis from $f_1,f_2$ this is a section of degree at most $d-ec$ on $Z_I$. It vanishes to order at least $t$ at all $N$ points. In the completed local ring at such a point the four equations of the two axes are regular parameters, so membership in the two separately generated powers implies membership in their product.

Restrict to a general curve $G$ in the linear system on $Z_I$ generated by $g_2$ and all multiples of $g_1$ of degree $h'$. This has no fixed curve since the base is finite. The curve is smooth at each of the $N$ points by transversality and shares no component with the zeros of $R$. Counting zeros gives
$$
                6ee'h'(d-ec)\ge Nt,\qquad d'=d-ec-ht\ge0 .
$$
Moreover $R$ is divisible by $p^{a'}$ on $Z_I$ for $a'=\max(a-c,0)$. This follows from the order along the smooth curve $C_I$ in the three parameters $f_1,f_2,p$ and the Cartier equation of that curve on $Z_I$. The quotient retains order at least $t$ at the $N-r_I$ points outside $C_I$, and at least $t-a'$ at the others since $p$ has order one there. Counting again gives
$$
      6ee'h'(d-ec-na')\ge Nt-r_I a',\qquad d'\ge(n-\theta_I)a'.
$$
Interchanging axes gives $d'\ge(m-\theta_J)\max(b-t,0)$. If (3) failed then $ea+hb\le ec+ht+d'=d$, contrary to (2).

For example when all four axis degrees are one, let $\ell$ be the line cut out by the four forms in $\mathbb P^5$. If neither $p$ nor $q$ vanishes identically on $\ell$, then $r_I\le n$ and $r_J\le m$. This rules out all $n,m\ge2$ with $\max(n,m)\ge3$ under the stated smoothness and transversality hypotheses, since $(6/5)(1/n+1/m)\le1$. For $n=m=2$ it also rules out $r_I=r_J=0$ by (3). The count does not settle the marked quadratic case with $r_I+r_J>0$.

## The obstruction on the original powers

For any nonzero $D$ as above there is also a pairing criterion on the **original** pair of powers. This includes reducible and nonreduced $D$. Blow up the two curves to get $\pi\colon Z\to X$ with exceptional divisors $E_I,E_J$. Put
$$
       Y=\operatorname{div}(D),\qquad Y'=\pi^*Y-aE_I-bE_J .
$$
For any sextic $B$ one has
$$
 BC\notin I^{a-2}+J^{b-2}+(F)
 \quad\Longleftrightarrow\quad
 \exists\eta\in H^2(Y',\mathbb C)\quad
       \int_{[Y']}\pi^*\gamma_B\smile\eta\ne0 .                      \tag{4}
$$
Use the fundamental cycle with multiplicities. In particular if (1) succeeds, every $B$ with nonzero protected projection in the Jacobian ring fails interpolation on these same powers.

Here are details extending the [intermediate pairing proof](cyclic-prym-rigid.md#a-pairing-on-an-intermediate-model). Write $Y=\sum_i n_iY_i$ with distinct prime divisors. For the strict transforms $Y_i'$ take resolutions $h_i\colon M_i\to Y_i'\subset Y'$ and maps $f_i=\pi h_i$ to $X$. Pushing down adjunction and using the discrepancy two along each exceptional divisor gives
$$
  0\to\mathcal O_X\longrightarrow\mathcal I_{W/X}(d)
                  \longrightarrow\pi_*\omega_{Y'}\to0,
      \qquad \pi_*\omega_{Y'}\subset\omega_Y=\mathcal O_Y(d).
$$
The last inclusion is induced by inclusion of the ideal and the two residue sequences, since the left map is multiplication by $D$. As in the intermediate proof, the interpolation cokernel injects into $H^1(Y',\omega_{Y'})$ by the line bundle vanishings on $X$ and the degree-one Leray injection.

Under this injection the image of $B\lambda_D$ is, up to a fixed nonzero scalar,
$$
                    \sum_i n_i\operatorname{Tr}_{h_i}(f_i^*\gamma_B).
$$
To verify the multiplicities, use the Čech cocycle of differences of local normal lifts in the [adjoint test](cyclic-prym-adjoint.md#1-the-section-on-the-adjoint-scheme). For a local tangent field $v$ on $X$, the weighted traces of the pullbacks of $\iota_v\Omega_X$ give $v(D)$ in $\omega_Y$ up to the common sign. At the generic point of $Y_i$ write the local equation as $D=u_0 g^{n_i}$ with $u_0$ a unit. The duality trace to $\omega_Y$ from $g=0$ in residue trivializations multiplies by $D/g$. This follows by lifting the quotient map $\mathcal O/(D)\to\mathcal O/(g)$ to the length-one resolutions, with degree-one map given by $D/g$, and taking $\operatorname{Ext}^1$. Multiplication by $n_i$ therefore gives $v(D)$ modulo $D$. Agreement at all generic points with their full local rings suffices since the Cartier divisor is Cohen–Macaulay and $\omega_Y$ is invertible. Thus the weighted traces of the cocycle agree with the differences of $B P_j/F_j$ in $\omega_Y$, where $j$ denotes the partial derivative in the corresponding coordinate. These are precisely the differences computing the interpolation obstruction. Passage from the trace on sheaves to cohomology is valid since the higher canonical direct images of each resolution vanish, also after the closed inclusions of components, by Grauert–Riemenschneider and finite normalization.

For clarity, put
$$
         U=\operatorname{im}\left[H^2(Y',\mathbb Q)\longrightarrow
                                \bigoplus_i H^2(M_i,\mathbb Q)\right].
$$
The image of $H^2(Y',\mathcal O_{Y'})$ in the corresponding sum of structure-sheaf groups is $U^{0,2}$. Indeed add resolutions of any whole exceptional components to the list. For the enlarged disjoint union $M$, the image in $H^2(M)$ is the kernel of the difference to resolutions of all reduced components of $M\times_{Y'} M$ by the [proper descent argument](cyclic-prym-rigid.md#a-pairing-on-an-intermediate-model). Classes from structure-sheaf cohomology land in its $(0,2)$ part by functoriality on these smooth sources. Conversely every such tuple lifts from $H^2(Y',\mathbb C)$ and hence is obtained via the natural map from constants to $\mathcal O_{Y'}$. Project onto the original list and use strictness. This handles possible nilpotents and leaves no lower-weight term. Serre duality for the weighted trace proves (4), since the pullback of a $(3,1)$ form to an exceptional component is zero by rank.

The image of the map on compatible tuples
$$
           U(-1)\longrightarrow H^4(X),\qquad
           (\eta_i)\longmapsto\sum_i n_i f_{i*}\eta_i
$$
is constructed by the allowed kernels and images on smooth projective sources, as seen from the same descent presentation. Therefore a nonzero pairing for $A$ puts the entire protected pair into this image by the [full projection result](cyclic-prym-centralizer.md#removing-every-other-character-at-the-same-prime). This proves the assertion for all $B$.

## Exact orders and factors in the linear case

Suppose from now on that the six entries of the two triples are linear. Write $H$ for the hyperplane pullback to $Z$ and put
$$
                 P_I=H-E_I,\qquad P_J=H-E_J .
$$
These two classes are basepoint free, defining the two linear projections to projective planes. Let $d_i$ be the degree of $Y_i$ on $X$, and $a_i,b_i$ its actual orders along the two curves. Each order is at most $d_i$ by the polynomial lifts.

If (1) succeeds then the two orders on $D$ are **exactly** $a,b$ and
$$
        a_i+b_i-d_i\ge1\quad\text{for every }i,\qquad
        a_i+b_i-d_i\ge6\quad\text{for at least one }i .              \tag{5}
$$
It follows that $a+b-d\ge6$. At equality $D$ itself is prime.

Choose in (4) a compatible tuple of type $(0,2)$ on all component resolutions with nonzero pairing for $A$, using the descent proof there. Use $g_i=f_{i*}\eta_i\in H^{1,3}(X)$. The same indexing convention will include a whole exceptional component if present, putting $g_j=0$ there. Such a component has no $(0,2)$ class since it is a projective bundle over a curve.

One useful identity, including self-intersections, is
$$
           \int_X g_i\smile\overline{g_j}
             =\int_{M_i} h_i^*[Y_j']\smile\eta_i\smile\overline{\eta_i}.
                                                                        \tag{6}
$$
Here $[Y_j']$ means the divisor class on $Z$ of a single reduced component. Indeed the Gysin of $\eta_j$ to $Z$ is $\pi^*g_j$ by the blowup formula. The extra degree-four summands are algebraic, and $\pi_*$ is a left inverse. Extend the compatible degree-two class to a neighborhood of the reduced support by retraction, as in the [rigidity proof](cyclic-prym-rigid.md#rigidity-from-the-pairing). On this neighborhood the Gysin to $Z$ is the product of the extension with the divisor class. This follows by the projection formula, using the supported fundamental class of $Y_j'$ obtained by pushing forward $[M_j]$ with degree one. Equivalently use the projection formula in Borel–Moore homology on the neighborhood and duality on the smooth ambient open. Pull back to $M_i$ and apply the projection formula once more, giving (6). In particular, for $g_i\ne0$ the right hand side with $j=i$ is strictly negative by Hodge–Riemann, since $H^{1,3}(X)$ is primitive.

Fix an $i$ with $\int_X\gamma_A g_i\ne0$, which exists by the weighted sum. Its own strict transform gives nonzero pairing on the blowup with actual orders $a_i,b_i$, since the compatible class restricts there. Both orders are at least three by the single-thickening argument, and $a_i+b_i-d_i\ge6$ since otherwise the degree-$d_i$ piece of $S/(I^{a_i-2}+J^{b_i-2})$ is zero. In fact $a_i,b_i\ge7$. For instance every element of $I^{a_i-2}$ annihilates the prime's interpolation class $[\lambda_{D_i}]$, using the two lifts and writing that class as a single polynomial modulo the sum of the two powers and $(F)$. The [annihilator bound](cyclic-prym-adjoint.md#3-saturation-and-the-jacobian-ring) allows at most five independent quartics in that annihilator, whereas $I^4$ has fifteen. The argument for $J$ is identical.

We have $d_i>a_i$. Otherwise the lift in $I^{d_i}$ is a polynomial of just the three coordinates generating $I$. Vanishing on $C_J$ makes it divisible by the sextic defining that smooth plane curve. This contradicts primeness on $X$ as $d_i\ge7$. Likewise $d_i>b_i$. If $E_I$ is a whole component, (6) says its integral against $\eta_i\overline{\eta_i}$ on $M_i$ vanishes. Applying (6) with $j=i$ then gives the integral of
$$
                     (d_i-b_i)H+b_iP_J ,
$$
which is nonnegative by nefness. This contradicts strict negativity. Interchanging $I,J$ gives the exact orders claimed.

For this same $i$, all three integrals against $\eta_i\overline{\eta_i}$ of $H,P_I,P_J$ on $M_i$ are strictly positive. For $H$ this follows on the generically immersive open. Here is a verification for $P_I$, including disconnected fibers on the resolution. The map $Y_i'\to\mathbb P^2$ defined by $P_I$ has connected geometric generic fiber. For a generic direction $[U]$ of the three $I$ coordinates, the corresponding fiber of $Z$ is the sextic surface in the projective three-space with coordinates $(\lambda,W)$ obtained by substituting $(\lambda U,W)$ into $F$, where $W$ denotes the three $J$ coordinates. This is the graph description of the blowup at $C_I$, since $\lambda=0$ cuts the smooth plane curve $C_I$ and contributes no surface component. The other center misses the generic direction. The surface is smooth by generic smoothness, and geometrically connected by the hypersurface sequence. The lift in $I^{a_i}$ cuts, after division by $\lambda^{a_i}$, a divisor of degree $d_i-a_i>0$ on it. This divisor is geometrically connected by the complete intersection sequence.

Suppose the integral for $P_I$ were zero. Write $p\colon M_i\to\mathbb P^2$ for the projection. The holomorphic form $\overline{\eta_i}$ wedges to zero with pullbacks of local one-forms on the base. Indeed the integral uses the pullback of a Fubini–Study form, pointwise a sum of nonnegative terms measuring just these wedges. On the rank-two open we get
$$
                        \overline{\eta_i}=z\,p^*\omega
$$
for a nonzero rational two-form $\omega$ on the plane and a rational function $z$ on $M_i$. Closedness implies that $z$ is algebraic over the base field of rational functions. Thus on the geometric generic fiber $z$ is regular and constant on each connected component, by normality of the generic fiber and integrality over its field of constants.

The constants agree whenever two such components have intersecting images in the generic fiber of $Y_i'$. Indeed both pullbacks of the form to resolutions of the reduced components of $M_i\times_{Y_i'} M_i$ agree by compatibility in cohomology, hence as holomorphic forms. Any component witnessing such an intersection over the geometric generic point dominates the plane, so its pullback of $\omega$ is nonzero. Connectedness of the image fiber now gives just one constant. By descent in characteristic zero, $z$ belongs to the rational function field of the plane. The resulting rational two-form there has no pole along any curve. At a divisor above its generic point of multiplicity $e$, a pole of order $k\ge1$ would pull back with order $e-1-ek<0$, using separability along the curve. This contradicts regularity on $M_i$. The plane has no nonzero holomorphic two-form, proving strict positivity. The second projection is identical.

Finally suppose $a_j+b_j\le d_j$ for any component. Its class on $Z$ is
$$
         [Y_j']=(d_j-a_j-b_j)H+a_jP_I+b_jP_J .
$$
The self case of (6) implies $g_j=0$ by nefness. But (6) against the chosen $i$ then contradicts the three strict positivities, proving (5). Since the total gap is the sum of these gaps with the multiplicities $n_i$, the primeness assertion follows.
