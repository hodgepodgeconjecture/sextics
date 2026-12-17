# Two systems of linear equations on a finite cover

**Criterion for review at the fixed member.** Let $B$ be a smooth projective model of the [frame threefold](cyclic-prym-frame-product.md#a-normalized-frame), with the holomorphic top form $\Omega=(v_0x_1+v_1x_0)\sigma$. We allow changing this model birationally. The [wedge test](cyclic-prym-wedge.md) can be written using two short systems of linear equations in the section ring of a finite cover. No smoothness of this cover is needed in the sufficient test.

Take an ample line bundle $H$ on $B$ and four sections $h_0,\ldots,h_3$ with no common zero. They give a finite morphism $f\colon B\to\mathbb P^3$. Use column convention for $h$. Given any finite dominant map $r\colon Y\to B$ with $Y$ integral, use the pullbacks of $H,h$ without changing notation. Look for
$$
\begin{aligned}
     b_{ij}=-b_{ji}\in H^0(Y,2H),&\qquad
                h_i b_{jk}-h_j b_{ik}+h_k b_{ij}=0,\\
     c_i\in H^0(Y,3H),&\qquad
                \sum_i h_i c_i=0 .
\end{aligned}                                                        \tag{1}
$$
There is a unique $D\in H^0(Y,4H)$ with
$$
                       \sum_j b_{ij}c_j=h_iD \quad (0\le i\le3).        \tag{2}
$$
A sufficient test for a protected certificate is the single failure of interpolation
$$
           \boxed{\quad \Omega\,\operatorname{Tr}_{Y/B} D
                      \notin \sum_{i=0}^3 h_i H^0(B,K_B+3H).\quad}    \tag{3}
$$
The trace here is ordinary field trace, which gives a regular section by integrality and normality of $B$. The right side has codimension one in $H^0(B,K_B+4H)$. For a given $Y$, one can take bases of the two solution spaces of (1) and test their pairings. The entries $b_{ij}=h_i d_j-h_j d_i$ for global $d_j\in H^0(Y,H)$ can be discarded, as can $c_i=\sum_j a_{ij}h_j$ for global skew $a$ of degree two.

Conversely, if a certificate exists, then **some** such test succeeds. One can take $Y$ finite flat and normal with at worst quotient singularities, and use any sufficiently high power of an ample line bundle on the resulting $B$ with any four base-point-free sections. The [quartic version](cyclic-prym-quartic-trace.md) fixes a single target for this search. We have no successful cover in characteristic zero. Prepared with OpenAI Codex assistance.

## The three contractions

Write $g=fr$ and $T=g^*T_{\mathbb P^3}$. The pulled back Euler sequence is
$$
                  0\to\mathcal O_Y\xrightarrow{h}
                         \mathcal O_Y(H)^4\to T\to0.
$$
The bivector equations for $b$ in (1) say that locally $b=h\wedge d$ with $d$ a column of sections of $H$. For example take $d_j=b_{ij}/h_i$ on $h_i\ne0$. Such columns differ by multiples of $h$, so this is a section $\xi$ of $T$. The second system in (1) gives a section $\zeta$ of $\bigwedge^2 T=T^\vee\otimes\det T$. The determinant convention is
$$
                    c(q)=\det(h,q,\zeta)
$$
using any lift of $\zeta$ to an exterior pair in $\mathcal O_Y(H)^4$. In particular $D=c(d)$ is independent of the local lift and gives (2). Thus $D$ represents $\xi\wedge\zeta$ in $\det T=\mathcal O_Y(4H)$.

Let $\nu\in H^1(Y,T^\vee)$ be the class pulled back from $c_1(\mathcal O(1))$ on $\mathbb P^3$, represented on the four standard opens by $d\log(X_j/X_i)$ **in the pulled back cotangent bundle**, with $X_i$ the coordinates on $\mathbb P^3$. Define the two classes
$$
                  u=\iota_\xi\nu\in H^1(\mathcal O_Y),\qquad
                  v=\iota_\zeta(\nu\wedge\nu)\in H^2(\mathcal O_Y).
$$
Then
$$
                     3u\smile v
                 =\iota_{\xi\wedge\zeta}(\nu\wedge\nu\wedge\nu)
                 =\left[\frac{D}{h_0h_1h_2h_3}\right]
                          \quad\text{in }H^3(\mathcal O_Y).           \tag{4}
$$
Indeed the tensor cup cube of $\nu$ in $H^3((T^\vee)^{\otimes 3})$ is alternating, since interchanging two factors of cohomological degree one changes the sign. Contracting its exterior projection against $\xi\wedge\zeta$ gives three equal terms after expanding along $\xi$. For the second equality use the exterior product of the three logarithmic differentials with indices $01,12,23$. Its determinant on lifts to the Euler sequence has numerator $\det(h,d,\zeta)=D$ and denominator the four displayed coordinates. The opens and all their intersections are affine by finiteness, so the Čech description computes the indicated groups.

For later use the representatives for $u,v$ are respectively
$$
       \frac{b_{ij}}{h_i h_j},\qquad
       \frac{\epsilon_{ijk\ell}c_\ell}{h_i h_j h_k}
                           \quad (i<j<k,\ \{i,j,k,\ell\}=\{0,1,2,3\})
$$
with $\epsilon_{0123}=1$. They follow by the same determinants. In particular the discarded solutions give coboundaries. Equivalently these are, up to sign, the connecting maps of the Euler sequence and its exterior square
$$
          0\to T\longrightarrow \mathcal O_Y(2H)^6
                  \longrightarrow\bigwedge^2 T\to0 ,
$$
using the Euler connecting map again to pass from $H^1(T)$ to $H^2(\mathcal O_Y)$. For the second assertion lift $\zeta$ over each $h_i\ne0$ by the skew pair with row and column $i$ zero. The differences are $h\wedge d_{ij}$, where the columns $d_{ij}$ can be taken to have components $i,j$ zero. Their Čech coboundary is a multiple of $h$ with scalar $\pm\epsilon_{ijk\ell}c_\ell/(h_i h_j h_k)$ on each triple. This also follows by splicing the two exact sequences, which gives the co-Koszul complex for $h$.

## Trace and interpolation

On $B$ the Koszul sequence for $h$ tensored by $K_B+4H$ is
$$
  0\to K_B\to (K_B+H)^4\to (K_B+2H)^6\to
                   (K_B+3H)^4\to K_B+4H\to0.
$$
By Kodaira vanishing, the quotient of global sections by the right side of (3) identifies with $H^3(K_B)$, a line. The connecting map sends a section $s$ to $[s/(h_0h_1h_2h_3)]$ up to sign, as is seen by the local Koszul contractions dividing by the invertible $h_i$.

Take a smooth projective resolution $\widetilde Y$ of $Y$ and let $p\colon\widetilde Y\to B$ be the composite. Pull (4) to the resolution and multiply by $p^*\Omega$. Its Serre trace is the Serre trace on $B$ of
$$
                       \left[\frac{\Omega\operatorname{Tr}_{Y/B} D}
                                             {h_0h_1h_2h_3}\right].
$$
For example take a smooth partition of unity on $B$ subordinate to the four opens and pull it back. The Čech-to-Dolbeault representative of the top class on $\widetilde Y$ is the pullback of the partition factors and the meromorphic form $\Omega/(h_0h_1h_2h_3)$ multiplied by $D$. Integrating it over the complement of the branch and exceptional sets sums the values of $D$ over the sheets. The removed analytic subsets have measure zero and the partition factors give smooth representatives on both compact manifolds. Thus the equality holds without any assumption on higher direct images of $\mathcal O_{\widetilde Y}$.

It follows that (3) is equivalent to a nonzero pairing of the two pulled back classes in (4) against $p^*\Omega$. This implies the [threefold criterion](cyclic-prym-wedge.md) by Serre duality. It also explains the importance of regularity of the entries of (1), even when equations are found in the function field.

## Existence in the reverse direction

Suppose a smooth projective threefold generically finite over $B$ gives the nonzero pairing of the wedge criterion. Take its function field extension. After a proper smooth birational modification of $B$, arrange that the branch locus of the normalization $Y$ is contained in a simple normal crossings divisor. This follows by taking a log resolution of the complement of a dense open over which the finite normalization is étale. The new base is still a smooth model of the same frame field.

For completeness, in a small analytic polydisk of the base the étale part is a finite cover of a product of punctured disks and disks. Its monodromy is killed by simultaneous power maps of sufficiently divisible order on the punctured coordinates. Each connected sheet system therefore extends by normalization to a quotient of a polydisk by a subgroup of the diagonal roots of unity. Such quotient singularities are rational in characteristic zero. In particular $Y$ is Cohen–Macaulay, hence finite flat over the smooth base by miracle flatness. On a resolution the groups $H^i(\mathcal O)$ agree with those of $Y$. The initial nonzero pairing is preserved on a common resolution by birational invariance of the groups and the projection formula.

Now use a sufficiently high multiple of an ample line bundle on the base. Since $Y$ is finite, its pullback is ample. By Serre vanishing $H^i(Y,jH)=0$ for $i>0$, $j=1,2$. The connecting maps above give surjections
$$
        H^0(Y,T)\to H^1(\mathcal O_Y),\qquad
        H^0(Y,\bigwedge^2 T)\to H^1(Y,T)\to H^2(\mathcal O_Y).
$$
Thus the two classes in a nonzero pairing admit representatives (1), and (4) yields (3).

## A multisection formulation

On $B$ the same equations define the total space of the rank-six bundle
$$
                    f^*T_{\mathbb P^3}\oplus f^*\Omega^1_{\mathbb P^3}(4).
$$
Take any integral proper multisection, meaning a proper threefold in this total space dominant over $B$. It is finite over $B$ since the bundle projection is affine. The tautological pairing is a section of $4H$ on the multisection and provides $D$. Conversely the image of any finite $Y$ with (1) is such a multisection. Taking the image only changes the field trace by a nonzero integer factor. Thus one may search for these multisections directly, without choosing in advance a splitting type for a trace bundle or a particular degree for the extension.

## Prescribing the first solution by a curve

For the existence test one can even prescribe $b$ by a single curve incidence. Use a Weierstrass model $E\colon y^2=x^3+1$ of the elliptic curve in the [frame product](cyclic-prym-frame-product.md#the-field-test). Let $z=-x/y$ be a parameter at infinity. First try
$$
                  h_0+h_1 x+h_2 y+h_3 x^2=0 .                        \tag{5}
$$
Use any integral multisection of (5) in $B\times E$, or a finite cover with an elliptic mark satisfying it. On the affine curve put
$$
               d=(-h_1y-h_2 x^2-h_3xy,\ -h_2 x-h_3 y,\ -h_3 x,\ 0)^t .
$$
Then $b=h\wedge d$ is regular also at infinity. Indeed with $s=(1,x,y,x^2)^t$, $\psi=(z^{-1},z,-z^2,z^3)^t$ and $d=P h$ as displayed, every entry of $\psi s^t-P-z^{-1}I$ is regular at infinity. Thus $d+h/z$ is regular there on (5). The Euler connecting class of this $b$ is up to sign the pullback of the class of $1/z$ in $H^1(E,\mathcal O_E)$. It is nonzero on $E$ by the residue pairing with $dx/y$. A constant mark can be discarded. Only the second linear system in (1) remains to be solved, and one takes $D=c^t d$. This quartic example has no asserted nonzero pairing.

The same prescription works with $s_1,\ldots,s_n$ any basis of $H^0(E,\mathcal O_E(n\infty))$ represented by functions on the affine curve. Use coefficient sections $a_j\in H^0(B,H)$ and the incidence $s^t a=0$. Take $h=R a$ for a constant four-row matrix $R$ such that the four sections have no common zero. To construct $P$ choose local meromorphic functions $\psi_i$ at infinity with
$$
       [\psi_i s_j]=\delta_{ij}[1/z]\quad\text{in }H^1(E,\mathcal O_E).
$$
These exist by Serre duality. Indeed the classes of $\psi_i$ in $H^1(E,\mathcal O_E(-n\infty))$ can be chosen dual to the basis $s_j\,dx/y$, scaled by the nonzero residue of $(dx/y)/z$. Use principal parts, or the affine cover by the complement of infinity and a small affine neighborhood of infinity. Then there are functions $P_{ij}$ regular off infinity for which $\psi_i s_j-P_{ij}-\delta_{ij}/z$ is regular at infinity. Put $d=RPa$ and $b=h\wedge d$. Exactly as for (5), $d+h/z$ is regular there and $b$ gives the desired pulled back class.

Here is why these prescribed first solutions suffice if the degree of the incidence is free. The [elliptic pairing criterion](cyclic-prym-wedge.md#recovering-a-map-on-the-same-threefold) supplies a smooth generically finite witness with an elliptic map and nonzero pairing, if a certificate exists. This means the class in $H^1(\mathcal O)$ pulled back from $1/z$ pairs nontrivially against some class in $H^2(\mathcal O)$ and the pulled back $\Omega$, by conjugation and the one-dimensionality of $H^1(\mathcal O_E)$. Choose $n$ larger than the field degree of the witness over $B$. Linear dependence of the $s_j$ at the mark over the base function field gives an incidence with rational coefficients. Resolve its rational coefficient map into projective space together with the branch locus as above. This gives a base-point-free coefficient tuple for some line bundle $L$ on the new $B$, by pulling back the coordinate sections of $\mathcal O(1)$. It is harmless if the elliptic mark on the finite normalization is only rational. On the domain of the mark, (1) gives regular sections by the calculation above, so they extend by normality since properness of $E$ gives the map at every codimension-one point. The Euler class calculation holds after pullback to a common resolution carrying the mark, by equality of sections on the dense open.

Fix an ample line bundle $A$ on this final base. For all sufficiently large $m$ choose four sections of $mA$ without common zeros, possible by very ampleness and dimension three. Multiply the elliptic incidence by their linear combination against $1,x,y,x^2$, treating the latter tuple as a basis of sections of $\mathcal O_E(4\infty)$. Expand the product in the full basis of $H^0(E,\mathcal O_E((n+4)\infty))$. The new coefficient tuple has line bundle $H=L+mA$ and no common zero. At every base point the product of the two nonzero sections on the integral curve is nonzero. Four general linear combinations of the new coefficients still have no common zero, by the dimension of the image of their projective map. The mark remains on this incidence. Now $H$ is ample for large $m$ and all the necessary vanishings on the same finite normalization follow by Serre vanishing applied to the two fixed twists $r^*L$ and $r^*(2L)$ with the ample $r^*A$. Thus one can finish with the second system in (1), without changing the chosen first class.

## Verification

With Python 3.10 or later and SymPy run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_trace_bundle.py
~~~

The replay checks the signs in the two connecting maps and verifies (4) directly by the Čech identity
$$
        \frac{D}{h_0h_1h_2h_3}-3u_{01}v_{123}
          =(\delta C)_{0123},\qquad C_{ijk}=(2u_{ij}+u_{jk})v_{ijk}.
$$
It also checks the sixteen regularity conditions at infinity in (5) by the pole orders of $x$ and $y$. The cohomological conclusions and the reverse construction require mathematical review.
