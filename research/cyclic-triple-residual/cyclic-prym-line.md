# One relation suffices on the original line

**Result over $\mathbb C$ for review.** Keep only the original six mixed monomials. With the coordinates of the [protected record](../../data/cyclic-triple-residual/instance.rec) write
$$
\begin{aligned}
 F_0&=u^6+v^6+T^6+x^6+y^6+w^6,\\
 L_*&=u^3+uyw+vxy,\qquad M_*=u^3vxy+u^2xyw^2+uvy^3w,\\
 S&=M_*+T^3 L_*,\qquad F_k=F_0+kS.
\end{aligned}
$$
Now $k$ is an indeterminate. The 186-dimensional sector $\mathcal X$ of the [two-parameter calculation](cyclic-two-parameter-simplicity.md) is already absolutely irreducible on this **one** parameter line. Thus any one nonzero rational relation in that calculation, defined generically in $k$, suffices for the original certificate at $k=5/7$. A finite extension of $\mathbb C(k)$ is allowed. The same holds for the [moving-curve test](cyclic-two-parameter-simplicity.md#a-sufficient-geometric-input), with just the one-parameter base. A relation at a single special value does not give a generic relation.

In particular take
$$
 \ell=k(r^3+rd+cd),\quad m=r^6+k(r^3cd+r^2cd+rd^3),\quad n=c^6+d^6,
 \quad b=m-\ell^2/4,
$$
$$
 D=p^2-4p^3-4n+18np-27n^2,\qquad f=(p-b)(p-m)^2D^5.
$$
An explicit sufficient test in $\mathbb C(k)(r,c,d,p)$ is
$$
 \boxed{\displaystyle\sum_{i=r,c,d,p}
    \left(\partial_i H_i-\frac{f_i}{6f}H_i\right)=
                       \frac{\ell(9n-p)}{p-b}.}
$$
This is the first $T^3$ row of the [five graph formulas](cyclic-prym-graphs.md), with a nonzero scalar dropped. All 41 labels and their combinations work in exactly the same table with $C=1$. To isolate the other graph, use $N=y^3(k L_*+2T^3)$. Its terms all belong to the box. The two rows add to $2d^3\ell(1-3p)/(3(p-m))$ because the $1/(p-b)$ terms cancel. Neither the pole supports nor the pole orders are restricted. The [original equation](cyclic-prym.md) at the fixed member uses $u^3x^3$. By the subsequent [arithmetic criterion](cyclic-prym-fixed.md), both single fractions above also suffice directly at $k=5/7$. No primitive or Lean proof has been obtained.

## Reading a flat projector from Taylor coefficients

Use a smooth projective family of sextics and a constant group of automorphisms. Take a character sector with just three Hodge pieces, ordered $(3,1),(2,2),(1,3)$, of dimensions $m,b_0,n_0$. Use the primitive polarization and complex conjugation to get a flat Hermitian form on the sector. It is definite on each individual piece up to sign. A flat complex subspace respecting the Hodge decomposition therefore has a flat orthogonal projector preserving each piece. It suffices to work on any simply connected analytic open. Transport along paths in the smooth connected locus extends a putative local projector to a neighborhood of the chosen reference point. Preservation of each Hodge filtration extends by holomorphy, and the conjugate filtration by antiholomorphy.

In flat row coordinates at a Fermat reference point the projector is a constant block matrix $\operatorname{diag}(A,B,C_0)$. On a disk about zero choose any holomorphic frame of the varying $F^3$ whose initial value is the first reference block. Left-normalize it to
$$
                 [\,I\mid D(t)\mid E(t)\,] .
$$
This is possible since the first block starts at the identity. Invariance under the projector gives
$$
         A D_j=D_j B,\qquad A E_j=E_j C_0                          \tag{1}
$$
for every pair of corresponding Taylor coefficients, with arbitrary common nonzero rescalings at each order. In particular it applies to higher derivatives that return to previously visited layers.

Suppose for some orders $1,\ldots,q$ the following hold.

* The vertical stack of $D_j$ has column rank $b_0$.
* For some $n_0\times m$ matrices $K_j$ the square matrix
  $\sum_j E_j\otimes K_j$ has rank $mn_0$.
* $\gcd(m,n_0)=1$.

The square matrix intertwines $A\otimes I_{n_0}$ and $C_0\otimes I_m$. Their ranks agree, so the ranks of the two end projectors are both zero or both full. After taking the complementary projector if needed, $A=C_0=0$. Then the first test gives $B=0$. This proves local Hodge irreducibility.

For clarity, this implies ordinary complex local-system irreducibility after any generically finite dominant base change over a smooth Zariski open. Indeed smooth projective cohomology is semisimple, and the Hodge components of a flat endomorphism are themselves flat by the fixed-part theorem applied to the fiber product. A nonzero homogeneous component would be invertible, by local Hodge irreducibility applied to its kernel and image. Its bidegree must be zero by the finite Hodge range. Every flat projector thus respects the grading. The [fixed-part argument](cyclic-prym-boundary.md#the-original-variation-after-a-finite-base-change) gives the details and references. In particular any differential subspace over the function field or a finite extension gives such a flat subspace on an open and must be zero or full.

## Computing the coefficients

For the calculation write the equation as $F_0-tS$, so $t=-k$. The sector on $\mathcal X$ has Fermat basis the [box labels](cyclic-two-parameter-simplicity.md#connection-and-reduction-at-fermat) of the three layers. Use the symbols
$$
       [P]_F=i!\operatorname{Res}(P\Omega/F^{i+1})\qquad(\deg P=6i).
$$
At Fermat each box class lies entirely in its indicated Hodge piece. Indeed the diagonal sixth roots distinguish all the box characters, and Griffiths reduction puts each character in the stated graded piece with multiplicity one. On a neighborhood the first-layer symbols still frame $F^3$, by openness and the absence of a $(4,0)$ piece in the sector.

Differentiating a row in flat coordinates means applying the Gauss–Manin derivative. The $j$th derivative of a first-layer symbol $[P]$ at zero is exactly $[P S^j]_{F_0}$. The Fermat reduction of an exponent $6a+b$, $0\le b<6$, kills the term for $b=5$. Otherwise the coefficient on exponent $b$ is
$$
                   \prod_{i=0}^{a-1}\frac{b+1+6i}{6}
$$
with division by six in **each** factor, by $[6x^5 H]=[\partial_x H]$. Apply this independently to all variables. At most $j$ powers of six occur in the denominator, since the lowest surviving degree is six.

Let $[\,A_j\mid B_j\,]$ be these unnormalized derivative rows multiplied by $6^j$, separating only the first block. Put $D_0=E_0=0$. The product rule applied to the normalization gives the integer recursion
$$
 [\,D_j\mid E_j\,]=B_j-
       \sum_{i=1}^{j-1}\binom ji A_i[\,D_{j-i}\mid E_{j-i}\,] .
$$
These are the scaled derivatives, so (1) applies. Use lexicographic monomial order within each block, increasing in the displayed coordinates. The first end matrix is zero. For $j=2,3,4$ the [replay](cyclic_prym_line.py) takes $K_j$ with ones on the diagonal $\text{column}-\text{row}=h_j$ and zeros elsewhere, using $(h_2,h_3,h_4)=(4,0,15)$. It interchanges the tensor factors in the computation to keep the matrix banded. This only permutes rows and columns. Over both $\mathbb F_{101}$ and $\mathbb F_{109}$ it obtains
$$
 (m,b_0,n_0)=(41,119,26),\qquad
 \operatorname{rank}\operatorname{stack}_{j=1}^q D_j
       =40,79,118,119\quad(q=1,2,3,4),\qquad
 \operatorname{rank}\sum_{j=1}^4 E_j\otimes K_j=1066 .
$$
Full rank of these integer matrices at either prime proves the needed full ranks in characteristic zero. The calculation requires no reduction of any proposed flat subspace.

## The auxiliary variation on the same line

For the [boundary criterion](cyclic-prym-boundary.md) put
$$
       \mathcal G=\sum_{\mathbf x} x_i^6 +k M_*+a k^2 L_*^2-R^6,
       \qquad \mathbf x=(u,v,x,y,w).
$$
Here $\sum_{\mathbf x}$ is over the five displayed variables. On $a=1/k$ the velocity is $M_*+L_*^2$. This pencil extends smoothly near $k=0$. A local graded projector for the two-variable family can be transported to a smooth point of this pencil with $k\ne0$ and then along it to the extended Fermat fiber. The box rows have the common $R^3$ factor, never changed by multiplication by the velocity. Use the same calculation on the other five exponents. Here the corresponding offsets for $j=2,\ldots,8$ are $(-7,0,-3,-6,-9,-12,-15)$. The replay gives
$$
 (m,b_0,n_0)=(8,64,23),\qquad
 \operatorname{rank}\operatorname{stack}_{j=1}^q D_j=8q\quad(1\le q\le8),
 \qquad \operatorname{rank}\sum_{j=1}^8 E_j\otimes K_j=184
$$
at the same two primes. This proves the corresponding irreducibility for $\mathcal V$ over $\mathbb C(k,a)$.

These two irreducibility results persist for any smooth connected larger coefficient family with the same character sectors containing the given pencils on a nonempty smooth open. In particular they apply to both the [arithmetic plane](cyclic-prym-plane.md) and the [three graph velocities](cyclic-prym-graphs.md). A projector may be continued to the smaller smooth locus even when that locus was excluded from the open chosen for a finite cover, because it is a local flat projector on the ambient smooth family.

## Transfer and cautions

The subspace of relations in [equation (1) of the simplicity proof](cyclic-two-parameter-simplicity.md) is stable under the single coefficient derivative. The same symbol reductions intertwine this derivative with the cohomology connection. Hence one nonzero vector of relations generates all 186. The normalization, trace descent, Laurent specialization and homogeneous reconstruction of [that proof](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate) apply without change. Smoothness at $k=5/7$ follows by reduction at five, and all open conditions for the finite traces in the generic calculation follow already from the fixed-member nonvanishings. The moving-curve criterion uses a smooth map to the line and two actual motions **within** a fiber, as before.

The [boundary test](cyclic-prym-boundary.md), its [parabolic form](cyclic-prym-parabolic.md) and the [total-space criterion](cyclic-prym-total.md) also apply on this line. Use $L=k(r^3+rd+cd)s$, $E=C=1$ in the affine cubic. The two parameter derivatives of the original argument are replaced by $\partial_k$. The finite traces, elliptic maps, all-layer symbol transformation and the projection proof use the same identities. In checking injectivity of the map $\mathcal T$ on this line one only needs its value on $T^3w^3$. At $k=0$ the top coordinate is a nonzero constant times $1/(a+1/4)$, impossible for a rational primitive under $\partial_a-\xi'/\xi$ by the [Laurent argument](cyclic-prym-boundary.md#nonvanishing-and-injectivity). Thus $\mathcal T$ is nonzero and hence injective. In fact the leading multiplication on the 33 labels has rank 32 here. Its kernel is generated by $y^3(u^3-y(uw+vx))$, whose product with $L_*$ is $u^6y^3-y^5(uw+vx)^2$. One nonzero coordinate is sufficient for the argument using $\mathcal T$.

For the three-parameter graph family the very same argument for $\mathcal T$ specializes along a general ray to Fermat, keeping $a$ independent. In the surjectivity argument for the compact part the constant coefficient of the cubic is still one and the leading coefficient is still $c^6+d^6$. None of this proves the corresponding necessary conditions for a primitive confined to the single member $k=5/7$.

## Replay

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_line.py
~~~

The replay checks the actual coefficients from the record, the Taylor reductions and both full rank tests. A separate divided-power calculation also gave the two full ranks modulo 1009 and 1013. The Hodge and specialization arguments are mathematical proofs for review. This note and the program were prepared with OpenAI Codex assistance.
