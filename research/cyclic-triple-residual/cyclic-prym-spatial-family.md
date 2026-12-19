# An actual surface, propagation and the missing term

**Result for review over $\mathbb C$.** Remove just $kT^3uwy$ from the [protected polynomial](../../data/cyclic-triple-residual/instance.rec), $k=5/7$. The [spatial determinant curve](cyclic-prym-spatial-determinant.md) now gives an **algebraic surface of motions**. The complete trace detects all 32 invariant $(3,1)$ directions for the group below. These include $u^3x^3$ and 26 more directions nontrivial under rotation of $T$.

In the full 38-coefficient comparison family, differentiation gives all 104 middle directions. We obtain divisor support of the entire 168-dimensional invariant primitive system on **every smooth member** of that family. This implements the moving relation, propagation and specialization strategy of [the off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. We also give a test for the trace of a determinant on an arbitrary moving hyperplane, using only the spatial syzygies.

The omitted term breaks one symmetry. In its direction multiplication in the Jacobian ring has rank 27 on the 32 inputs. The remaining five probes have a particularly simple derivative, and the next multiplication is injective on these derivatives. The [pencil result](cyclic-prym-spatial-pencil.md) rules out simply persisting with the same hyperplanes at the protected coefficient. This is a comparison theorem and a description of the transverse problem. The [full wave equation](cyclic-prym-wave.md#the-moving-term) and the protected certificate remain open. This note and the [replay](cyclic_prym_spatial_family.py) were prepared with OpenAI Codex assistance.

## The family

Let $H=\mu_6\times\mu_3$ act on $(u,v,T,x,y,w)$ by the rows
$$
                    (2,0,0,3,3,1),\qquad (0,0,0,1,2,0).
$$
Use $G$ for the first factor and $\epsilon$ for the second. The rotation $\delta$ of $T$ by a cube root is separate. With $z=(u,v,x,y,w)$ put
$$
 \begin{aligned}
 M &= u^6+v^6+x^6+y^6+w^6+k(u^3vxy+u^2w^2xy+uvy^3w),\\
 L_0 &= k(u^3+vxy),\qquad B=uwy,\qquad
 F_\lambda=M+T^3(L_0+\lambda B)+T^6 .
 \end{aligned}                                                       \tag{1}
$$
The full space $\mathcal P$ of $H$-invariant sextics has dimension 38, with counts $17,9,5,3,2,1,1$ by increasing $T$ exponent. It contains $F_0$. Both $F_0$ and $F_k$ are smooth by reduction at five. The protected member is $F_k$, **outside** $\mathcal P$.

On the smooth open of $\mathcal P$ the invariant primitive cohomology in degree four has types $(3,1),(2,2),(1,3)$ of dimensions $(32,104,32)$. Use the Jacobian ring with volume weight $o=(3,0)$, counting the box at Fermat by the equivariant regular sequence argument. In degree six all 32 monomials of weight $o$ are already in the box, so there are no gradient relations in this weight. On $F_0$, counting the $T$ exponent plus one modulo three gives $17,10,5$ in characters $1,2,0$ on $(3,1)$, respectively. The middle counts in the same order are $41,41,22$.

## Trace on a moving hyperplane

First consider **any** smooth sextic $F$ in six variables, without group assumptions. On a smooth algebraic parameter surface with local coordinates $s,t$, let $\ell=\ell(s,t)$ be a spatial linear form. Suppose that on an open we have
$$
       F(z,\ell)=\det N+h i,\qquad
       f=T-\ell,\qquad g=\frac{F(z,T)-F(z,\ell)}{T-\ell}
$$
with $N$ a three by three matrix of quadrics and $h,i$ cubics in $z$. Assume the restricted threefold is smooth. Thus $F=\det N+h i+fg$. Use the graded tensor sum of the three matrix factorizations as in the [two-factor test with two extra products](cyclic-prym-determinant-pair.md#why-the-trace-gives-support). The last pair has degrees one and five, implemented by an offset difference of two. The scaling argument in that proof applies with these offsets as well.

Write $p=(N,h,i)$ and $K$ for the [spatial complex](cyclic-prym-spatial-determinant.md#what-the-curve-detects) over $S=\mathbb C[z]$ for this presentation, with degree-one differential
$$
                 d_1(X,a,b)=\operatorname{tr}(\operatorname{adj}N\,X)+i a+h b .
$$
That is, tensor the Gulliksen–Negård complex with the Koszul complex of $(i,h)$ and place the displayed directions in homological degree one. For a sextic numerator $A$ the complete alternating trace on $\partial_s,\partial_t$ pairs nontrivially with $A$ exactly when
$$
   \boxed{\quad
      [A(z,\ell)(\ell_t p_s-\ell_s p_t)]\ne0
                  \quad\text{in }H_1(K)_{13}.
   \quad}                                                            \tag{2}
$$
This is a syzygy since $d_1 p_j=F_T(z,\ell)\ell_j$. In particular both parameter derivatives of the hyperplane matter.

Here is the reduction. Take $\widehat K$ by extending $K$ to $S[T]$ and tensoring with the Koszul complex of $(g,f)$, in that order. The [homotopy detection proof](cyclic-prym-determinant-pair.md#detection-by-a-regular-sequence) identifies the nonzero test with that of $A L_s L_t(1)$ in $H_2(\widehat K)$, where $L$ denotes the matrix homotopies with exterior multiplication by the product variations. Multiplying by $A$ is allowed throughout the proof, since the connecting maps are linear over the polynomial ring. The final coefficient has degree 24, the socle degree for $F$, so the perfect residue pairing gives the asserted scalar test. The identification with a surface correspondence uses the [third Chern character](cyclic-prym-matrix-trace.md#identifying-the-supported-class) of the cokernel of the upper block.

Eliminate the Koszul factor for $f$ by its augmentation. This is a quasi-isomorphism since $f$ is monic in $T$ and all the remaining chain groups are free over $S[T]$. We are left with $K$ tensored with the one-step complex of $F_T(z,\ell)$. Since $H_j(K)=0$ for $j>1$ by smoothness and the spatial depth argument, the exact sequence of this cone gives an **injection** of second homology into $H_1(K)$ by taking the coefficient of the last exterior generator. In that coefficient only the two cross terms of the product survive. The generator has differential $g|_{T=\ell}$ and the corresponding variations are $f_s,f_t$. Hence the projection is (2) up to sign. Its internal degree is $6+1+6=13$, also the degree pairing with constants in the spatial duality.

## Computing the complete rank

For $F\in\mathcal P$ near $F_0$, take $\ell=t v$. The restriction at every $t$ remains in the 17-dimensional spatial system. Use the five frozen coefficients, sixth coordinate $s$ and invertible 17-column minor of the [spatial construction](cyclic-prym-spatial-determinant.md#the-family-on-the-threefold). At $F=F_0,t=0$ the point is the same algebraic lift at 13. The implicit function theorem gives an algebraic family étale locally over $(F,s,t)$. In particular **both** parameters are free for the fixed comparison member.

At the resulting presentations let $I=(I_2(N),h,i)$ with $I_2$ the two-row minors. The class of $p_s$ generates the one-dimensional weight-zero part of $H_1(K)_6$ by the spatial calculation, valid on this open by the same minor and independence from the five scalings. By the spatial duality, (2) for an invariant probe becomes just
$$
                          v A(z,tv)\ne0\quad\text{in } (S/I)_{7,o}.     \tag{3}
$$
This works equally when the sextic has terms linear and quadratic in $T$. In particular no assumption that the lifted presentation has zero $t$ derivative has entered.

To check 32 independent responses, order the probes by increasing exponent $j$ of $T$. In the one-row frame of the spatial quotient take, in block $j$, the coefficients of $t^j s^r$ starting at $r=0$ and using respectively $13,9,5,4,1$ rows. The matrix is block lower triangular since $T^j$ restricts to $t^j v^j$. In the diagonal blocks only the quotient frame on the original curve at $t=0$ is needed. With the columns left in descending lexicographic order in record order, the matrix obtained by keeping just the diagonal blocks and undoing the column permutation has determinant **2 modulo 13**. The replay uses precisely these rows. All Taylor operations and frame denominators lift by the spatial unit minors. In particular possible changes of the frame away from $t=0$ do not change the rank. This proves independence over the constants. The $u^3x^3$ test already passes at the lifted center by the [direct spatial test](cyclic-prym-spatial-determinant.md#the-rank-calculation-and-algebraic-image).

Resolve a projective model of the parameter surface and extend the cokernel bundle as a coherent sheaf on its product with the smooth fourfold. The trace on the parameter open is the indicated Hodge component of the correspondence there. Restriction detects holomorphic two-forms, and the space of probes is the entire invariant primitive $(3,1)$. Thus the surface maps onto the whole invariant top piece after projection. Equivalently the transpose on these probes is injective. The same statement holds on a dense open of $\mathcal P$ by the unit minors.

## Propagation and specialization

Over a dense smooth open of the parameter space, after a generically finite base change if needed, spread the smooth projective surface models and the correspondence. Indeed one can work first over the geometric generic coefficient point with an irreducible component carrying the rank calculation, take a projective resolution and descend the finite data to a finite extension. Shrink to make the base change étale. Project on the fourfold to the primitive $H$-invariant part by group averaging and subtracting the ambient line, and on the surface to primitive degree two using an ample class. These operations are algebraic on cohomology and do not affect the rank in the extreme types.

The image of the resulting map from primitive surface cohomology with twist $(-1)$ is a subvariation. It contains the whole $(3,1)$ part. Differentiate its sections along the coefficient space and pass to the middle graded piece. For each probe $A$ and each invariant sextic $P$ we obtain the class of $AP$ there, by differentiation of $A/F^2$ up to a common factor. At Fermat **each** of the 104 invariant middle box monomials is such a product, checked by enumeration in the replay. Surjectivity is open since the Jacobian dimensions are constant and multiplication is algebraic. The smooth coefficient open is irreducible. Thus on the geometric general member the image contains all of the middle part, and conjugation gives the other extreme. We have surjectivity in dimension 168.

To specialize, let $C$ be this projected cohomology map. Its transpose is its adjoint up to sign for the primitive polarizations. Thus $CC^t$ is invertible on the invariant primitive part, by surjectivity and nondegeneracy on Hodge substructures. A rational polynomial without constant term in $CC^t$ gives the identity there, by Cayley–Hamilton, and is zero on the other summands of degree four. These operations give actual algebraic correspondences. They have support in $D\times D$ for some proper closed $D$ in the fourfold. Indeed the original codimension-three cycles on the product with a surface project to dimension at most three. The averaging only adds translates, and subtraction of the ambient line on degree four uses the exterior square of the codimension-two hyperplane class divided by six.

For any given smooth member take a trait with that special point and general point in the open of construction, allowing finite base change. Use the closures of the correspondence and its supports. By compatibility of cycle class with specialization in a smooth proper family, the action on degree four is still the prescribed projector. In detail the group projector and hyperplane class exist on the entire family, so their action transports to the special point. The closure of a generic support is flat over the trait with special fiber still of dimension at most three. This gives divisor support on the special member. The proof needs neither a smooth parameter surface at the special member nor good behavior of every hyperplane in its pencil.

## Restoring the last term

At $F_0$ consider the variation along (1) in the omitted direction $T^3 B$. The derivative from the 32 top classes into the middle quotient has rank **27**. Its kernel has basis
$$
           C_0 R,\qquad C_\lambda=2T^3+L_0+\lambda B,\qquad
                R=x^3,y^3,w^3,uvw,Tuw.                                \tag{4}
$$
Indeed the five products with $T^3B$ vanish in the Jacobian ring since $(F_0)_T=3T^2 C_0$. These inputs are independent by their highest $T$ terms. The complementary rank is verified below.

Continue these five numerators as $C_\lambda R$, writing $R=T^{2-j}Q$ with $j=1$ for $Tuw$ and $j=2$ for the four spatial cubics. With $\Omega$ the projective volume the following identity holds on the whole smooth parameter open in (1), in residue cohomology:
$$
       \nabla_\lambda\left[\frac{C_\lambda R\,\Omega}{F_\lambda^2}\right]
                  =\frac{j}{3}\left[\frac{R B\,\Omega}{F_\lambda^2}\right].
                                                                         \tag{5}
$$
The derivative of the numerator gives $RB$. In the other term replace $3T^2 C_\lambda$ by the $T$ partial and apply Griffiths reduction. This subtracts $\partial_T(T R B)/3=(3-j)R B/3$. In this calculation the polynomial multiplying the partial is homogeneous of the required degree, so the integration by parts is projective. Formula (5) is a derivative of classes. It does not differentiate a family of supports transverse to $\mathcal P$.

At zero multiplication by $T^3 B$ on the five new numerators $R B$ has rank **five** in the Jacobian ring. Thus the second derivatives of the indicated lifts have independent middle symbols. The first derivatives in (5) have second character two and the next middle symbols have second character one. In particular one cannot account for the latter by adding first derivatives of arbitrary sections with initial value in the invariant top piece and reading only their middle symbols, which have second character two. This statement fixes the continuation (5) for the five probes.

For the rank checks the targets are degree twelve, weights $(3,2)$ and $(3,1)$ respectively. In each case take the 355 monomials, 100 in the box. For each nonbox monomial $z^m$ in the six variables take $z^{m-5e_i}(F_0)_i$ for the first index $i$ with $m_i\ge5$. The 255 columns are independent modulo both 13 and 1013. In characteristic zero they therefore span the whole gradient part by the box count. Appending the 32 or five products increases rank by 27 or five at each prime, giving the asserted lower bounds in characteristic zero. The replay also checks the five vanishings directly.

The missing term thus acts at two different derivative orders on the displayed representatives. An extension has to address this motion or construct a different relation. The comparison family has an extra symmetry throughout, so specialization within it gives no support claim at $\lambda=k$.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_determinant.py
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_family.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. The second script imports the spatial curve and normalized quotient calculation of the first. The cohomological and geometric arguments above require review separately.
