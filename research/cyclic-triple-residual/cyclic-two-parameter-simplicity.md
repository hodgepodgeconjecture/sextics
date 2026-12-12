# One generic relation suffices on a two-parameter family

Write $(u,v,T,x,y,w)=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$. With $F_0$ the sum of the six sixth powers, put
$$
\begin{aligned}
S&=u^3vxy+u^3T^3+u^2xyw^2+uvy^3w+uT^3yw+vT^3xy,\\
B&=v^3T^3-x^3w^3+uv^3xw+vT^3x^2-v^2x^4-u^2xyw^2,\\
F&=F_0+sS+tB .
\end{aligned}
$$
The [protected sextic](../../data/cyclic-triple-residual/instance.rec) occurs at $(5/7,0)$. Here $s,t$ are deformation parameters, independent of the octic denominator coordinates. Use the numerator weight
$$
 \operatorname{wt}(a)=(a_2\bmod3,\ a_0+2a_5\bmod3,\ a_3+a_4+a_5\bmod2).
$$
Let $V=V_1\oplus V_2\oplus V_3$ have the monomial labels $0\le a_i\le4$, $|a|=6k$, $\operatorname{wt}(a)=(0,0,1)$ in layer $k$. These sizes are $41,119,26$. The frame includes $A=u^3x^3$ in $V_1$.

**Theorem.** Over $K=\mathbb C(s,t)$ the only subspaces of this frame stable under the two Griffiths connection operators below are zero and the full 186-dimensional frame. Consequently, one nonzero vector of coefficients $(c_a)$ with
$$
 \sum_{k,a\in V_k} c_a\, k! Z^a/F^{k+1}
     =\operatorname{div}_Z W + R,\qquad R\text{ regular at }(F)
 \tag{1}
$$
for a rational six-component field $W$ gives a certificate for the exact protected instance. The sum indexes the labels in each layer. A finite algebraic extension of $K$ is allowed in (1). The same criterion works on polynomial families of invariant sextics with these two derivatives at Fermat and the protected sextic as a member. Additional parameters and higher-order terms are allowed.

This is a mathematical reduction. Finding a nonzero generic vector in (1) remains open. The proof adapts the [upstream arithmetic argument](../../data/quadric-contact-residual/solution.md) to unequal end dimensions and uses alternating rational row reductions in the middle. The [five-direction calculation](cyclic-five-direction-growth.md) required separate spanning on both sides. The two new middle maps have combined ranks only 81 and 52 on their respective sides.

## Connection and reduction at Fermat

Use formal polynomial symbols of degrees divisible by six with relations
$$
 [F_i H]=[\partial_i H],\qquad F_i=\partial F/\partial Z_i .
$$
Here $H$ has degree $6k-5$ for a left side of degree $6k$. Interpret $[P_{6k}]$ in characteristic zero as $k!P_{6k}/F^{k+1}$ modulo divergence. The relation follows by differentiating $(k-1)!H/F^k$. Parameter differentiation acts by $\nabla_d[P]=[dP-(dF)P]$. This operator preserves the relations since it commutes with every $\partial_i-F_i$. The space of relations (1) is stable because parameter differentiation commutes with spatial divergence and preserves regularity at $(F)$.

Here is a construction of the connection matrices regular near the origin. In each required degree through 24 and the specified weight, take the box monomials and, for each monomial outside the box, replace a factor $Z_i^5$ by $F_i/6$, choosing one such $i$. These columns give a square matrix equal to the identity at Fermat. Invert it and apply the symbol relations recursively to lower the degree. The box is empty in degrees zero and 24 in this weight. This gives regular matrices on $V$ realizing the two operators, with only finitely many polynomials inverted, all units at the origin. This construction and the symbol equalities make sense after reduction at good primes. The factorial interpretation is used only in characteristic zero.

At Fermat the symbol quotient has independent box labels in every characteristic above six. Indeed each exponent $6q+b$, $0\le b<6$, reduces to $b$ with multiplier
$$
 f(q,b)=\prod_{j=0}^{q-1}\frac{b+1+6j}{6}
$$
and gives zero for $b=5$. Apply this rule in the six coordinates independently. The resulting linear map kills every monomial relation $6Z_i^5 H-\partial_iH$ and fixes every box label. This proves independence even at high pole orders.

For $d=\partial_s$ or $\partial_t$, in characteristic $p>6$ the $p$-th iterate is linear over the coefficient ring since $d^p=0$. On constant labels it gives multiplication in symbols by $-(dF)^p$. For a linear family this is the binomial formula. For a polynomial family expand $(d-dF)^p$ on 1 by partitions of $p$ labeled differentiations, with a block of size $j$ contributing $-d^j F$. Cyclic permutation kills every orbit except the singleton-block partition and the one-block partition, and $d^p F=0$. The connection intertwining holds on every iteration, so the Fermat detector computes the actual matrix iterate evaluated at the origin.

For an input exponent $a$ and a term of exponent $e$ in the velocity, reduce $a+pe=6q+b$ in each coordinate. The factor vanishes precisely when $6\mid a+1+ph$ for some $0\le h\le e$. The endpoint $h=e$ means $b=5$. An earlier hit gives one of $b+1+6j$ divisible by $p$, and conversely, by subtracting it from $a+1+pe$. Thus at $p=6m+1$ the surviving step is $a\mapsto a+e\le4$, and at $p=6m-1$ it is $a\mapsto a-e\ge0$. The nonzero factors are endpoint ratios. Put
$$
 g_\pm(x)=\prod_{r=0}^{x-1}\prod_{j=0}^{m-1}\frac{r+c_\pm+6j}{6},
 \quad c_+=2,\quad c_-=1 .
$$
Splitting $q=me$ into $e$ blocks gives $g_+(a+e)/g_+(a)$ and $g_-(a)/g_-(a-e)$ respectively. Each $g_\pm$ is nonzero for $0\le x\le4$. The product over coordinates gives a **single diagonal change of basis** for both velocities at that prime. After that change and an overall minus sign, the two iterates at Fermat are the ordinary forward box shifts for $S,B$ at split primes and their transposes at inert primes. All velocity coefficients here are integers.

## Spreading a subspace and comparing opposite primes

Let $U$ be a stable rational subspace. Intersect it with the free frame over the local ring at the origin. This finite module is stable, and the ideal of its maximal nonzero minors is stable under parameter differentiation. In fact, differentiating a generator matrix gives a combination of its columns plus the connection matrix acting on its rows. The determinant rule gives the assertion. A nonzero differential ideal in this local ring contains a unit by differentiating a lowest-order term in characteristic zero. Thus the module is a direct summand near the origin, with its full rank at Fermat.

Spread its local basis, stability identities, inverted denominators and ranks at the origin to a finitely generated coefficient ring. Preserve ranks by including inverses of chosen nonzero minors. This applies also to both end projections, the annihilator, and the coordinate supports of any specified nonzero vectors at the origin. Concretely, clear the finite identities and inequalities using inverse variables, take an algebraic-number solution by the Nullstellensatz, and reduce away from finitely many primes. Both prime classes occur arbitrarily far out. Only the finite subspace data are spread. The characteristic-zero rational primitive in (1) need never be reduced. The specialized fiber is stable under the evaluated prime iterates by their coefficient linearity.

In row-vector notation let $L_i:V_1\to V_2$ and $N_i:V_2\to V_3$ be the shifts for $i=0,1$ corresponding to $S,B$. The [replay](cyclic_two_parameter_simplicity.py) verifies that
$$
 \sum_{i\le j} (L_i N_j)\otimes K_{ij}
$$
has rank 1,066 modulo 101 and 109 for the same explicit binary $26\times41$ matrices. Its determinant is a nonzero integer and hence is nonzero at all sufficiently large primes. Restrict this injection to 26 copies of any subspace $E\subseteq V_1$. The span of its two-step images has dimension at least $26\dim E/41$, strictly greater if $0<\dim E<41$ by coprimality. The transposed matrix gives the reverse estimate on $V_3$.

Write $a,c$ for the two end projection ranks of the Fermat fiber of $U$. At a split prime the composites send the first projection into the pure last layer of $U$, so $c/26\ge a/41$. At an inert prime the reverse argument gives $a/41\ge c/26$. Thus both projections are zero or both are full. In the full case the pure last layer is contained at split primes and the pure first layer at inert primes. Spreading the annihilator projection ranks then shows that the characteristic-zero annihilator at Fermat has both projections zero.

It remains to exclude a nonzero vector confined to the middle in either the zero-projection subspace or the full-case annihilator. Fix such a vector and preserve its support in the two reductions. At one prime it must lie, up to nonzero coordinate scalings, in the column kernel of the vertical stack of $L_0,L_1$. At the opposite prime the test uses the vertical stack of $N_0^{\mathsf T},N_1^{\mathsf T}$. The roles switch for the annihilator. This uses stability of the whole reduced subspace or annihilator confined to the middle.

Start with all 119 columns. On the surviving columns of either test, a coordinate unit row in the rational row span forces that coordinate to vanish. Its row identity persists outside finitely many primes, and a diagonal scaling preserves the zero. Alternating the tests leaves
$$
119,\ 108,\ 99,\ 87,\ 82,\ 76,\ 71,\ 61,\ 51,\ 31,\ 19,\ 10,\ 5,\ 1,\ 0 .
$$
This argument transfers only support between primes. It never identifies their coefficients or diagonal gauges. Thus the subspace is zero or full. A single velocity cannot pass this particular end test since its square maps 41 dimensions into 26.

## From the relation to the protected certificate

For (1) over a finite extension, normalize a nonzero coordinate to one and take normalized field trace. Spatial derivatives commute with trace, and smoothness gives geometric irreducibility, so regularity along $F$ survives trace. This produces a nonzero vector over $K$. Simplicity gives (1) for $A/F^2$.

For clarity, one can specialize this last assertion entirely at the generic point of the affine cone. Take $h=F$ as the last coordinate, keeping $z_0,\ldots,z_4$ fixed. Its derivative $F_5$ is nonzero at the generic point. In the completion along $h=0$, lift the residue field $L=\operatorname{Frac}(K[Z]/(F))$ by implicit expansion of $z_5$ over $K(z_0,\ldots,z_4)$. The coefficient of $h^{-1}$ in the density in the new coordinates is
$$
 r=\left.\frac{\partial_5(A/F_5)}{F_5}\right|_{F=0}.
$$
The coefficient from a divergence is a sum of the five tangential derivatives in $L$, by change of variables for a top differential and extraction of the residue. The $h$ derivative contributes zero, as does a regular density.

Restrict the resulting finite rational identity to a general parameter line through the protected point. At its special fiber the same implicit expansion, now in the parameter of the line, gives Laurent series over the fixed hypersurface field. Indeed $F_5$ stays nonzero there, so the algebraic root lifting the special $z_5$ is unique. The five derivatives act coefficientwise by uniqueness of separable extension. Extracting the constant coefficient specializes $r=\sum_{i<5}\partial_i^{\rm tan} U_i$ even if some $U_i$ have poles in the parameter. This is the [specialization argument](../../docs/01-certificates.md#specialization) on the cone.

At the fixed fiber take the degree $-4$ part of each $U_i$ by Laurent expansion under $Z\mapsto\lambda Z$. This suffices because $r$ has degree $-5$ and $\partial_i^{\rm tan}=\partial_i-(F_i/F_5)\partial_5$ lowers degree by one. Each extracted coefficient is a fraction of homogeneous polynomials on the cone and lifts to a homogeneous fraction regular at $(F)$. With these lifts set
$$
 v=(A/F_5)e_5-\sum_{i<5} U_i(F_5 e_i-F_i e_5).
$$
Then $v(F)=A$ and $\operatorname{div}v=\partial_5(A/F_5)-F_5\sum\partial_i^{\rm tan}U_i$ vanishes modulo $F$. The field has degree one. Clearing its admissible homogeneous denominators gives exactly the [required identity](../../formal/README.md).

## A sufficient geometric input

For this plane it would suffice to find an irreducible algebraic family of smooth connected curves over a parameter variety mapping smoothly to the plane near one point, and **two actual vertical motions** $v,w$ there, with
$$
 \operatorname{Tr}_C\big(v\wedge w\wedge\delta_C(Z^a|_C)\big)\ne 0
$$
for **any one** of the 41 first-layer labels. Take the point over a smooth sextic. Here $\delta_C$ is the boundary map for the normal sequence of the curve in the sextic in projective space. The two motions vary the curve while fixing the sextic. Smoothness of the parameter map and openness of the nonvanishing give such a trace over very general parameter values. Tangent vectors in an obstructed Hilbert scheme alone do not suffice.

Indeed take a very general complex member. The [curve-family support criterion](../../docs/03-geometric-support.md#two-forms-on-curve-families) gives a correspondence from a projective surface and a divisor-supported $(1,3)$ class pairing nontrivially with the input. Project this class to the inverse of the residue character of the input using the finite diagonal group. The pairing is unchanged, since the group preserves integration. The projected class stays supported on the union of the translates of the support. Its complex conjugate is a nonzero supported $(3,1)$ class in the input character. The residue character includes the determinant of the ambient coordinates, which is common to all numerator labels. The holomorphic four-form has different character because the constant numerator has weight zero. Griffiths reduction therefore identifies this entire $(3,1)$ space with the 41 first-layer residues at a very general member, by the box basis at Fermat and openness.

By the [prescribed-support theorem](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity) this linear combination admits a certificate. Choose the complex parameter values algebraically independent over $\mathbb Q$. Fix the degree of this one certificate, normalize one nonzero label coefficient to one, and express the certificate and nondivisibility of its denominator by $F$ as finitely many polynomial equalities and open conditions. The coefficients of this system are defined over $\mathbb Q(s,t)$. Nonemptiness after embedding in $\mathbb C$ gives a point over a finite extension of $\mathbb Q(s,t)$, hence over a finite extension of $K$ after base change. The certificate yields (1) by the divergence identity. This supplies the required generic relation, without requiring the original input label itself to be supported.

## Consequence for the previous octic search

Suppose an algebraic family of octic certificates for $A$ dominates this parameter plane. Its denominator may vary, and a finite extension is allowed. All iterated connection derivatives of the source vector span the frame, since their span is stable and nonzero. Differentiate the given primitive and reduce the symbols. Spatial poles of the primitives stay on $D F=0$, and the error terms regular along $F$ stay regular there with denominators supported on $D$. These homogeneous identities give zero residue class off $D$ for every first-layer label. Indeed a homogeneous vector of degree $-5$ gives the corresponding projective primitive by contracting with the Euler field, and parameter and reduction operations preserve the degree. The [prescribed-support theorem](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity) therefore supplies certificates with denominator $D$ for each such label at a very general complex member. One may work over a finitely generated coefficient field of definition and embed the parameters as algebraically independent complex numbers.

In particular $D$ must annihilate both $u^3x^3$ and $T^3y^3$ modulo the Jacobian ideal by the first certificate equation. At the protected point, multiplication by these two labels on the 79-dimensional invariant degree-eight Jacobian piece has ranks at least 78 and 55 individually, and **joint rank 79**, by the replay at both 101 and 109. The [earlier degree-eight calculation](first-octic-direction.md) gives rank 950 out of 951 for the first label on the entire degree-eight piece, with its unique kernel line invariant. Thus the joint map is injective on **all 951 dimensions**, allowing arbitrary mixtures of characters.

The quotient dimensions agree with the Fermat counts by smoothness and the regular sequence of partials. Joint injection is open, so $D$ belongs to the Jacobian ideal generically. It stays there in every nonzero coefficient limit at the protected point by constant rank of the Jacobian subbundle. The same holds after rescaling and adding multiples of $F$.

Thus **no certificate on the surviving invariant five-component chart can arise as such a limit of degree-eight certificates**. The [zero-scalar proof](octic-five-component-zero-scalar.md) requires a nonzero Jacobian class there. This separates the two searches. An isolated solution at the fixed point, a family on a smaller locus, or a higher-degree support remains possible.

Run from the repository root

~~~sh
export OPENBLAS_NUM_THREADS=1
python research/cyclic-triple-residual/octic_source_lift.py
python research/cyclic-triple-residual/cyclic_two_parameter_simplicity.py
~~~
