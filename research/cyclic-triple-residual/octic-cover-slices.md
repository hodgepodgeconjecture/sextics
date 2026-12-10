# An invariant octic must mix components in its cover coefficient

Write the remainder of the denominator as $d+X_2^3 e$ modulo the pinned sextic. In the [first-equation parametrization](octic-cover-coefficient.md), let $t$ be the scalar of the distinguished lift and write $e=t e_*+L(V)$. Here $V$ is an invariant cubic vector field on the six coordinates and $L(V)$ is the quintic coefficient of $X_2^3$ in the remainder of $V(F)$.

For each coordinate $Z_i$, let $U_i$ be the image of $P\mapsto L(P\partial_i)$ on all weight-compatible cubics $P$. **Every fully diagonal-invariant octic certificate over the complex numbers must satisfy**
$$
              e-t e_*\ \notin\ \bigcup_{i=0}^{5} U_i.
$$
This allows every base-octic adjustment compatible with the first identity and the prescribed cover coefficient. In particular one may change the other field components by any combination whose total cover coefficient vanishes. The statement also covers the Jacobian slice $t=0$.

## The six component tests

Include the known first lift, a rational basis of the 14-dimensional kernel of $L$ in Euler-reduced coordinates, and independent columns giving the whole image $U_i$. For the latter, take all monomial fields on the single component *before* removing Euler multiples. Euler multiples change the denominator by a multiple of $F$ and leave its cover remainder unchanged. This constructs exactly the preimage of $U_i$ in the first-equation parameter space modulo Euler multiples.

| Component | $\dim U_i$ | Homogeneous parameters | Quotient dimensions in degrees 3, 4, 5 at 101 |
| --- | ---: | ---: | --- |
| $X_0$ | 5 | 20 | 60, 1, 0 |
| $X_1$ | 8 | 23 | 527, 42, 0 |
| $X_2$ | 4 | 19 | 164, 34, 0 |
| $Y_0$ | 8 | 23 | 483, 11, 0 |
| $Y_1$ | 8 | 23 | 782, 4, 0 |
| $Y_2$ | 6 | 21 | 224, 7, 0 |

## The two smallest mixed-component images

For each pair of coordinates, concatenate all monomial columns on both components and take their rank over the rationals. Among the 15 pair images the smallest dimension is nine. Exactly two pairs have that dimension. Both sums are excluded in their entirety, again allowing arbitrary kernel corrections and $t$.

| Cover-coefficient image | Homogeneous parameters | Quotient dimensions in degrees 3, 4, 5 at 101 |
| --- | ---: | --- |
| $U_{X_0}+U_{X_2}$ | 24 | 872, 61, 0 |
| $U_{X_0}+U_{Y_2}$ | 24 | 848, 40, 0 |

Here the coordinate names in the subscripts specify the corresponding $U_i$. Both degree-five tests span all 98,280 quintic monomials in the 24 parameters. The unique pair of dimension ten is $U_{X_2}+U_{Y_2}$. Its full preimage has 25 homogeneous parameters.

## Three further mixed-component images

The full images of dimensions ten and eleven are also excluded. Each test allows all 14 kernel adjustments and the distinguished scalar $t$. Together with the two nine-dimensional images, this excludes five of the 15 coordinate-pair sums over the complex numbers.

| Image | Homogeneous parameters | Calculation over the field of 101 elements |
| --- | ---: | --- |
| $U_{X_2}+U_{Y_2}$ | 25 | Two pure cubes vanish in the 968-dimensional cubic quotient. After setting their coordinates to zero, a third vanishes in the 690-dimensional quotient. The last 22 coordinates give dimensions 613, 121, 0 in degrees three through five. |
| $U_{X_1}+U_{Y_2}$ | 26 | Three pure cubes vanish in the cubic quotient of dimension 1259. The last 23 coordinates give dimensions 853, 512, 0. |
| $U_{X_1}+U_{X_2}$ | 26 | For $t=0$, three pure cubes vanish in the cubic quotient of dimension 1068. The remaining 22 coordinates give dimensions 615, 72, 0. For $t\ne0$, two linear equations leave 24 coordinates with dimensions 427, 0 in degrees three and four. |

For the last open chart, compute the entire degree-two space of forms $q$ with $tq$ in the cubic relation space. It has dimension 144. Take its subspace of multiples of $t$ and cancel $t$ once more to obtain the two linear equations. Every division takes place on the indicated open chart. A vanishing coordinate cube permits restriction to its hyperplane at geometric points in the special fiber. These steps exhaust the projective special fiber for each pair. A characteristic-zero projective solution of the original integral equations would specialize to a geometric solution at 101 by properness. This argument transfers emptiness of the complete fiber.

## Additional mixed subspaces

We also checked seven subspaces that allow three specified cover directions at a time with all 14 kernel corrections and arbitrary $t$. Choose the first 21 independent columns in the ordered, Euler-reduced monomial basis and partition them into consecutive triples. In this order the dimensions of the degree-three quotients are 12, 5, 39, 13, 72, 0, 0. The third triple has degree-four dimension 3 and degree-five dimension zero. Every other triple already has degree-four dimension zero.

There is a mixed test guided by the explicit [coprime Fermat pair](octic-fermat-shears.md). Allow $V=P\partial_{X_1}+Q\partial_{Y_1}$ with both cubics independent of $X_1,Y_1$ and with the required weights. This gives three monomials for $P$ and two for $Q$. Their cover coefficients are independent. With the entire kernel and $t$ included, the resulting 20-parameter system has quotient dimensions 80 and 0 in degrees three and four at 101. Thus no complex certificate can have its cover correction in this particular mixed image either. This concerns the coefficient subspace defined over the rationals. The separate result at five follows the residue pairs through the first infinitesimal lift.

## Equations and field comparison

On each subspace write the basic denominators and first-equation numerators as $D_a,N_a$. For any numerator with denominator $\sum s_a D_a$, the second equation gives
$$
 B_{\sum s_aD_a}\big(\sum s_aN_a+\sum k_j K_j\big)=FC,
 \qquad B_D(N)=D\operatorname{div}N-N(D),
$$
where $K_j$ are all the compatible degree-nine Koszul syzygies. At 101 the gradient map on 939 numerator coefficients has rank 777 and the 162 syzygies are independent. Projection to the source weight suffices for an invariant denominator. Thus the test includes every numerator for a fixed denominator in these subspaces.

Treat the products $s_a k_j$ as independent. Eliminate their columns together with the multiples of $F$ to get necessary quadrics in $s$. The replay performs this elimination over the rationals and independently over the field of 101 elements. It verifies that the eliminated columns have the same rank in both fields and that the two sets of quadrics span the same row space after reduction. A missing graded piece of the quotient at 101 means the corresponding integral products have a nonzero maximal minor modulo 101. They therefore span the full graded piece over the rationals, ruling out projective solutions over the complex numbers. The modular test itself also rules out projective solutions on these parameter subspaces over the algebraic closure of the residue field.

To compute the graded pieces, begin with all variable multiples of the quadrics. In each subsequent degree, reduce monomials with a dependent divisor by the previous relations. Equate the reductions from each possible dependent divisor. These differences and the previous relations multiplied by variables give the entire next relation space, since the ideal is generated in degree two. The native rank routine supplies the quotient coordinates on the remaining candidate monomials. The replay checks the size bound for exact integer arithmetic in every dense dot product.

All the tested images are proper subspaces of the 21-dimensional space of cover corrections. Mixed changes outside their union and the protected certificate remain open.

## Replay

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_cover_slices.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_mixed_pairs.py
```

The [characteristic-five seed families](octic-fermat-shears.md) give explicit pairs for comparison and test the first-order lift of their shared numerators.
