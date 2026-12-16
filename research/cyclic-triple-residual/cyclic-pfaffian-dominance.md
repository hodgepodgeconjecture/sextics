# Graded Pfaffians of all sizes plus one product

Use the [92-coefficient family](cyclic-complete-intersection.md#tests-on-bases-that-contain-the-exact-target). Write $S$ for the polynomial ring in $(u,v,T,x,y,w)$ graded by ordinary degree and by the order-six character
$$
                         (2,0,0,3,3,1)\pmod 6 .
$$
The [protected sextic](../../data/cyclic-triple-residual/instance.rec) and the Fermat sextic belong to $S_{6,0}$. All their coordinate restrictions in positive projective dimension are smooth by reduction at five, and all their pure powers are nonzero. The same conditions hold on an open set $\mathcal U$ of this coefficient space. The [arithmetic graph](cyclic-complete-intersection.md#a-graph-test-for-monomial-velocities) makes one generic nonzero pairing in the invariant residue sector sufficient. This motivates testing the full base, then testing even those presentations of smaller image that meet $\mathcal U$.

## Results and scope

Consider
$$
 \Phi(M,q,h)=\operatorname{Pf}(M)+qh,\qquad
 M_{ij}\in S_{(r_i+r_j)/2,\,l_i+l_j+b},\qquad
 q\in S_{t,s},\quad h\in S_{6-t,-s}.
$$
Here $M$ is skew of even size $n$, the integer $r_i$ have the same parity and sum to 12, and $\sum l_i+nb/2=0$ modulo six. All nonzero entries have **positive** degree. Entries of nonpositive degree are set to zero. Both factors have positive degree. Vary all coefficients in these spaces. Row degrees can be unequal or negative. These are character and degree assumptions on a presentation. They need not hold for a presentation of a symmetric polynomial.

* For **every $n\ge6$** the image has dimension at most 91. In particular no such family dominates the 92 coefficients. This includes determinant blocks in a skew matrix.
* Suppose the image meets $\mathcal U$. At a **general presentation** the tangent space fixing the sextic is spanned up to codimension at most one by explicit rational motions, apart from four entries in the enumeration. In those four the product has a fixed linear factor $u$ or $w$ up to scalar. The usual construction of a curve by cutting a Pfaffian surface by one of $q,h$ has zero two-form trace in both situations, with the properness qualifications below.
* For $n=4$ this is the four-product problem. At general presentations meeting the same open condition, either a product has a fixed linear factor of the indicated kind or the rational motions span the **entire** vertical tangent space. For the customary four cuts this again gives zero trace. This part independently tests the phenomenon reported for complete intersections in [discussion 155](https://github.com/hodge-computer/sextics/discussions/155).

The motion result concerns the general point of the **whole presentation space** of a type. A smaller locus where the rank drops, curves defined only after a finite cover of a presentation fiber, a different character hypothesis or a different formula for $F$ require separate work. In particular a rank bound on the coefficient image alone cannot exclude the [arithmetic plane](cyclic-two-parameter-simplicity.md). Nothing here excludes a certificate on the fixed member.

## Reducing the degrees and labels

Use zero-based indices and sort $r$. A perfect matching with positive entry degrees is necessary. Without it the image consists of products. It gives $n=2m\le12$ and $r_{m-1}+r_m\ge2$. Also
$$
                 r_i+r_{n-2-i}\ge2 \qquad (0\le i<m-1).
$$
Otherwise the first $i+1$ rows have to match exactly the last $i+1$ rows. The Pfaffian is a determinant times a smaller Pfaffian, both of positive degree, up to sign. A sum of two products of positive-degree forms is singular in $\mathbb P^5$, since the four factors have a common zero. Zero specializations of factors do not help.

If $r_{m-1}\le0$, only the cross block between the two halves contributes, and the Pfaffian is its signed determinant. Subtract $r_{m-1}$ from the first half and add it to the second. This gives even integers with $r_{m-1}=0$ in the new list, preserving all cross degrees. The twist $b$ can be absorbed into the second half of the labels. Any changes to the unused block are irrelevant to the product map. The entries in that block can move freely. For the motion argument in the original matrix, the operations on the cross block from within either half are unchanged. A row operation adding a second-half row to a first-half row is impossible by degree, and one in the other direction does not change the cross block.

Consequently we can use $r_{m-1}\ge0$. Summing the displayed inequalities and using $r_{n-1}\ge 2-r_0$ gives $12\ge n-r_0$. This proves the finite lower bound $r_0\ge n-12$ used in the [replay](cyclic_pfaffian_dominance.py). When $r_{m-1}>0$, a common shift of the labels reduces $b$ to 0 or 3. Sort labels within each equal-degree block. Simultaneous shift by 3 preserves the spaces, so keep a first block lexicographically at most its shifted sorted version. Ties can give duplicate cases. Interchange the factors to take $1\le t\le3$, retaining $s=0,1,2,3$ at $t=3$. An identically missing product for the dominance test is already covered by setting one factor of an available product to zero. For the general motion statement we require both factor spaces to be nonzero.

## Open conditions

On an axis of grade $g\in\{0,1,2,3\}$ the product can supply a pure sixth power only if $tg=s$ modulo six. To test the Pfaffian, put $p_i=2l_i+b-gr_i$ modulo twelve. Rows must pair in inverse residues, with degree sums at least two. The two lists in inverse residues have to have equal size, and a self-inverse list must have even size. Matching the smallest remaining degree to the largest allowed one is sufficient by exchange of partners. This is also valid for a self-inverse list.

For a coordinate restriction, keep edges admitting a nonzero monomial there. In the union of all perfect matchings, call an edge forced if it belongs to every matching.

1. On $u=w=0$, on $u=v=T=0$ and on $x=y=w=0$, require at least one matching. If $qh$ vanishes identically there, reject a forced edge. Otherwise the restriction would be zero or factor, contrary to smoothness in projective dimension at least two.
2. On $u=0$ and on $w=0$ require a matching and a connected union of matching edges. A disconnected union factors the Pfaffian into positive-degree Pfaffians by blocks. Even adding the product gives a singular hypersurface in $\mathbb P^4$.

These are necessary tests. Passing them does not certify that a smooth member exists.

## Two ranks in opposite roles

Discard entries outside all perfect matchings in the unrestricted variables. The map ignores them identically, and their motions are affine lines. Let $N$ be the number of remaining scalar parameters including both factors. The following vertical vectors are derivatives of rational families defined through general presentations.

* Make an elementary row operation with its simultaneous column operation. For adding row $j$ to row $i$ the multiplier has degree $(r_i-r_j)/2$ and weight $l_i-l_j$. Take all monomials. Use opposite scalings on rows $i$ and 0 for the diagonal operations. These congruences have determinant one and respect the spaces, including the zero entries imposed by degree.
* Add a monomial multiple of $q$ to one matrix entry and subtract the same multiple of its signed Pfaffian cofactor from $h$, or interchange the factors. The Pfaffian is linear in that entry. The complementary degrees and weights are correct.
* Scale $q$ and inversely scale $h$.

Compute the rank of the first two sets **projected to matrix entries**. Entries ignored by the map can be set to zero at the test point. If the projected rank is at least $k$, the full vertical rank is at least $k+1$ by the last scaling, provided both factor spaces are nonzero. These conclusions hold generically from nonzero minors. The determinant identity and the compensating changes to the factors hold before projecting.

For a second rank, take the differential of $\Phi$. Its columns are signed submaximal Pfaffians times available monomials and multiples of the two factors. Write $L$ for a lower bound on this rank. Both $k$ and $L$ are obtained from ranks over $\mathbb F_{1009}$ at specified reproducible points. Each is used **only as a lower bound** on a generic characteristic-zero rank. All vectors and identities are integral before reduction. It follows that
$$
 \dim\overline{\operatorname{im}\Phi}\ \le\ N-k-1,\qquad
 \operatorname{codim}_{\ker d\Phi}(\text{rational motions})
          \ \le\ N-k-1-L.
$$
The first inequality uses characteristic zero. The two bounds are valid together on a dense open of an irreducible affine parameter space. The replay checks the first right side is below 92 for every surviving pattern with $n\ge6$.

## Consequences for curve families

At a general presentation take the fiber fixing $X=V(F)$, on its smooth open, and its component through that point. A holomorphic two-form on a smooth projective model of this component annihilates every displayed rational motion. Indeed each operation gives a rational map from the component times $\mathbb P^1$ to the component, equal to the identity at the initial parameter. Pull back the form on smooth projective models. It extends over indeterminacies by regularity in codimension one, and every such form on the product comes from the first factor. Contract at the initial parameter. Consequently when the second bound is at most one the form is zero. This applies to the two-form obtained from any algebraic curve correspondence defined over the component by closing it in the product with $X$. It covers the full cycle of a generically proper Pfaffian construction and in particular a smooth integral family. A choice of just one component made after ramified base change need not descend.

Here is a separate fixed-factor argument. Let $H$ be $u=0$ or $w=0$ with $X\cap H$ smooth. Any curve correspondence supported there has zero trace on $(3,1)$ by restriction to that threefold. Indeed $H^4(X\cap H)$ has type $(2,2)$ by weak and hard Lefschetz. For an ambient surface family $Y$ on which $F=qh$ with $q$ defining $H$, the same holds for the cycle of the complementary cut by $h$ whenever it cuts properly. Remove components of $Y$ contained in $H$, whose cuts already have zero trace. On the rest $q$ and $h$ both cut properly. Their two cycles add to $X\cdot Y$, whose trace vanishes by the projection formula through $\mathbb P^5$ since the Gysin image of a $(3,1)$ class in $H^6(\mathbb P^5)$ is zero. The cycle identity holds on the parameter open, which suffices for the pairing. Apply this to the surface given by the submaximal Pfaffians after deleting a row and column, or to the three remaining equations for four products. The expansion of the Pfaffian gives the required equation on that surface. Assume a pure surface cycle and the indicated proper cuts.

## Counts and replay

In the table, the third count in each row is the number of patterns left after pure powers, including choices of product. The next five entries are successive exclusions by coordinate restriction, in the order above. The last three counts partition the survivors by the second bound. The column $>1$ consists entirely of fixed linear factors.

| $n$ | degree lists | row labels with twist | pure | $u,w$ | $u,v,T$ | $x,y,w$ | $u$ | $w$ | 0 | 1 | $>1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 50 | 98666 | 3546 | 1167 | 964 | 610 | 61 | 61 | 657 | 26 | 0 |
| 8 | 32 | 533781 | 1870 | 364 | 537 | 463 | 51 | 51 | 394 | 6 | 4 |
| 10 | 11 | 496762 | 276 | 46 | 82 | 82 | 0 | 0 | 66 | 0 | 0 |
| 12 | 2 | 19222 | 46 | 0 | 2 | 2 | 0 | 0 | 42 | 0 | 0 |

For four products, order within each pair as above and take the 2,380 multisets of four from 14 pair types. On a coordinate subspace with $a$ remaining variables, twice the number of products that can survive there must be at least $a$. Otherwise all their factors have a common projective zero, or a pure power is missing. This leaves 155, of which 66 have a fixed linear factor. All other 89 have motion bound zero. To realize any three pairs by a size-four Pfaffian, prescribe the three entries incident to row 0. Take $r_0$ equal to the sum of these three entry degrees minus six. For entry labels $a_1,a_2,a_3$ take $b=0$ or 3 of the parity of their sum and solve $2l_0=\sum a_i-b$ modulo six. The remaining row data follow, the opposite pairs are complementary and a sign is absorbed in one entry.

Run from the repository root with assertions enabled.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_pfaffian_dominance.py
~~~

Append `--audit` to repeat with prime 65,521 and different coefficients. This gives the same counts. The ranks and finite enumerations are exact checks. The geometric arguments are mathematical proofs for review. No Lean verification of a certificate is claimed.
