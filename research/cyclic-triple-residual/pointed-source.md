# A source-first census of smooth conics

For a smooth conic parametrized by six binary quadratics $q_i$, define the normal matrix $J$ by taking the three binary quadratic multiples of each $F_i(q)$ in binary degree twelve. Its 18 columns include four infinitesimal changes of binary frame. The embedded tangent dimension is $14-\operatorname{rank}J$. Appending the restricted source $A(q)$ tests whether the protected hypersurface deformation has a nonzero normal obstruction. If the rank is unchanged, the target-sensitive connecting class of this conic vanishes. This test precedes higher-order integration.

## Search without a plane ansatz

Over the field of 13 elements every smooth projective conic has 14 rational points. For each rational point $P$ of the protected sextic, planes through $P$ correspond to lines in the projective four-space of directions. Use the 18 diagonal symmetries preserving $F$ projectively and scaling $A$ by a unit to reduce the centers to point orbits. The checker obtains the point set from the hash-bound protected sextic, enumerates the symmetry group from its actual monomials, and verifies coverage of all point orbits.

For one center, the scanner covers the 5,259,970 lines in the direction space by unique reduced row-echelon bases. There are 30,941 ray directions. Choose a linear complement to $P$ and lift a direction $v$ into it. Tabulate all roots $k$ of $F(kP+v)=0$. For a plane represented by direction vectors $U,V$, write its points as $kP+sU+tV$. A smooth conic through $P$ has an equation
$$
 kL(s,t)+Q(s,t)=0
$$
with $L$ a nonzero linear form, $Q$ binary quadratic, and $Q$ nonzero at the root of $L$. The unique exceptional ray is the tangent ray. Every other ray has exactly one further conic point, with $k=-Q/L$. Accordingly, two empty rays exclude the plane. The optional tangent-hyperplane shortcut in the saved driver also rejects empty nontangent rays, since a curve on $F$ through $P$ must be tangent to $F$ there.

For each admissible tangent direction, fix the scalar of $L$ and use the three nonexceptional rays with the fewest roots to interpolate $Q$. Test all remaining rays. Passing gives 14 distinct points on the restricted sextic, more than the Bézout bound of 12 for a conic without a common component. This test remains valid if the entire plane lies on $F$. The parametrization $-QP+L(sU+tV)$ gives an independent check directly on the protected equation. Evaluating a binary form of degree twelve on the 14 parameters is injective, so the computed tangent and augmented ranks are exact.

Expand each conic under the 18 symmetries and deduplicate by its 14 projective points. The audit checks the number of conics through **each** rational point against the individual center tally, including points with zero conics. The replay output gives the counts by plane type, tangent dimension and source rank increase, together with one plane, quadratic and orbit size per conic orbit. A record encodes $P,U,V$ in protected coordinate order, followed by the two coefficients of $L$ and three of $Q$ (in descending powers of $s$).

The [verified census](pointed-source-f13.txt) contains 774 smooth conics in 43 orbits. The 34,266 rational points of the sextic form 2,343 point orbits. The 887 records at orbit representatives expand to 10,836 incidences, exactly $14\cdot774$. On 126 conics the restricted source is a nonzero polynomial; it still lies in the normal image on every one.

| Plane type | Smooth conics | Tangent dimension | Source raises rank |
| --- | ---: | ---: | ---: |
| Through the cyclic axis | 18 | 1 | 0 |
| Paired coordinates | 18 | 1 | 0 |
| Paired coordinates | 54 | 2 | 0 |
| All other planes | 684 | 1 | 0 |

Every smooth rational conic here has local Hilbert dimension one in the special fiber. For 720 conics the Jacobian has full rank. The other 54 are precisely the paired-plane seeds with a nonzero scalar residual in the [previous local computation](paired-plane-conics.md). The smooth-conic Hilbert scheme is of finite type locally over the integers localized at 13. The locus where its fiber has local dimension at most one is open. Consequently **any characteristic-zero conic specializing to one of these smooth rational conics** has local fiber dimension at most one. This also controls nonmonomial lifts of the 54 exceptional tangent spaces. Smooth reductions defined only over larger residue fields, and singular reductions, are outside this specialization argument. [Stacks Project, Lemma 29.29.4](https://stacks.math.columbia.edu/tag/02FW)

## A separate characteristic-zero calculation

The earlier paired-plane search found 54 rational members of a family with two tangent directions. To include parameters over extension fields and control the protected column in characteristic zero, use the exact map
$$
 (X,x,w,y,a,b)=(st,s^2,dst,Yt^2,hYt^2,es^2).
$$
All six coefficients here are nonzero. These conventions fix the binary frame and scalar up to a common rescaling acting trivially on the image. At the two endpoints incidence requires $e^6=h^6=-1$. Set $z=d^3$ and $k=5/7$. The coefficient of $s^5t^7$ is zero exactly when $Y=-(1+z)/(eh^2)$. The remaining coefficient, that of $s^6t^6$, gives
$$
 f_h(d)=1+z^2+kz+k\big((1+z)^2/h^3-z(1+z)/h\big)=0.
$$
All other coefficients vanish identically. For each of the 36 residue pairs $(e,h)$ the leading coefficient of $f_h$ is a unit, its reduction is squarefree of degree six, and its roots avoid $d=0$ and $d^3=-1$. These unit checks give a finite étale coefficient algebra of rank 216 over the integers localized at 13. In particular all 216 geometric parameters in characteristic zero occur, including parameters whose reductions are not rational over the prime field.

In $J$ the row of $s^9t^3$ vanishes identically. For the two extreme monomials the derivative can only reach degrees zero through two or ten through twelve. The mixed terms start in degrees five or six and their first derivatives can shift the degree by at most two. Remove row nine. For each residue pair, work in the entire six-dimensional algebra $\mathbf F_{13}[d]/(f_h)$ using the companion matrix for multiplication by $d$. Over the prime field, the 12-by-18 matrix over this algebra becomes a 72-by-108 matrix. Its rank is 72 in every case. The driver also substitutes every parameter into the protected polynomial over this algebra.

The cokernel of these 12 rows is finite over the local coefficient base. Its reduction vanishes for all 36 factors, so Nakayama's lemma makes it zero before reduction. Thus on every one of the 216 complex conics the unrestricted normal image is exactly the space missing the degree-nine coefficient. The protected source restricts to $Y^3s^3t^9$ and lies in that image. These conics all have vanishing target connecting class. This conclusion is specific to the displayed monomial family.

## Split line pairs with a source-nonzero node

At every point-orbit representative with $A(P)\ne0$, a second search enumerated all rational lines of the sextic through $P$. A normalized ray gives a line exactly when the restriction vanishes at six finite parameters in addition to $P$ at infinity. Taking unordered pairs gives 256 presentations at the selected representatives, before quotienting by point stabilizers. The test includes motions leaving the plane of the pair. In the plane $zP+sU+tV$ write the conic as $st=0$ and the sextic restriction as $stH$. The nine normal plane columns are the three complementary partial derivatives times $z,s,t$. The other five columns are $H$ times quadratics modulo $st$. At the node $H$ is the mixed $U,V$ derivative. Evaluation on the two lines detects the entire restricted degree-six section.

At 204 of the 256 presentations the source increases the rank. All 204 curves lie in $D=X\cap\{Y_1=0\}$ and every first-order embedded motion has zero $Y_1$ coordinate. The code tests the latter by adjoining the three individual $Y_1$ coordinate functionals as rows. There are 42 further presentations in the same tangent situation with zero source obstruction. The remaining ten permit a first-order smoothing of the node and have zero source obstruction.

The 204 positive rank tests nevertheless have zero alternating pairing. On $D$ the equation splits as the binary sextic in $X_0,X_2$ plus three sixth powers; the binary sextic has simple roots at 13, so $D$ is smooth. The nodal plane conic is a local complete intersection in $D$ (also at its planar node). The normal sequence in $D\subset X$ has quotient $\mathcal O_C(1)$. On the union of two lines meeting at a point, $H^1(\mathcal O_C(1))=0$ by normalization and surjectivity of evaluation at the node. Hence every class in $H^1(N_{C/X})$ lifts from $H^1(N_{C/D})$. Both tangent sections already lie in $H^0(N_{C/D})$. Their determinant with that lift is zero because $N_{C/D}$ has rank two. This proves vanishing of the dualizing trace at these residue-field seeds even though the normal obstruction itself is nonzero. Nonsplit pairs and nodes where $A(P)=0$ are outside this supplementary screen.

## Reproduction

Run in the research directory with C++20, Python, NumPy, SymPy and PyYAML. The finite-field scanner streams one tally per input point to standard error and all conic records to standard output. The center list can be split into disjoint batches and the two corresponding output streams concatenated before the audit.

```sh
python pointed_source.py centers > centers
c++ -std=c++20 -O3 pointed_conics.cpp -o pointed_scan
./pointed_scan < centers > conics 2> counts
python pointed_source.py counts < conics
python monomial_conic_source.py
python nodal_source_filter.py < centers
```

The finite-field census concerns conics defined over the prime field. Completeness there does not imply geometric completeness after field extension. The characteristic-zero conclusion above uses the separate finite-algebra calculation. The global supported class and exact certificate remain open. Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
