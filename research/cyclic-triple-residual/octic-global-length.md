# Global length and center elimination for the invariant octic section

Let $S$ be the rational polynomial ring in the 35 homogeneous coordinates of $l_1=0$, let $I$ be the ideal of the 62 necessary octic quadrics, and let $X=\operatorname{Proj}(S/I)$. Write $(a,b,c)=(l_0,l_2,l_3)$ and $h=a-c$. The earlier [finite projection](octic-projection-line.md#a-finite-section-for-the-next-search) proves that $X$ is finite and misses $h=0$. The [field-degree calculation](octic-section-degree.md) proves that a nonempty $X$ has length at least 17.

| Quantity over $\mathbb Q$ | Certified upper bound |
| --- | ---: |
| Degree-16 piece of $S/I$ | 28,972,142 |
| Degree-16 piece after saturation at the irrelevant ideal | 28,913,557 |
| Scheme length of $X$ | 70,169,832 |

These global bounds cover both center residues, every field of definition, and nonreduced intersections. The raw degree-16 space before imposing equations has 4,923,689,695,575 monomials. The bounds still allow a nonempty section.

## A smaller global test

A nonempty section has a closed point of degree at least 17. Characteristic zero gives at least 17 distinct geometric conjugates. For every geometric projective $r$-plane, its intersection with $X$ contains at most $2^r$ distinct points. Indeed, the restricted quadrics have finite common zero set, so $r$ generic linear combinations meet properly in that plane. Their complete intersection has degree $2^r$ by Bézout. In particular the conjugates span at least a projective 5-plane.

There are two useful consequences. Write $R=S/I$, and for $d=1,4$ consider the rational multiplication maps
$$
M_{d,k}:R_d\longrightarrow R_{d+k},\qquad f\longmapsto h^kf.
$$
Since $h$ misses $X$, evaluation on any chosen conjugates has the same rank before and after this multiplication. It gives a lower bound for the rank of $M_{d,k}$.

* **Linear test.** If $X$ is nonempty, then $\operatorname{rank}M_{1,k}\ge6$ for every $k$. It suffices to exhibit 30 linearly independent kernel vectors for one such map. Equivalently, exhibiting 30 independent linear equations on the support confines it to a projective 4-plane, which holds at most 16 geometric points of this finite intersection.
* **Quartic test.** If $X$ is nonempty, then $\operatorname{rank}M_{4,k}\ge17$ for every $k$. The exact dimension of $R_4$ is $\binom{38}{4}-37{,}169=36{,}646$. A rank upper bound of 16 for any one map settles emptiness. The target of the multiplication map can still be large.

For the quartic assertion, fix one point $p$ among 17 distinct conjugates. Project the other 16 vector representatives modulo the line representing $p$. A subset of projected rank $r$ has at most $\min(16,2^r-1)$ elements, since together with $p$ its lifts lie in a projective $r$-plane. This count is at most $4r$ for every $r$. Edmonds' matroid partition theorem then partitions the 16 projected vectors into four independent sets, allowing empty sets. The original lifts of each independent set span a subspace missing $p$, so a linear form vanishes on those lifts and is nonzero at $p$. The product of the four forms separates $p$ from all 16 other points. Repeating this at each point gives evaluation rank 17. Extension of scalars preserves the rank of the rational multiplication map. See [Edmonds, Theorem 1](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p67_A1b.pdf).

These are bounded tests. If $X$ is empty, 35 quadratic linear combinations form a regular sequence. With one more independent quadric, the low-degree syzygies and complete-intersection duality give $R_{32}=0$, as shown below. Thus $k=31$ for the linear test and $k=28$ for the quartic test suffice in principle. A successful calculation at any smaller power suffices as well.

## Hilbert-function calculation

The [verifier](octic_global_hilbert.py) uses the integral dyadic equations on $l_1=0$, then repeats the computation on $l_1=h=0$. Reducing the corresponding homogeneous multiplication rows modulo two can only lower their rank. This gives an upper bound on each characteristic-zero quotient dimension.

In a binary polynomial ring let $J$ be the current homogeneous ideal. If a quadratic combination factors as $LM$ (including $M=L$), then multiplication by $L$ gives
$$
H_{S/J}(d)=H_{S/(J,L)}(d)+H_{S/(J:L)}(d-1).
$$
The verifier chooses $L$ as coordinate zero. In the colon branch it cancels all quadratic columns without $L$ and divides to get linear equations. It also forms all linear multiples of the quadrics, cancels every cubic column without $L$, and divides to get quadrics. Setting the resulting linear equations to zero reduces the number of variables. Keeping these verified equations in the colon gives a coefficientwise upper bound. A leaf with all quadrics has Hilbert function $(1,n,0,\ldots)$. At a leaf with no available factor the verifier uses the polynomial-ring bound, subtracting the independent equations in degree two. All branches are counted with their degree shifts.

Let $A=S/I^{\rm sat}$ and $T=A/hA$. Multiplication by $h$ on $A$ is injective because $X$ misses $h=0$. Thus $H_A(d)=H_A(d-1)+H_T(d)$. The restriction of the 62 quadrics to $h=0$ has no geometric projective zero. Over the infinite field $\mathbb Q$, 34 linear combinations of them form a regular sequence in 34 variables. Indeed at each step one can avoid the finitely many minimal primes of the preceding complete intersection, since the full ideal has height 34. Consequently $T$ is a quotient of an Artinian quadratic complete intersection with Hilbert series $(1+t)^{34}$. Take the smaller of $\binom{34}{d}$ and the computed hyperplane bound for each increment. Also cap the cumulative sum by the computed whole-section bound in that degree. Degree 34 gives the scheme length because all later increments vanish.

## Two quadratic eliminants would suffice

On $h=1$ put $x=b/h$ and $y=c/h$, so that $a/h=1+y$. It suffices to produce one nonzero univariate polynomial of degree at most two for $x$ and one for $y$, valid everywhere on the section over $\mathbb Q_2$. For each coordinate separately the valuations of its nonzero rational shifts then lie in $\tfrac12\mathbb Z$. Normalize $v(2)=1$ and take $v(0)=+\infty$.

At either surviving binary residue $h$ is a unit in integral projective coordinates. At $P$ the displacements are $x/(1+y)$ and $y/(1+y)$, both of positive half-integral valuation. At $Q$ they are $(1+y)/y$ and $x/y$, again of positive half-integral valuation. The [moving-center exclusion](octic-moving-centers.md) covers both cases, even when the normal coordinates belong to an arbitrary further extension. This uses the valuations of the two coordinates individually, so the two quadratic polynomials may have different splitting fields.

## The exact low-degree obstruction

The [quartic calculation](octic_global_quartics.py) works with all 35 section coordinates before restricting to the center plane. Each rank below is the dimension of the span of homogeneous equations in the indicated degree over $\mathbb Q$.

| Coordinates | Cubic rank | Quartic rank | Binary quartic ranks after successive divisions |
| --- | ---: | ---: | --- |
| Full section, 35 variables | 2,170 | 37,169 | 36,708 → 37,169 |
| All centers set to zero, 32 normals | 1,984 | 30,845 | 30,356 → 30,844 → 30,845 |

For $n$ variables the cubic ceiling is $62n$. In degree four the identities $Q_iQ_j=Q_jQ_i$ remove one independent row for each of the $\binom{62}{2}$ pairs. Unit row reduction of the quadrics makes their pivot columns an identity matrix, so one distinct product row per pair can be omitted. The ceiling is $62\binom{n+1}{2}-\binom{62}{2}$. The verifier lifts binary dependencies, sums the integral rows, checks every coefficient is even and divides. Known precision falls one binary digit per round. Attaining the ceiling over the residue field proves the rational rank. It also proves saturation of the row lattice at two, since a maximal minor is a unit.

**Every integral quartic in the rational equation space reduces to zero on the entire binary center plane.** This is checked on the resulting saturated basis. A nonzero rational quartic purely in $a,b,c$ could be scaled to have a nonzero reduction on that plane, so no such quartic belongs to $I$. Multiplication by a center monomial gives the same exclusion in degrees below four. In particular, taking ordinary products of these reduced primitive equations alone still leaves at least $\binom{18}{2}=153$ independent center monomials in degree 16 over $\mathbb F_2$.

## Quintics

Write $V=I_4$. The [quintic calculation](octic_global_quintics.py) tests the space $WV$ with $W$ spanned by selected coordinates. It multiplies the **entire primitive quartic basis** by each selected coordinate. A column containing only one of the selected variables can occur in only one group. The verifier first cancels those private columns within each group, then eliminates the shared columns across all groups. It also tracks half the restrictions to the center plane. These restrictions are integral because every quartic row is even on the plane. On a binary dependency their sum is the reduction of the divided quintic on the plane.

| Multipliers spanning $W$ | Binary rank | Rational rank ceiling | Plane rank from first divisions |
| --- | ---: | ---: | ---: |
| $a,b,c$ | 105,059 | 105,059 | 0 |
| $a,b,c,z_{23}$ | 135,904 | 135,904 | 0 |
| $a,b,c,z_{27}$ | 135,904 | 135,904 | 0 |
| $a,b,c,z_0,z_6,z_{11},z_{27}$ | 216,735 | 216,783 | 0 |

For $s$ distinct coordinate multipliers, $WV$ is spanned by products of the original quadrics with cubic monomials containing a variable in $W$. Their number is $62[\binom{37}{3}-\binom{37-s}{3}]$. Subtract $s\binom{62}{2}$ Koszul relations. These are independent since any dependence would give a linear-coefficient syzygy among the quadrics in each generator component, and the cubic rank already excludes those syzygies. In the first three rows the rank ceiling is attained, proving saturation. These whole rational subspaces contain no nonzero pure-center quintic. For the last row the first division gives zero on the plane, with a rank gap of at most 48.

## All quintics on the full section

Set $a=b=c=0$ in the quadrics. The 32-normal quintic product matrix has 376,992 monomial columns. Its rational rank is at most
$$
62\binom{34}{3}-32\binom{62}{2}=310{,}496.
$$
The [normal-slice verifier](octic_global_normal_quintics.py) **attains 310,496**. It multiplies every original quadric by every cubic monomial and all 489 lifted normal quartics by every normal variable. Every one of the 386,656 resulting rows lifts integrally to the rational quintic equation space.

The [binary elimination](octic_global_normal_quintics.cpp) finds an initial rank of 309,817. It constructs 768 binary right-kernel vectors $U$ by assigning reproducible free coordinates and solving the echelon equations. For the integral row matrix $D$, the columns of $DU/2$ lie in its rational column space and are integral at two. The verifier checks evenness for each of the 768 probes on every row. It computes their divided residues from the second binary digit and replays the original pivot operations on these extra columns. They raise the binary rank by **679**. Therefore $D$ has rational rank at least 310,496, equal to the ceiling. The computed rank is exact regardless of the choice of probes once the ceiling is attained.

**There is no nonzero homogeneous polynomial purely in $a,b,c$ in $I$ through degree five.** For the quintic case, take any such element written as a sum of quadrics with cubic coefficients. On setting $a=b=c=0$ its coefficients give a normal-slice syzygy. The rank equality proves that all these syzygies are linear multiples of Koszul relations. Subtract their lifts, using the original quadrics. Every remaining cubic coefficient then belongs to $(a,b,c)$, placing the quintic in $(a,b,c)I_4$. The exact 105,059-rank calculation already excludes a pure-center quintic in that space. This leaves open relations on the finite scheme after saturation. A quadratic center eliminant represented by $h^k F_2(a,b,c)\in I$ would require $k\ge4$.

## First multiplication tests

The normal-slice rank determines multiplication by $h$ through degree five. Starting from the 32 normals, restore the three center coordinates one at a time, using $h$ last. In degrees two and three the generator rows attain their full ceiling on the normal slice. In degrees four and five the only syzygies there are Koszul relations and their multiples, by the two exact rank calculations. These properties persist each time a variable $u$ is restored. Indeed, restrict a syzygy to $u=0$ and subtract its lifted Koszul terms. Dividing its remaining coefficients by $u$ gives a syzygy of one smaller coefficient degree. Induction on that degree proves the assertion.

Consequently, if $hP\in I$ has degree at most five, restrict a representation to $h=0$ and subtract its Koszul terms. Its remaining coefficients are divisible by $h$, giving $P\in I$. Multiplication by $h$ is therefore injective in source degrees zero through four. The exact ranks are as follows.

| Global calculation over $\mathbb Q$ | Exact value |
| --- | ---: |
| Rank of $h^k:R_1\to R_{1+k}$ for each $0\le k\le4$ | 35 |
| Rank of $h:R_4\to R_5$ | 36,646 |
| Dimension of $R_5$ | 160,202 |
| Dimension in degree five after setting $h=0$ | 123,556 |

The last two values follow by subtracting $62\binom{n+2}{3}-n\binom{62}{2}$ from $\binom{n+4}{5}$ at $n=35,34$. Their difference gives an independent dimension check for multiplication by $h$. The [quartic verifier](octic_global_quartics.py) also appends the reductions of $h^3S_1$, $h^2S_2$ and $hS_3$ to the primitive quartic space. They add 35, 568 and 5,600 independent rows respectively, attaining the rational source dimensions in all three cases.

The first undecided linear test is $h^5:R_1\to R_6$. An upper bound of five on its rank, or on the rank for any later power, would exclude this finite section. Its emptiness and the protected certificate remain open.

## Shortening the global test by duality

Let $n=34$ on $h=0$, or $n=35$ on the section under the hypothesis that it is empty. Choose $n$ linear combinations of the quadrics forming a regular sequence, extend these to a basis of the 62 generators, and let $q$ be the next basis element. Write $B$ for the quotient by the regular sequence. Then multiplication by $q$ is injective from $B_i$ to $B_{i+2}$ for $0\le i\le3$.

Indeed, a kernel vector supplies a syzygy on the first $n+1$ generators. Through coefficient degree three every syzygy of all 62 is a sum of Koszul syzygies, both on the hyperplane and on the whole section, by the normal-slice computation above. The coefficients of these Koszul syzygies have degree at most one. Any row of their alternating coefficient matrix corresponding to an omitted generator is a syzygy on the 62 quadrics with coefficients of degree at most one. There are no such nonzero syzygies. The row and column therefore vanish. The coefficient of $q$ lies in the regular-sequence ideal, proving injectivity.

The perfect pairing of $B$ has socle degree $n$. Dualizing the multiplication shows $(B/q)_d=0$ for $d\ge n-3$. For $n=34$ the saturated Hilbert function thus attains the scheme length by degree 30, where the existing recurrence gives 70,169,832. For $n=35$ the empty-section quotient vanishes from degree 32 onward. This gives the powers stated above.

## Transverse fibers at the two binary residues

Use the integral model generated by the primitive quadratic, cubic and quartic rows of the section. Fix its projective center to $P=[1:0:0]$ or $Q=[0:0:1]$ in the special fiber, and use the 32 normal coordinates $z$. The previous special-plane argument puts the entire support of each transverse fiber at $z=0$. Here are the dimensions after quotienting by $(z)^{d+1}$.

| $d$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $P$ | 1 | 19 | 141 | 555 | 1270 | 1855 | 2052 | 2071 | 2071 | 2071 |
| $Q$ | 1 | 16 | 106 | 380 | 828 | 1204 | 1348 | 1371 | 1373 | 1373 |

The [transverse replay](octic_normal_fiber_lengths.py) rebuilds the primitive rows and constructs the successive truncated algebras $A_d$. Present $A_d$ by a constant and the symbols $z_i b$ for $b$ in a basis of $A_{d-1}$. Impose $z_i(z_j b)=z_j(z_i b)$ for a basis of $A_{d-2}$, and impose the original generators truncated in degree $d$. This suffices because any two choices of first factor of a monomial are related by one of the commutations, and all positive-degree multiples of the generators are already accounted for in the preceding quotient. Binary elimination also produces the multiplication maps needed at the next order. Equality of consecutive dimensions gives $(z)^8=0$ at $P$ and $(z)^9=0$ at $Q$ by Nakayama. The two fiber lengths in this integral model are exactly 2071 and 1373.

The finite center projection gives an upper bound of 2071 or 1373 on the length over any one characteristic-zero center specializing to the respective residue, by Nakayama applied to its finite module over the localized center base. The number of distinct characteristic-zero centers over either residue is still undetermined.

Run from the repository root with the dependencies of the dyadic model. The normal quintic computation also uses a C++20 compiler and about 5 GB of temporary disk space.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_global_hilbert.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_global_quartics.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_global_quintics.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_global_normal_quintics.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_normal_fiber_lengths.py
```
