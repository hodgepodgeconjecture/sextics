# Section counts on the crepant order-three quotient

Let $X$ be the [protected member](../../data/cyclic-triple-residual/instance.rec), with variables $u,v,T,x,y,w$. Let $\gamma$ act by opposite cube roots on $u,w$, let $\tau$ negate $x,y,w$ and let $\delta$ scale $T$ by a cube root. Use the crepant resolution $Y$ of $X/\langle\gamma\rangle$ described below. The following extends the [smooth complete-intersection count on $X$](cyclic-pencil-characters.md#two-equivariant-surface-cuts-in-all-degrees) to moving systems on $Y$, including prescribed vanishing on $u=w=0$.

Take two equivariant line bundles with sections of prescribed characters for $\tau$, optionally also for $\delta$. In each of these two spaces of sections assume **no fixed divisor**. Suppose two such sections cut a smooth complete-intersection surface $D$ in $Y$. Let $n$ be the dimension of the image in its normal sections from varying the two equations in these spaces, with both summands positive. Let $c$ count holomorphic two-forms on $D$ in the protected character and its conjugate, counting a character once. Then
$$
                              n\le c .
$$
Thus a transverse Hodge-locus count in these systems supplies no two excess motions. The result is in arbitrary degree. It does not control excess Hodge loci, singular sections, all abstract deformations of $D$, or other correspondences.

## 1. Divisors and the two valuations

The only fixed locus of $\gamma$ on $X$ is $S=\{u=w=0\}\cap X$, a smooth integral surface by reduction at five. The isolated coordinate fixed points in the ambient space miss $X$. Near $S$ the transverse quotient is $UW=R^3$ with $U=u^3,W=w^3,R=uw$. Blow up its singular locus. The charts of this blowup are smooth. In the $R$ chart $(U/R)(W/R)=R$ and the two exceptional divisors meet transversely. On invariant rational functions the two valuations are
$$
             \nu_1(u^i w^j)=(i+2j)/3,\qquad
             \nu_2(u^i w^j)=(2i+j)/3 .
$$
These follow also from the chart, and extend to differences of orders for two monomials in the same character. This is the minimal crepant resolution transversally. For example the invariant two-form $dU\wedge dR/(3U)$ extends without zeros in each chart. Thus $K_Y$ is trivial, with volume odd under $\tau$ and of character one modulo three under $\delta$. Also $H^1(Y,\mathcal O_Y)=0$. A holomorphic one-form would pull back off $S$, extend over $X$ in codimension two and vanish there.

Off the exceptional divisors any line bundle pulls back to the complement of $S$ on $X$, hence extends to $\mathcal O_X(d)$ by smoothness and Lefschetz. The group linearizations differ from the homogeneous ones only by characters, since the units off $S$ are constant. A section is therefore a degree-$d$ eigenform modulo $F$ with lower bounds
$$
                    i+2j\ge I,\qquad 2i+j\ge J
$$
on its powers of $u,w$, where $i+2j\equiv I$ and $2i+j\equiv J$ modulo three. Indeed the order of the ratio to a reference rational section is given by the two valuations, and regularity need only be tested at prime divisors. The thresholds add under tensor products and subtract for differences.

Here one can count monomials with $v$-exponent below six. Use division by the monic polynomial in $v$. This does not decrease either valuation. In normal form the leading terms cannot cancel along an exceptional divisor. A nonzero coefficient polynomial of $v$-degree below six cannot vanish identically on $S$, by the monic equation there. Distinct pairs $i,j$ on the same leading face give distinct Laurent powers in an exceptional fiber coordinate. This proves the section description in both directions.

For a system without fixed divisors, both thresholds are attained by monomials, so $I,J\ge0$ and $I\le2J,\ J\le2I$. The absence of a fixed $u=0$ or $w=0$ also gives $d\ge\max(I,J)$ by taking $i=0$ or $j=0$. When the deck action is retained the section polynomials have $T$-weight zero, since otherwise they have the fixed divisor $T=0$. Write
$$
       I=a+2b,\qquad J=2a+b,\qquad q=d-a-b.
$$
Here $a,b$ are integers with $0\le a,b\le q$. A moving system has $q\ge1$. The $q$ in this section count is a degree coordinate only.

## 2. Section formula

Encode parity and optional deck character in a single additive grade $3\cdot\mathrm{parity}+4\cdot\mathrm{deck}$, reduced modulo 2 or 6 respectively. Put $\epsilon=0,1$ for these two choices. Let $h(q,a,b;p)$ be the number of sections with polynomial grade $p$. For a moving equation $p$ can be taken to be 0 or 3. For other uses of $h$ all grades are allowed.

Define three functions $f_r(n,p)$ by extracting degree $n$ and grade $p$ from the following generating series, where $X$ in the series is the grade variable in the cyclic group ring. All have the common factor
$$
          \frac{1-t^6}{(1-t)(1-X^4t)(1-X^3t)^2}.
$$
Multiply by the respective factors
$$
 \frac{1}{(1-t)(1-X^3t)},\qquad
 \frac{t}{(1-t)(1-X^3t^3)},\qquad
 \frac{X^3t}{(1-t^3)(1-X^3t)}.
$$
Then
$$
 h(q,a,b;p)= f_0(q,p-3b)-f_1(q-a,p-3b)-f_2(q-b,p).
 \tag{1}
$$
Indeed take $m=(i+2j-I)/3,\ n=(2i+j-J)/3$ nonnegative. Then
$$
 i=a+2n-m,\quad j=b+2m-n,
 \qquad d-i-j=q-m-n .
$$
The first series ignores $i,j\ge0$. The two disjoint bad corners are $m=a+2n+1+r$ and $n=b+2m+1+r$, respectively, with $r\ge0$. These give exactly the subtracted series including the character shifts. For a **difference** of systems allow negative $a,b$. The right side of (1) is still a lower bound, because the subtractions can overcount the bad corners or include negative $m,n$.

## 3. Motion and adjunction

Use $A,B$ for the degree and polynomial grade data of the two sections, with addition componentwise. Write $A[l]$ for changing just the grade by $l$. For the first equation at most $h(A)-1-h(A-B)$ motions survive on $D$. The section itself and multiples of the second equation give independent kernel directions by proper intersection. Use the analogous bound for the second.

The protected residue is even under $\tau$ and has deck weight one. The needed shifts from the volume for it and its conjugate are the set $K=\{3\}$ if $\epsilon=0$ and $K=\{3,1\}$ otherwise. By adjunction and the Koszul sequence,
$$
       c\ \ge\ \sum_{l\in K}\big(h((A+B)[l])-h(A[l])-h(B[l])\big).
$$
Indeed the two equations generate the kernel of restriction in this degree since $H^1(\mathcal O_Y)=0$. The shifts are nonzero. We only need sections obtained by restriction.

Sort the $q$ coordinates as $u\le v$ in the following numerical argument. For $i,j$ in $\{0,1\}$ define
$$
 G_r(u,v;i,j)=f_r(u,3i)+f_r(v,3j)-f_r(v-u,3j-3i)
 +\sum_{l\in K}\big(f_r(u,3i+l)+f_r(v,3j+l)-f_r(u+v,3i+3j+l)\big).
$$
Drop the subtraction for $h(A-B)$ and use the lower bound in (1) for $h(B-A)$. This bounds $n-c$ above by
$$
                 G_0(u,v)-G_1(u',v')-G_2(u'',v'')-2 ,
 \tag{2}
$$
where primes denote $q-a$, double primes $q-b$. The first two terms use grades shifted by $-3b$ and the third uses the original grades. It is safe to maximize independently over the bits in each term. The primed pairs need not be ordered.

## 4. Finite proof in unbounded degrees

Set
$$
\begin{aligned}
 P(u,v)&=(3-2\epsilon)\big((1+\epsilon)(u+v)^4+(v-u)^4
                       -(2+\epsilon)(u^4+v^4)\big),\\
 E_0(u,v)&=120(1+u+v),\qquad
 E_1(u,v)=E_2(u,v)=24(1+u+v)(1+\epsilon uv).
\end{aligned}
$$
The [replay](cyclic_crepant_sections.py) proves
$$
 24G_0\le E_0-P \quad(1\le u\le v),\qquad
 -24G_r\le E_r+P/3 \quad(r=1,2,\ u,v\ge0).
$$
For details, after canceling $(1-t^6)/(1-t)$ in the common factor, raise the remaining five denominators to $1-t^6$ using geometric sums. The numerator degrees are at most 30 for the first series and 29 for the other two. On each residue modulo six the coefficient is a polynomial of degree at most four, valid for positive indices and also at zero for the latter two. This follows by expanding $(1-t^6)^{-5}$, whose binomial polynomial already vanishes at the four preceding steps. Negative indices are zero by definition. Separate equality, positive gap and where needed negative gap. Use progressions of step six in the minimum and in the absolute gap. On each grid the two inequalities after clearing are polynomial, so the signs of all Newton coefficients are checked by forward differences on a five-by-five grid, with a single variable on the diagonal. All 792 grids per group have nonnegative coefficients.

Both $P$ and the errors are nondecreasing in nonnegative arguments by expansion. The upper bound (2) thus suffices whenever
$$
                P-3(E_0+E_1+E_2)+144\ge0 .
$$
The same difference test with step one proves this when $u\ge12$ or $v-u\ge36$. In the remaining rectangle, maximize the two corner contributions over all pairs bounded componentwise by $u,v$. Only $(1,1)$ gives a positive upper bound. There the replay counts monomials directly and retains both motion subtractions. The maximum is 0 without the deck action and $-1$ with it. This proves the claim.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_crepant_sections.py
~~~

The enumeration and coefficient inequalities are exact integer checks. The geometric arguments are written for review. The count does not produce a certificate or a Lean proof.
