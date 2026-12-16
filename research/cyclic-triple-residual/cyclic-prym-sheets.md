# The 72 sheets of the coefficient map

Use the [one-parameter equation](cyclic-prym-line.md) with $k$ indeterminate or the [fixed equation](cyclic-prym.md) with $k=5/7$. Write $K$ for the respective constant field, $\mathbb C(k)$ or $\mathbb C$. Consider the map
$$
 \rho(r,c,d)=(\ell,m,n)
   =\big(k(r^3+rd+cd),\ r^6+k(r^3cd+r^2cd+rd^3),\ c^6+d^6\big).
$$

**Result for review.** The map is finite of degree 72 with geometric monodromy $S_{72}$. Every one of the [41 graph densities](cyclic-prym-graphs.md) has zero total trace down to the coefficient field. **One difference between two inverse sheets** is exact if and only if the original density is exact. The pair is ordered, and we use the component off the diagonal, which is irreducible. This equivalence allows arbitrary rational poles.

Fixing $\ell,m$ gives a degree-72 map to the $n$-line from a trigonal curve of genus six. Six holomorphic differentials on this curve occur among the graph factors. Below we give an explicit rational chart for the pair space over a constant Fermat surface when the parameter $k$ is allowed to vary. These results supply an alternative constructive test. There is no verified primitive.

## Degree and trace

Give $r,c,d$ weights $2,3,3$. The leading parts in degrees $6,12,18$ are
$$
              k(r^3+cd),\qquad r^6+kr^3cd,\qquad c^6+d^6 .
$$
They have no simultaneous nonzero zero for $k\ne0,1$. Indeed $r^3=-cd$ would force $c^2d^2=0$ in the second equation, and the third finishes. These three forms are a homogeneous system of parameters, hence a regular sequence in the polynomial ring. The ring is free over their polynomial algebra with a homogeneous basis given by lifts of any graded vector space basis modulo the three forms. Generation follows by induction on weight and independence by the Hilbert series. The rank is
$$
                  6\cdot12\cdot18/(2\cdot3\cdot3)=72
$$
by evaluating the quotient Hilbert series at one. The same basis works for the inhomogeneous map by passing to the leading filtered terms. This proves finiteness and flatness.

Write $J=\det\partial(\ell,m,n)/\partial(r,c,d)$. For every polynomial $h$ of weight $<28=6+12+18-2-3-3$,
$$
                \operatorname{Tr}_{\rho}(h/J)=0 .                         \tag{1}
$$
Here is a direct argument. The trace is regular at all codimension-one points of the target. At a divisor of ramification index $e$ above such a point the order of $J$ is $e-1$ in characteristic zero. Indeed at general smooth points of the two divisors take a parameter vanishing on the target divisor and two independent parameters along it. The pullback of the first has an $e$th power times a unit, and the two tangential parameters stay independent by separability. Thus $h/J$ has order strictly greater than $-1$ in the normalized valuation of the base, for every extension of that valuation. The same holds for their sum over embeddings, and the trace has integral orders. Being regular in codimension one it is a polynomial.

Scale a general target point by $(t^6,t^{12},t^{18})$ and scale the inverse coordinates by $(t^2,t^3,t^3)$. As $t\to\infty$ the rescaled inverse equations approach the leading homogeneous ones. On a general fiber of the leading map all 72 points are simple by separability, so they lift in $t^{-1}$ by the implicit function theorem. On each, $J$ has leading order $t^{28}$ with nonzero coefficient. The trace therefore tends to zero and the polynomial must vanish. The argument can also be read in formal Laurent series over the algebraic closure of the generic target field.

Use
$$
        y^6=(p-b)(p-m)^2D^5,\qquad b=m-\ell^2/4,\qquad
        D=p^2-4p^3-4n+18np-27n^2 .
$$
The coefficient fourfold has variables $\ell,m,n,p$ and this sixth root $y$. Each density of the graph table is
$$
 \Omega=\frac{h(r,c,d)}{J}\,
        R(\ell,m,n,p)\,d\ell\wedge dm\wedge dn\wedge dp/y .             \tag{2}
$$
For a label $u^i v^j T^e x^s y_{\rm old}^t w^l$ in record coordinates, $h=r^i c^s d^t$ has weight at most 15, as checked in the replay. Thus (1) gives the asserted zero trace, including for the protected equation. In particular simply averaging the proposed problem over these sheets loses the class before doing any integration.

## A trigonal curve and 90 simple finite branches

Put $L=\ell/k$ and eliminate $c$ where $d\ne0$. The curve with $\ell,m$ fixed has
$$
\begin{aligned}
 U&=L-r^3-rd,\qquad c=U/d,\qquad N=d^{12}+U^6,\qquad n=N/d^6,\\
 Q&=(1-k)r^6-kr^5+kL(r^3+r^2)-m+krd^3-kr^3(r+1)d=0 .
\end{aligned}
$$
The projection to $r$ has degree three, since the reciprocal cubic in $1/d$ is Eisenstein at $r=0$ for $km\ne0$. Use $L=1,\ m=2$ in the finite check. On this line neither $r=0$ nor $d=0$ is possible in the original affine equations, since these would force $m=0$ or $m=L^2$, respectively.

For
$$
         S=Q_r(dN_d-6N)-Q_d\,d N_r
$$
the critical locus in this chart is $Q=S=0$. A singular point of the curve also satisfies these two equations. In the $d$ variable $Q,S$ have degrees $3,15$, with the cubic leading coefficient nonzero on $r\ne0$. Their weights for $(r,d)$ of weights $(3,5)$ are at most 18 and 75. Thus
$$
        \deg_r\operatorname{Res}_d(Q,S)\le(15\cdot18+3\cdot75-5\cdot45)/3=90.
$$
Indeed each determinant product selects 15 coefficients of $Q$ and three of $S$ with total $d$ index 45 by the scaling rule for the resultant.

At $k=5/7$ multiply each of $Q,S$ by seven. The [replay](cyclic_prym_sheets.py) gives a resultant of degree 90 with leading coefficient of absolute value $110592000000$. It is squarefree with nonzero constant modulo both 1009 and 10007. The linear subresultant $A(r)d+B(r)$ has both coefficients invertible modulo the resultant at both primes. Thus it recovers a unique nonzero $d$ at all 90 points. In the degree-90 algebra compute $n$ by substitution. The powers $1,n,\ldots,n^{89}$ have rank 90 at each prime, so the 90 values of $n$ are distinct. These are nonvanishing tests on rational matrices and polynomials with the indicated denominators units. They prove the assertions in characteristic zero and on an open of the parameters, since the degree upper bound holds identically.

In detail, over $r\ne0$ the cubic algebra is free of rank three over the base, and the resultant up to a unit is the determinant of multiplication by $S$. At each resultant root the local cokernel has length one by the simple zero of the determinant. Hence $Q,S$ cut out a reduced point, excluding singularities of $Q$ there. On a smooth curve use $r$ or $d$ as local coordinate. The derivative of $n$ is $-S/(d^7 Q_d)$ in the first case or $S/(d^7 Q_r)$ in the second. All ramification over the finite $n$-line is therefore simple and the branch values are distinct.

As the affine map to $n$ is finite, the complement of the branch values gives a connected cover. Small loops around the 90 branch values generate the fundamental group of the punctured affine line. Each acts by a transposition. A transitive group generated by transpositions is the full symmetric group, as the graph of those transpositions must be connected. This proves the claim for the specialized line and hence the full coefficient cover. The same argument applies generically in $k$ because the nonvanishings persist on a Zariski open. Equivalently, one may use an algebraic closure of the generic coefficient field and the geometric monodromy of the punctured line in characteristic zero, or embed a field of definition with transcendental $k$ in $\mathbb C$.

### Poles and a differential basis

For general $L,m$ the six simple nonzero roots of $Q(r,0)$ give poles of $n$ of order six. They have $U\ne0$ since $m\ne L^2$. Simplicity is checked at the same specialization. Over $r=0$ the unique point at $d=\infty$ has orders $(3,-1)$ for $(r,d)$ by the reciprocal cubic. Its $n$ pole has order six. Above $r=\infty$ there is one point with orders $(-3,-5)$. Indeed balancing the two leading terms gives $d^3\sim(k-1)r^5/k$, with coprime pole orders, and the other term in $d$ is lower. Here $c$ has pole order four and $n$ pole order 30. The total pole degree is 72 and the ramification contribution at infinity is 64. Riemann–Hurwitz gives $2g-2=-144+90+64=10$.

On the curve, with $Q$ unscaled, the differential factor in (2) is
$$
               \chi=dn/J=dr/(k d Q_d)=-\,dd/(k d Q_r).
$$
This follows from $d\ell\wedge dm\wedge dr=kd Q_d\,dr\wedge dc\wedge dd$ and the equation of the curve. The only possible poles away from $r=0,\infty$ are simple at $d=0$. At $r=0,\infty$ it has orders $2,14$, respectively. Thus
$$
            d\chi,\quad rd\chi,\quad r^2d\chi,\quad r^3d\chi,\quad
            d^2\chi,\quad rd^2\chi
$$
are holomorphic, where $d$ in these products is the coordinate. They are independent by the cubic degree of $d$ over the $r$ field. They form the full basis, and all six multipliers occur in the table of graph labels.

## The two-sheet test

The geometric monodromy remains $S_{72}$ upon adjoining $p,y$ to the coefficient field. This extension is geometrically integral over the coefficient field since the polynomial in $y$ is Eisenstein at the simple zero $p=b$ even over algebraically closed constants at the generic coefficient point. It is therefore disjoint from the finite splitting field. In particular the ordered pairs of distinct sheets form one component.

Let $\Omega_i$ be (2) on inverse sheet $i$, allowing a linear combination of labels over $K$. Pullback preserves exactness, and the conjugates of a field primitive are primitives of the conjugates. Conversely, on the ordered-pair extension the **normalized** trace back to the first sheet gives
$$
 \frac1{71}\operatorname{Tr}_{ij/i}(\Omega_i-\Omega_j)
   =\Omega_i-\frac1{71}\sum_{j\ne i}\Omega_j
   =\frac{72}{71}\Omega_i .
$$
Finite trace commutes with the exterior derivative. Thus an arbitrary rational primitive of the difference gives a primitive of the original, even if the difference was first solved over a further finite extension. More generally a primitive of $\sum_i c_i\Omega_i$ in the splitting field for constant coefficients not all equal suffices. Subtract the conjugate under a transposition interchanging unequal coefficients. Conversely a primitive of the original gives one for every such combination.

For any nonzero combination of the 41 labels this gives the [single-relation test](cyclic-prym-line.md) on the line and, by the subsequent [arithmetic argument](cyclic-prym-fixed.md), an equivalent test at the fixed member itself.

### A chart over a constant Fermat surface

The two inverse points are $(r,c,d)$ and $(R,C,D_1)$. On $d\ne0$ put
$$
       (r,c,d,R,C,D_1)=z(t,x,1,T,X,Y).
$$
Then $n$ agrees precisely when $x^6+1=X^6+Y^6$. Equality of $\ell$ determines
$$
           z=\frac{TY+XY-t-x}{t^3-T^3}.
$$
Write $\delta$ for the difference of the two evaluations of a polynomial in the three coordinates. Equality of $m$ determines
$$
           k=-\frac{\delta(r^6)}{\delta(r^3cd+r^2cd+rd^3)} .
$$
This parametrizes an open of the four-dimensional pair space with variable $k$ over the product of the Fermat surface and the $(t,T)$ plane. The displayed denominators are generically nonzero. For instance take $x=X=0$, $Y=1$, $t=1$, $T=2$, giving $z=-1/7$, unequal mixed terms and $k=-9/7$. The inverse uses only ratios. On the generic ordered pair these denominators cannot vanish identically either. By two-transitivity a generic equality of $r^6$ would make it constant on all sheets, whereas already on the tested coefficient line the 72 points over general $n$ cannot have just six distinct $r$ values, with at most three $d$ values at each. Hence also $r^3\ne R^3$ and the mixed terms differ there.

This chart gives a way to search with fewer implicit equations. The differentials must still be taken **relative to $k$**. A primitive on the absolute total space with $k$ allowed to move would need a separate transfer argument.

## Replay

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_sheets.py
~~~

The script uses NumPy, SymPy and the label conventions of the earlier replays. The monodromy, residue and trace arguments are mathematical proofs for review. This note and the script were prepared with OpenAI Codex assistance.
