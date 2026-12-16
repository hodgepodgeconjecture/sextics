# The branch surface has at most one motion in characteristic zero

**Result.** At the [paired plane](cyclic-elliptic-drop.md#1-the-rank-three-equation), no two-dimensional family of smooth elliptic normal sextics on the fixed member can specialize in the divided chart to **any** point of the [marked surface](cyclic-elliptic-branch.md#1-choosing-one-point-in-each-fiber). Arbitrary ramification is allowed. The conclusion concerns the dimension of actual curves, including at special reductions. The surface found at finite precision does exist.

The new restriction comes from comparing first derivatives at four different points of the same elliptic curve. The three apparently independent quadratic tests of the branch calculation must have **one common root**. This gives a seventh equation on the eight parameters. A partial leading ideal calculation proves that even the unfiltered affine locus of the seven equations has dimension at most one.

This is a written argument with computational checks, for review. It does not rule out individual lifts or one-dimensional families. At the two displayed points the [integral digit test](cyclic-elliptic-digits.md) gives a stronger nonexistence statement under a closer congruence assumption.

## 1. Divisibility at the moving centers

Use the notation of [the local calculation](cyclic-elliptic-drop.md#3-local-constraints-for-any-four-distinct-shared-zeros), in particular $e=5$, with valuation one. Write $O(e^a)$ for valuation at least $a$ and $o(e^a)$ for strict inequality. We may extend the valuation ring. Work at four distinct shared zeros of the reduced $u,q$, one over each of $0,1,-1,\infty$, with $v$ a unit. The three finite fibers are unramified. Normalize each local frame by $v=1$ and take the moving centers at simple roots of $q$ at the finite marks and of $u$ at infinity. The reduced value of $B$ at each finite mark is assumed nonzero, as on the marked surface. We will recover the presentation of that surface from these hypotheses.

In the equation $\Phi=0$ the pure terms are
$$
 -\frac7e\big((u+eA)^6-u^6+q^6-(q-eB)^6+(1+eC)^6-1\big).
$$
Up to terms with a factor $eC$, the mixed part is
$$
 u^3(q-eB)^3-u^3(u+eA)q+u q\big(u(u+eA)-q^2\big)-e A q(q-eB)^3.  \tag{1}
$$
From the earlier local bounds, $C=O(e^4)$ globally. At a finite center use $z=q$ and $u=c+a z+\cdots$. We have $a=i+O(e)$ over $i=0,1,-1$. At zero $c=O(e^2)$, and at the other two points $c=O(e^{3/2})$.

**Finite marks.** In fact, with $A_i=A(0)$ in these frames,
$$
                        A_i=O(e),\qquad c=O(e^2).
$$
At $i=0$ the quadratic coefficient is $-3e^3 A_i B(0)^2+O(e^4)$. At $i=\pm1$ the cubic coefficient gives $2c+eA_i=O(e^2)$. The quadratic coefficient is
$$
       i(3c^2+2eA_i c)+O(e^3 A_i)+O(e^4)=0 .
$$
Here the error bounds follow from (1), with the middle pure binomial terms carrying an extra five. Substitution gives $e^2 A_i^2=O(e^3 A_i)+O(e^4)$ up to a unit. A valuation less than one for $A_i$ is impossible.

**Infinity.** Use $z=u$, $q=c+a z+g z^2+\cdots$ and put $\tau=A(0)$. Here $c=O(e^2)$ and $a=O(e)$. The coefficients of degrees five, four, three and two give successively
$$
 \begin{aligned}
   g&=42\tau+O(e),& a&=-e\tau g+O(e^2),\\
   c&=-e\tau a+O(e^3),& e\tau c&=O(e^4).
 \end{aligned}                                                     \tag{2}
$$
For degree five the pure $u$ term gives $-42\tau$. In degrees four and three the terms retained are from $z^3q+e z^2 A q$. The $z^3(q-eB)^3$ contribution in degree three is already $O(e^3)$. In degree two the pure $u$ contribution from $\binom62$ is $O(e^4)$ as $5\mid15$. Thus $\tau^4=O(e)$ and
$$
            \tau,g=O(e^{1/4}),\qquad a=o(e),\qquad c=O(e^2).
$$
This is where a bound for fractional orders is needed.

## 2. Comparing the four values of $B$

Work temporarily over the quotient $S$ by the ideal of elements of valuation at least $1/4$. This is a local ring of characteristic five. The centers give a common divisor $\Delta$ of $u,q$ over $S$. The residual pencil has degree two and is base point free by reduction. Its coordinate is $x=u/q$. At infinity $q/u$ vanishes to order two by (2) and degree two of the map. Write $O$ for the point there.

Here are details of the coordinates over $S$. The fiber at infinity is $2O$, so $x$ has pole divisor $2O$. Choose $Y$ of pole order three, subtracting half its trace under the degree-two map. Then $Y^2=H(x)$ with $H$ a cubic with unit leading coefficient and squarefree reduction. Equivalently the bases of functions with poles bounded by $nO$ are the powers of $x$ and $Y$ times powers of $x$ of pole order at most $n$. This follows by lifting the bases on the residue curve by Riemann–Roch and base change. The cover is separable since two is a unit. The divisor of $q$ is $3O+P_0+P_1+P_{-1}$.

For global formulas in this paragraph divide all sections by $q$. Write $r=x^3-x$ and
$$
                 2U=2r v/q=P(x)+Y b(x).
$$
The pole bound at infinity is nine and the pole order is exactly nine on reduction. Thus $\deg P\le4$ and $b$ has degree three with unit leading coefficient. Rescale $Y$ to make $b$ monic. The four values of $A$ vanish over $S$, so $A=d_0 q+d_1 u$. The divided equation now reads
$$
       2\big(x^5 r(d_0+d_1 x)+rB/q\big)=U^2-x^4 U+r x^3.            \tag{3}
$$
The coefficient of $Y$ on the left has degree at most three. On the right it is $(P-x^4)b/2$. Since $b$ is monic, $P=x^4+m$ for a scalar $m$ in $S$. With $\beta=m/2$, the same comparison shows that $(B-\beta v)/q$ is a rational function of $x$ alone. It is a linear polynomial, since the possible poles at the three finite marks occur on only one sheet each and the pole bound at infinity is three. Hence
$$
                       B=\beta v+l u+n q\quad\text{over }S .
$$
Equivalently, on the other sheet at each finite mark both $rB/q$ and $U$ vanish, so their even difference is divisible by $r$.

Consequently in the local frames the four values of $B$ differ by $O(e^{1/4})$. If $b_*$ is the actual value at the first center, their fifth powers are all $b_*^5+o(e)$ by binomial expansion. Below, $\beta$ denotes the residue of $b_*$.

On the residue curve $U$ vanishes at the three complementary points. Its value at each selected finite point is nonzero. Thus $m(m+1)\ne0$ and $f=Hb^2$ satisfies $f(i)=(i^4+m)^2$. The high coefficients in (3) give the other three [surface equations](cyclic-elliptic-branch.md#1-choosing-one-point-in-each-fiber) and
$$
                     d_0=(f_8-1)/8,\qquad d_1=f_9/8=h_3/8.
$$
The six rows are recovered up to presentation choices. In particular $v/q$ recovers $Y$ rationally.

## 3. One section ties the three corrections together

Put $D=C/e^4$ and $\alpha_i=\overline{A_i/e}$ at each finite mark. At the four moving centers the constant and linear coefficients of $\Phi$ give, in the frames $v=1$,
$$
 \begin{aligned}
 D(0) &= e\, b_*^6/6+o(e),\\
 D'(0) &= -b_*^5+e\, b_*^5 B'(0)+ A_i b_*^3/42+o(e)
                                    &&\text{at the finite marks},\\
 D'(0) &= e\, b_*^5 B'(0)+o(e)       &&\text{at infinity}.
 \end{aligned}                                                       \tag{4}
$$
For the constant term the contribution $7e^5 B(0)^6$ balances $-42C(0)$. At infinity $e^5\tau^6=o(e^5)$. At a finite mark the only mixed contribution to the linear coefficient through order five is $e^4 A_i B(0)^3$ from the last term of (1). Differentiating the pure $q$ term gives $-42e^4 B(0)^5(1-eB'(0))$. At infinity $q'(0)=o(e)$ and $\tau^5=o(e)$, so the only surviving term besides $C'$ comes from differentiating $7e^5B^6$. Terms containing $eC$ in the mixed part also contain vanishing factors of $u,q$ or $q-eB$ to the required order.

The global section $D+b_*^5 q$ is divisible by $e$. Indeed its values and first derivatives at the four centers vanish modulo $e$ by (4), and these jets have a unit minor of size six since $8>\deg\mathcal L$. Form the reduced section
$$
                L=\overline{(D+b_*^5 q)/e}-\beta^5\overline B .
$$
It vanishes on $\Delta$, since $6=1$ in the residue field. Thus $L=\gamma u+\delta q$ on the reduction. Its derivative at infinity is zero by (4), so $\gamma=0$. At each finite mark the derivative is $\alpha_i\beta^3/42$. Therefore
$$
                            \alpha_0=\alpha_1=\alpha_{-1}=\alpha .
$$

The finite quadratic tests of [the branch calculation](cyclic-elliptic-branch.md#2-lifts-on-an-open-of-the-surface) apply with fractional orders as well. In degree three divide by $e^2$ to get $(3i^2-1)\overline{c/e^2}+i^2\alpha=0$. In degree two divide by $e^4$ to obtain
$$
                -i\alpha^2/4-3\beta^2\alpha+(d_0+i d_1)\beta^3
                         +\beta^4=0 .
$$
Only $c=O(e^2)$, $a-i=O(e)$ and $A_i=O(e)$ were needed for the scaled expansions. The $C$ term in degree two is zero at this order because $\overline D=-\beta^5 q$ and $q=z$. Taking the constant and linear parts in $i$ gives $\alpha=\beta(d_0+\beta)/3$ and $4\beta^3d_1=\alpha^2$. The extra condition is
$$
               \boxed{m h_3=\big((f_8-1)/8+m/2\big)^2}.              \tag{5}
$$
In characteristic five, $36=1$ and $\beta d_1=m h_3$.

## 4. Global dimension check

Take all six surface equations and (5), without imposing any open conditions. In the order
$$
                      m,b_0,b_1,b_2,h_3,h_2,h_1,h_0
$$
the [replay](cyclic_elliptic_compatibility.py) constructs the seven polynomials over $\mathbb F_5$. The [elimination code](cyclic_elliptic_dimension.cpp) forms monomial multiples, subtracts them to cancel leading terms, reduces and rescales. It finds 544 distinct leading monomials through degree 15 in graded reverse lexicographic order. Only membership of each polynomial in the ideal matters. No completeness assertion about the list is needed.

* Every pair of variables except the last pair supports one of these leading monomials, allowing powers of just one member.
* For each of the first six variables $X_i$, there is a leading monomial $X_i h_1^a h_0^b$. In order the pairs $(a,b)$ are $(8,3),(4,2),(4,3),(6,4),(8,3),(9,5)$.

It follows that the dimension of the degree-at-most-$N$ part of the affine coordinate ring over the algebraic closure is at most $\binom{N+2}{2}+O(N)$. Indeed a surviving monomial with two exponents at least 15 can only use the last pair for these exponents. It then involves no earlier variable at all. With at most one large exponent there are only $O(N)$ possibilities.

For clarity, this bound allows at most one surface and forces such a surface to be an affine plane. On an irreducible surface choose two independent coordinate functions. Any third coordinate satisfies one irreducible relation with these two, generating the kernel in the three-variable polynomial ring. A relation of total degree $d$ gives growth $d N^2/2+O(N)$ by subtracting the dimension of its multiples. Thus $d=1$ and every other coordinate is affine linear in the chosen two. Three independent coordinates would already contradict the growth bound. Two distinct planes would give twice the leading growth, by using polynomials on one and multiplying polynomials on the other by a linear form vanishing only on the first of the two planes identically.

A unique plane is fixed by Frobenius, hence defined over $\mathbb F_5$ by row reduction of its affine equations. It would supply 25 rational points. Exhaustion of $5^8$ tuples gives **seven**. This proves the dimension bound of one over the algebraic closure.

## 5. Passing back to actual curves

We explain why the dimension estimate on the reduction applies even to a family which could collapse to a single point in a particular parametrization. Use the full 40-entry chart of the [branch calculation](cyclic-elliptic-branch.md#3-one-further-digit-and-a-dimension-check) with the simple marked roots adjoined étale locally. Use the closure of a characteristic-zero component over the valuation base, without fixing any later digits.

Near a marked reduction, the condition of having the four shared zeros with the indicated slopes persists on an open neighborhood **in the special fiber of the equations**. To see this, take the four intercepts and the six coefficients of $C$. In characteristic five the four values and the two first derivatives at zero and infinity of the divided equation involve these ten quantities with no constant term. The block on $C$ is invertible at the marked point. Indeed vanishing at all four points leaves the span of $u,q$, and the two indicated derivatives detect that span. The block on the intercepts is zero there. Append the four cubic coefficients. Their block on the intercepts is diagonal with units $3i^2-1$ at the finite points and $1$ at infinity, from the quartic. Factoring each expression as a linear combination of the ten quantities therefore gives an invertible matrix on an open neighborhood. All ten quantities vanish there. The quartic coefficients then fix the slopes to their indicated simple roots locally. Distinctness, unit values and the three unramified finite fibers are open conditions.

Every component of the special fiber of this horizontal closure through the point is therefore subject generically to Sections 1–3. One may pass to the valuation at a prime divisor over five on the normalization, extending the residue field as needed. Equivalently, work over a finite extension of the 5-adic integers defining the component. The special fiber there has the dimension of the generic component wherever it is nonempty, by the dimension formula for a finite type integral scheme over a discrete valuation ring and the principal ideal theorem.

In the special fiber, the normalized parameters and (3) recover the curve, the bundle and the six sections, up to at most four presentation dimensions. Indeed the pencil and $q$ determine the marked bundle, $U$ determines $v$, and $A,B,C$ are fixed. To express the same data in the chart one chooses a cubic presentation of the source with its one modulus fixed, giving three dimensions, and a common scale. The degree-six bundle can be matched by translation with only finitely many choices, since multiplication by six is étale. Thus this closure has special-fiber dimension at most $1+4=5$ near the marked reductions.

In characteristic zero the chart covers nearby elliptic normal embeddings and has four presentation dimensions by the same argument. Inverting five makes the divided change of frame invertible. Hence any component of actual embedded curves through such a lift has dimension at most **one**. There can be no two-form from two motions in this chart.

The proof uses one selected point over each of four values, smooth source reduction, and the specified paired plane. It does not treat repeated zeros, a different distribution on branch fibers, other planes or smaller common divisors.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_compatibility.py
~~~

Requires Python with NumPy and SymPy and a C++17 compiler named `g++`. The binary is built in a temporary directory. The replay checks the finite quadratic identity, the elimination of the common correction, the leading monomial conditions and the complete rational point count. The valuation and dimension arguments above are mathematical deductions.
