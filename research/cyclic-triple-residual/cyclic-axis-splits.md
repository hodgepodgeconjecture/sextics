# The coordinate line of cubic splits

Keep $b=0$ in the [arithmetic plane](cyclic-two-parameter-simplicity.md) and $k=5/7$ unless specified. In this note $b$ is reused for a three-space coordinate. On $v=pT,\ y=0$ one has
$$
    F|=u^6+ku^3T^3+(1+p^6)T^6+x^6+w^6 .
$$
We use the rank-four symmetric incidence of the [split calculation](cyclic-split-restrictions.md#2-the-first-order-motion-is-obstructed-without-imposing-symmetry). There are **three reduced local branches at the diagonal split for general $p$**, lying on $y=0$. Their transverse multiplicities are $4,4,3$. This allows arbitrary infinitesimal changes of the two hyperplanes and the cubic decomposition. The other graded splits for general $p$ give just one branch each, again on $y=0$. All these families are killed by the smooth fixed hyperplane. The calculation does not preclude families based at exceptional $p$, or decompositions outside these local neighborhoods.

Put $\Delta=1+p^6-k^2/4$ and take $\Delta\ne0$. The diagonal decomposition is the symmetric tensor on the four cubics $u^3,T^3,x^3,w^3$ with the indicated coefficients. At $d=0$ the equations of [the split calculation](cyclic-split-restrictions.md#1-solving-for-the-split-restrictions) give
$$
 r=s=0,\quad j^2=-\Delta,\quad t^2=-1,\quad
 \ell=-i^2/(2t),\qquad i(i^3-8j)=0.
$$
The diagonal case is $i=0$.

## 1. The visible families

Hold $p$ fixed initially. Use the graph chart
$$
 v=pT+a u+b w+c x,\qquad y=d u+e w+fT+g x.
$$
For the three axes $a,b,c$ of this chart with all other coefficients zero, there is a local rank-four presentation. For $a$ factor the binary form in $u,T$ into two cubics, leaving the squares $x^6,w^6$. For $b,c$ keep the square $(u^3+kT^3/2)^2$, factor the remaining binary form in $w,T$ or $x,T$ and keep the last pure sixth power. Start with the two relatively prime binary cubics over the diagonal split. They lift uniquely up to inverse scaling, by the derivative of multiplication of the two cubics. The three curves in the presentation scheme are smooth, with independent tangents.

At the diagonal three-space the quotient by the four cubics is the box $0\le m_i\le2$. The normal map is given by the eight columns $F_v L,F_y L$ for the four linear coordinates $L$ in each slot. Here $F_v$ vanishes in the quotient and $F_y$ reduces to $ku^2xw^2$. The normal map has rank two. Including $p$, this leaves six tangent directions, of which $d,e$ can leave the fixed hyperplane.

## 2. A multiplicity upper bound

We bound the completed three-space and symmetric tensor incidence over the algebraic closure of $\mathbb Q(p)$, with $p$ the coordinate of the central line. This treats components through its generic point and permits $p$ to vary in the family. Hold $p$ as a coefficient in this local calculation. Write
$$
 Z=(u^3,T^3,x^3,w^3)^t,\qquad
 H=\begin{pmatrix}1&k/2\\k/2&1+p^6\end{pmatrix}\oplus I_2.
$$
Parametrize tensors near the diagonal by
$$
                  (Z+H^{-1}B)^t H (Z+H^{-1}B)
$$
where $B$ is a column of cubics. For each degree-six monomial outside the box, choose the first cube dividing it in the displayed order, and allow the quotient monomial only in the corresponding slot for this product. This uses 74 parameters. The derivative $2Z^tB$ is an isomorphism onto the non-box coefficients, so this is a formal coordinate chart by the dimension 74 of the smooth rank-four tensor stratum.

Solve for $f,g$ by the two box coefficients $u^2Txw^2,u^2x^2w^2$ and solve the non-box part for $B$. The remaining eight coefficients are power series in $a,b,c,d,e$ of order at least two. The [replay](cyclic_axis_splits.cpp) computes them to order eleven at $p=1$ modulo 1009. At each order it subtracts the quadratic term in the already known $B$ from $F|-Z^t H Z$, corrects $y$ by the two box coefficients divided by $-k$, and then assigns half the non-box coefficients. It stores the second row of $B$ after subtracting $k/2$ times its first row to evaluate the inverse form. The series are regular at this reduction to every order by the unit denominators.

The replay row-reduces all truncated monomial multiples of these eight series through degree eleven, lowest degree first and within a degree lexicographically largest first in $a,b,c,d,e$. It splits columns by the grades $(2,1,3,5,4)$ and checks homogeneity of each series. The Hilbert function at the finite point through degree eleven is
$$
               1,5,9,13,17,18,17,18,16,14,12,11 .
$$
The standard words at degree eleven are exactly
$$
 \begin{array}{cccc}
 a^{11} & a^{10} b & a^{10} c & a^9 b^2\\
 b^{11} & b^{10} a & b^{10} c & b^9 a^2\\
 c^{11} & c^{10} a & c^{10} b .
 \end{array}
$$
Multiples of each pivot monomial remain initial monomials in all larger truncations, by multiplying the entire relation. Every divisor of degree eleven of a later standard word must be on the list. This gives at most eleven words in every later degree, by increasing the large exponent in these patterns. For example a word with a variable of exponent at least eight cannot have three factors outside that variable. The finitely many smaller exponents give the same assertion by taking a degree-eleven divisor, which already requires an exponent at least nine.

At **each truncation order**, the cumulative length at the characteristic-zero generic point is at most the cumulative length after reduction, by the rank inequality on all multiples. No comparison of individual differences across fields is required. The upper bound is therefore $11m+O(1)$ through degree $m$. By Hilbert–Samuel theory the local dimension is one, since the axes exist, and the multiplicity is at most eleven. This bound also holds at $p=1$ with $p$ held fixed.

## 3. Lengths along the axes

Work at the generic point of an axis on the chosen binary branch. Denote its binary cubics by $P,Q$ and the quotient in the two binary variables by $R$. Then $R_4$ is one-dimensional and $R_{\ge5}=0$. Write $v_0$ for the current binary linear form. Perturb $v_0$ by a linear combination $L$ of the other two variables. The first order change $6v_0^5L$ is absorbed in the product $PQ$, since $v_0^5$ is a sum of quadratic multiples of $P,Q$. This gives two independent transverse tangents at each generic axis, hence length at least three.

There is one additional unit of length on each of the first two axes. After the preceding correction the second-order residual is a binary quartic times $L^2$. Modulo the four cubic generators this belongs to $R_4$ times the three quadratic monomials in the other variables. The same is true of the following changes of $y$ at order two, and each supplies a nonzero vector in this three-dimensional space.

* On the $a$-axis use a multiple of $w$. Modulo the generators the vector is
  $k(v_0(u^3+T^3)xw+uT^3w^2)$.
* On the $b$-axis use a multiple of $u$. The vector reduces to
  $k((1-k/2)T^3v_0ux+u^2T^3w)$, since $u^3=-kT^3/2$ and binary quintics vanish.

To check nonvanishing in both cases let $z$ be the binary variable other than $T$, and $\lambda$ the axis parameter. At zero the generators can be taken to be $z^3,T^3$. The first variation of the binary sextic is $6p^5 zT^5$. In the binary Gram presentation the second generator $T^3$ therefore changes by $(3p^5/\Delta)\lambda zT^2$ to first order, modulo the old generators. This follows from the bottom right entry $1/\Delta$ of the inverse binary matrix, for either choice of completed square. In $R_4$ the class of $zT^3$ has nonzero derivative $-(3p^5/\Delta)z^2T^2$. We use $p\ne0$.

Choose the quadratic correction of $y$ in the two transverse parameters to cancel one coordinate of the residual. Impose at most two scalar quadratic equations in those parameters and kill their third power ideal. The remaining residual lies in the four-cubic ideal and is absorbed by a second correction of the cubics. This constructs a transverse quotient of length at least $1+2+1=4$, since the two transverse parameters themselves are plane coordinates. More explicitly these lifts can be made over the fraction field of the completed chosen axis using the binary factorization, with the axis parameter unchanged. All other coordinates specialize to the axis modulo the nilpotents, so this gives a quotient of the localization at that branch.

By the associativity formula for multiplicity, these three smooth branches already contribute at least $4+4+3=11$. Equality leaves no further reduced branch at the generic point of the central line. This argument need not rule out an embedded point.

## 4. The other normalized splits

Now take $i^3=8j$ and $p\ne0$. The four generators can be taken as
$$
 u^3+kT^3/2,\quad w^3,\quad P=jT^3+iTx^2,\quad Q=t x^3+(t i^2/2)T^2 x.
$$
They are a regular sequence, since $P,Q$ have no common projective zero. In the binary quotient $R$ on $T,x$,
$$
 T^3=-8Tx^2/i^2,\quad T^2x=-2x^3/i^2,\quad Tx^3=x^5=0,\quad
 T^4=16x^4/i^4\ne0.
$$
The whole quotient is free over $R$ on $u^m w^n$ with $0\le m,n\le2$. The $F_v$ columns vanish. Here $F_y$ reduces to $k(u^2xw^2+uT^3 w)$. Multiplication by $T,x$ gives independent $u^2w^2 R_2$ components, while multiplication by $u,w$ gives independent $u^2w R_3,uw^2 R_3$ components, respectively. These four columns are independent and their span misses $R_4$ times $\langle u^2,uw,w^2\rangle$.

In a slice fixing $p,c$, write $L=a u+b w$. The identity
$$
 T^5=P A+Q B,\qquad
 A=8T^2/i^3+64x^2/(3i^5),\qquad B=64t Tx/(3i^4)
$$
absorbs the first variation by changing $P,Q$ in the two negative squares by $-3p^5(A,B)L$. At second order the residual coefficient of $L^2$ has class
$$
  15p^4T^4+9p^{10}(A^2+B^2)
       =15p^4(1+64p^6/i^6)T^4\ne0
$$
because $i^6=64j^2$ and $k^2/4\ne1$. All three quadratics in $a,b$ are obstructed, giving length at most three on this slice. The freedom in a lifting frame causes no ambiguity, since the multiplication derivative on rank-four tensors is injective by the Koszul syzygies of the four cubics.

Allow $p,c$ to vary again. The completed incidence is finite over the power series ring in these two parameters with at most three generators by the finite slice length and completeness. The family on $y=0,\ v=pT+cx$ from binary factorization extends over this base, with two transverse infinitesimal directions from the same binary quintic argument as before. It gives a free quotient of rank three by taking square-zero transverse parameters. Thus the whole module is free of rank three and the reduced germ is just this family.

## 5. Scope and replay

Each reduced family just obtained stays on $X\cap\{y=0\}$, smooth by reduction at five. This gives zero trace for the curve constructions there by [restriction](cyclic-pfaffian-dominance.md#consequences-for-curve-families). The argument is local, including the condition that $p$ be general in the diagonal test. It does not apply to the rank drop $\Delta=0$ or rule out other rational correspondences.

Run from the repository root with assertions enabled.

~~~sh
g++ -O3 -std=c++17 research/cyclic-triple-residual/cyclic_axis_splits.cpp -o /tmp/cyclic-axis-splits
/tmp/cyclic-axis-splits
~~~

The finite rank calculation is exact. The local algebra and geometric arguments are proofs for review. There is no Lean claim.
