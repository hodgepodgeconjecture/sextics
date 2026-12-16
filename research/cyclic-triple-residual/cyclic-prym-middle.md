# No Tate eigenvalues in the fixed pair

Use $X,V=V^+\oplus V^-$ of the [fixed-member theorem](cyclic-prym-fixed.md) at $k=5/7$. We prove the following statements for review. See also the [full primitive test](cyclic-prym-primitive.md) and [one-prime argument using endomorphisms](cyclic-prym-centralizer.md).

1. At $p=37$ the crystalline Frobenius on $V$ has **no eigenvalue $p^2\xi$ with $\xi$ a root of unity**.
2. Every subspace of $V$ constructed by the finite cohomological operations below is zero or $V$. In particular there are no nonzero algebraic classes in $V$.
3. Every rational algebraic correspondence $H^2(S)(-1)\to V$ from a smooth projective surface is either zero or **surjective on all 372 dimensions**. This holds also for expressions using inverses of hard Lefschetz isomorphisms.

These statements concern the protected member itself. They give no certificate and do not assume the Hodge conjecture. They leave open whether $V$ is simple for arbitrary Hodge substructures, without a construction by the indicated operations.

## Frobenius one step farther

Use the integral equation $P=7F$, $D_p=(P(Z^p)-P(Z)^p)/p$, and the [divided power calculation](cyclic-prym-fixed.md#the-divided-frobenius-formula). We recall the hypotheses used here. The indicated characters are nontrivial, with integral projectors at $p=37$ since $p=1\bmod 6$. Smoothness, freeness, reduction and Hodge degeneration on these characters follow from [the fixed calculation](cyclic-prym-fixed.md#good-reduction-and-the-first-graded-piece). The Hodge multiplicities in steps $1,2,3$ are $(41,119,26)$ in $V^-$ and $(26,119,41)$ in $V^+$. The Hodge filtration on cohomology is denoted by $F^j$. We use the crystalline lattice with its de Rham identification over $\mathbb Z_p$ and Frobenius $\varphi$. In particular $F^1$ is the entire lattice. We have $\varphi F^j\subset p^jF^1$ for $1\le j\le3$ by the same divided power computation. The inequality $i-v_p(i!)\ge3$ for $i\ge3$ gives the extra step here.

Work modulo $p$. Step $q$ for $q=1,2$ means $F^q/F^{q+1}$. For $h=0,1$ use the following positive Laurent indices, denoting $V^-,V^+$ in that order.
$$
 \mathcal B_{q,h}=\{\mathbf 1+m\mid m_i\ge0,\ |m|=6q,\ m_T=h\bmod 3,
             \quad m_u+2m_w=0\bmod3,\quad m_x+m_y+m_w=1\bmod2\}.
$$
Write row vectors in these indices for Laurent classes with monomials $Z^{-b}$. Fix $h$. The two ambient dimensions are $(45,484)$ for $h=0$ and $(28,355)$ for $h=1$. Multiplication by $P$ on top cohomology from the second ambient space to the first has matrix $M$ with entries $[Z^{b-b'}]P$. Write $N_q$ for a row basis of the annihilator of all degree-$6q$ gradient multiples, in the respective ambient coordinates.

### Degree-zero projection

In the divided power complex $C$ of the fixed calculation, projection to degree zero in $C/F^3 C$ gives an injection in degree four on these signs into
$$
        H^4(\mathcal O_{\mathbb P^5}/(P^3))=H^5(\mathcal O_{\mathbb P^5}(-18)).
$$
Indeed the two remaining terms are $\Omega^1/(P^2)$ and $\Omega^2/(P)$ in degrees one and two. Their $H^3,H^2$ respectively vanish on these signs by the Euler sequence and the negative-twist vanishings, since the untwisted $H^2(\Omega^2)$ is ambient. Here and below the differential forms in the divided power complex are ambient. The divided power envelope modulo the small filtration steps agrees termwise with the ordinary thickenings, as the factorials through the relevant orders are units. Filtration compatibility with the de Rham complex on the lift can also be checked in a local smooth equation coordinate. In the normal direction integration sends $P^{[i]}dP$ to $P^{[i+1]}$ and preserves the filtration counting form degree. Thus Hodge degeneration identifies degree four in the quotient with the filtered cohomology modulo $F^3$. The corresponding quotient modulo $F^2$ injects in the first ambient space as in the fixed calculation. The map between the two is multiplication by $P$, hence $M$.

For step $q$ the same projection modulo $F^{q+1}$ identifies the image with the span of $N_q$. Here are details of this last assertion. Represent the leading degree-zero cochain by $P^q u$ with $u$ of degree $-6q$ and $\partial u=P v$ for the top Laurent cochain $v$ of degree $-6(q+1)$. Such representatives come from the filtered Čech complex, and $\partial$ denotes its Čech differential. The degree-one compatibility condition implies the vanishing of the classes $(\partial_i P)v$. Indeed project the degree-one term by the Euler inclusion to six copies of $\mathcal O(-1)/(P^q)$. The differential there is $qP^{q-1}u\,\partial_i P$, and taking its coboundary and dividing by $P^q$ gives $q(\partial_iP)v$. Thus $v$ annihilates the gradient multiples. The dimensions of these annihilators, checked by the replay, equal the Hodge dimensions. This proves equality. In particular $N_2 M=0$.

### The divided matrices

For a class of step $q$, apply $\varphi/p^q$ to a lift in $F^q$. Read the output modulo $p$ and $F^3$ in the second ambient space. This depends only on the given step. Its top Laurent representative is
$$
                         P^{p-3} D_p^q v^p .                          \tag{1}
$$
Indeed the degree-zero term after division gives $D_p^q u^p$. The term $P^p/p=(p-1)!P^{[p]}$ vanishes in the quotient, and higher input filtration contributes zero modulo $p$ by divisibility. Taking the Čech coboundary and dividing by $P^3$ gives (1). Only equality modulo $p$ is needed for $\partial u=P v$ here.

For inputs in the first and second ambient spaces, form the respective arrays $S,T$ with outputs in the second space by the following coefficient extractions modulo $p^3$.
$$
          S_{b b'}=[Z^{pb-b'}]P^{2p-3},\qquad
          T_{b b'}=[Z^{pb-b'}]P^{3p-3}.
$$
Then (1) on the two input bases gives
$$
              U=N_1(-S/p),\qquad
              R=N_2((T-2MS)/p^2)\pmod p .                          \tag{2}
$$
For the term with $P(Z^p)^q$ in (1), any contributing monomial $Z^{pe}$ has $e_i\le b_i-1$ for all $i$, hence equality throughout by degree. Parity excludes this. The single factor of $P(Z^p)$ when $q=2$ accounts for the product $MS$. The remaining input index after subtracting the exponent of a monomial of $P$ must be positive and is in $\mathcal B_{1,h}$. All divisions in (2) are integral entrywise before applying $N_q$.

Write
$$
       UM=A N_1,\qquad RM=B N_1,\qquad R-BA^{-1}U=D N_2.               \tag{3}
$$
The replay verifies the full equalities and invertibility of $A$. For the characteristic polynomial of $\varphi/p^2$ on this sign we obtain, putting $a_1=\dim F^1/F^2$ and $a_3=\dim F^3$,
$$
    (-p)^{a_1}\det(X-\varphi/p^2)
          \equiv \det(A) X^{a_3}\det(X-D)\pmod p .                 \tag{4}
$$
Indeed use lifts of the two bases and complete to an adapted basis, in row convention. Multiply the first block of rows in $X-\varphi/p^2$ by $-p$. This makes the matrix integral. The first block of columns in the first two row blocks now reduces to $A,-B$ and the last row block is zero off its diagonal $X$. Eliminating the first block of columns leaves $X-D$ in the middle block by (3). The subtraction cancels the dependence on the chosen lifts from the first step.

### The finite result

The [driver](cyclic_prym_middle.py) and [coefficient kernel](cyclic_prym_middle.cpp) give the following constants and factor degrees for the monic characteristic polynomials.

| Sign | Matrix | Constant | Factor degrees |
|---|---|---|---|
| $-$ | $A$ | 11 | $3,7,8,23$ |
| $+$ | $A$ | 1 | $10,16$ |
| $-$ | $D$ | 1 | $1,1,2,4,5,8,41,57$ |
| $+$ | $D$ | 1 | $1,1,2,4,5,8,41,57$ |

The two middle polynomials are reciprocal. Their product admits **no** divisor equal to the reduction of a cyclotomic polynomial of degree at most 238. To bound the enumeration, if $n$ has $j$ distinct prime factors then $n/\phi(n)\le j+1\le 1+\log_2 n$ by bounding the successive primes below by $2,3,4,\ldots$. Thus $\phi(n)\le238$ implies $n<4096$ by monotonicity of $n/(1+\log_2 n)$ there. The product of the first six primes exceeds 4096, so $j\le5$ and $n\le1428$.

The characteristic polynomial on $V$ is rational. For instance traces of Frobenius powers composed with the rational algebraic character projector are intersection numbers on the reduction, by the cohomological trace formula. Thus if there were an eigenvalue $p^2\xi$, the characteristic polynomial of $\varphi/p^2$ would be divisible by the full rational cyclotomic polynomial of $\xi$. Multiply both sign factors by the scalars in (4) and reduce. Division by the monic cyclotomic polynomial preserves integrality of the quotient after this scaling. The reduced cyclotomic polynomial has unit constant term, so it divides the product of the two degree-119 middle polynomials, contradicting the finite check. This proves assertion 1.

## Algebraic images at the fixed member

The next step uses the **maps** in (3). It is independent of the cyclotomic test. Include cohomology of smooth projective varieties, rational Tate twists, direct sums, rational algebraic correspondences and the inverses of isomorphisms on cohomology such as hard Lefschetz. Use finite expressions from these maps by addition and composition, along with the subspaces obtained by taking kernels, images, sums, intersections and orthogonal complements by the perfect middle pairing on $V$. When taking a kernel or image with subspaces present, use the indicated restricted map between subspaces. Inverses here are linear inverses on cohomology, with no assertion that they are algebraic correspondences.

These constructions have the comparison and conjugation properties of [the projected rank proof](cyclic-prym-single.md#the-projected-rank). Indeed spread the finite diagram and specialize at an algebraic point on a smooth connected open as there. All the maps are maps of local systems and the resulting subspaces in the constant cohomology of $X$ are constant. Over number fields the comparison isomorphisms are compatible with the maps, hence with their inverses whenever defined. Exactness, strictness and duality give the same conclusions for the listed subspaces. It follows by the projected rank proof, which uses only these properties of its constructed subspaces, that the dimension in type $(3,1)$ of any such subspace of $V$ is zero or 67.

It remains to rule out a constructed subspace entirely of type $(2,2)$. Sum the translates under the diagonal group and the full finite orbit under Galois conjugation of the diagram. Each conjugate has the same Hodge dimensions by de Rham comparison and conjugation. The sum remains entirely of type $(2,2)$ by strictness. Its $37$-adic realization is Galois stable, so gives a crystalline subobject of $V$ at 37 with this filtration, by [the good reduction comparison](cyclic-prym-fixed.md#from-first-slopes-to-2). Write $K$ for the resulting filtered Frobenius subspace. It is stable under the diagonal group. The two signs split at 37, with Frobenius preserving them.

Let $H$ be the whole crystalline lattice of the pair and $K_0=K\cap H$. This is saturated in $H$ and lies in $F^2H$, since the Hodge steps are saturated. Thus $\varphi/p^2$ preserves $K_0$. Its determinant there is a unit, since weak admissibility gives $t_N(K)=t_H(K)=2\dim K$. Hence $K_0/pK_0$ inside $H/pH$ is disjoint from $F^3$ since $\varphi/p^2$ kills that step modulo $p$. Its projection into the middle step is injective.

In each sign let $x$ be any row of coordinates of this projection in the basis $N_2$. The image by $\varphi/p^2$ has coordinates $xR$ in the second ambient space. It must lie in $F^2$ again, so $xB=0$. By (3) we then have $xR=xD N_2$. The rows of the middle projection therefore form a subspace stable under right multiplication by $D$ and annihilating $B$. But the ranks of the successive block matrices
$$
                       [B,DB,\ldots,D^jB],\qquad j=0,1,\ldots
$$
are
$$
           (41,82,119)\quad\text{and}\quad(26,52,78,104,119)
$$
in the two signs, by the replay. So every such row is zero. This proves $K=0$ and rules out the original subspace.

Finally for any constructed subspace with all 67 dimensions in type $(3,1)$, its orthogonal complement is entirely of type $(2,2)$ by Hodge symmetry and the perfect pairing. That complement vanishes, giving assertions 2 and 3. No specialization of a projector involving a Lefschetz inverse is used.

## Replay

In addition to the smoothness and first-slope checks of the fixed-member theorem, run the following from the repository root with Python 3.10 or later, NumPy, SymPy, PyYAML, python-flint 0.9.0 and a C++17 compiler.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_middle.py
~~~

The kernel uses the [earlier grouped multinomial expansion](cyclic-prym-fixed.md#exact-replay-and-independent-calculation), now modulo $37^3$. It allows all counts through the total degree and uses 64-bit products of residues. The largest input index is at most 13, so the two indices for $u^3,T^3$ are at most $13p/3$ and the $vxy$ index is at most the total count. The driver verifies the divisions, the identities (3), the successive block ranks and the cyclotomic test by exact arithmetic. The mathematical arguments require separate review. Prepared with OpenAI Codex assistance.
