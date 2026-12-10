# A 14-parameter Fermat family for the cyclic triple residual

The new [upstream argument for quadric contact](../../data/quadric-contact-residual/solution.md) combines arithmetic simplicity with a nonzero curve trace. Its fixed polynomial and sector differ from ours. Here is a finite linear-algebra result for the cyclic triple residual's own sector. It supplies one ingredient for a corresponding geometric proof.

In the Fermat Jacobian ring with each coordinate truncated at exponent five, take the degrees $6,12,18$ and the numerator character of $X_0^3Y_0^3$. The three bases $A,B,C$ have sizes $41,119,26$. Take Fermat plus the span of the following invariant sextic monomials, encoded by six exponents in the protected coordinate order:

~~~
000033  000303  013110  020013  020103  040200  103011
103101  110031  130011  200112  303000  310110  400101
~~~

The family contains the protected sextic, whose six mixed terms all occur in the list. The [replay](fermat_three_layer_growth.py) constructs the forward partial shifts for these 14 directions and checks the two-step incidence graph. Its 304 edges admit a nonnegative integral flow with row sums 26 and column sums 41, total 1,066. Every middle basis label is reached from the first layer and reaches the last. With only the six mixed terms of the fixed polynomial, 31 middle labels cannot be reached and 41 have no outgoing edge.

For every nonempty proper set $S$ of first-layer labels, the flow gives $26|S|\le41|N(S)|$. Equality is impossible since 26 and 41 are coprime. The transposed graph gives strict normalized growth in the other direction. For a subspace take an echelon basis in lexicographic order. For each two-step shift, any surviving leading monomial remains leading, since translation preserves order and surviving labels have distinct images. The span of all shifted images therefore has dimension at least the number of distinct shifted leading labels. This argument allows arbitrary nonzero edge coefficients for each partial shift and applies in either direction.

**Opposite-prime linear-algebra consequence.** Let $U_+$ and $U_-$ be subspaces of the three-layer frames, possibly over different fields. Suppose the former is stable under all forward shifts, the latter under all reverse shifts, and their projection ranks onto each end layer agree across fields. Then both are zero or both are the whole frame. Indeed let $a,c$ be those common ranks. Two forward shifts map the first projection into $U_+\cap C$, giving $c/26\ge a/41$, strictly when $0<a<41$. Two reverse shifts give the reverse inequality, again strictly for a proper nonzero projection. Thus both end ranks are full or both zero. In the full case the composites furnish the entire pure terminal layer. Subtract it after one shift and middle-layer coverage furnishes the entire pure middle layer, after which full initial projection yields the whole frame. The reverse argument is identical. If the end ranks vanish, either space is confined to the middle. Its joint shift kernel is zero because every middle label has a surviving edge in the relevant direction and each individual shift is injective on its surviving labels.

The [upstream Fermat row-factor identities](../../data/quadric-contact-residual/QcrFermatPcurv.lean) describe the forward and reverse entry patterns for bounded monomial labels at primes congruent to $1$ and $5$ modulo six. The replay independently evaluates the factors for every selected direction and every frame label at 103 and 101. Applying the dichotomy to the actual generic relation space still requires the connection comparison, good reduction with matching projection ranks, and specialization. Existence also requires a nonzero supported class in this character.

**Constraint on a curve construction.** Consider the restricted ansatz $F=\operatorname{Pf}(M)+QH$ with $M$ a six-by-six alternating matrix of quadrics. Suppose its entries are eigenvectors of weights $r_i+r_j+s$ for fixed row weights and twist in the diagonal character group, and the auxiliary quadric $Q$ is a single eigenvector. If $Q$ does not contain $T^2$, the pure term $T^6$ requires a perfect matching whose three entries contain $T^2$. Thus the multiset of row weights is invariant under the reflection $r\mapsto\mathrm{wt}(T^2)-s-r$. Project to the two order-three coordinates. The square weights are $(0,0),(0,1),(0,2),(2,0)$. If $Q$ fails to cover the last weight, at least three noncollinear square weights require matchings. Composing the corresponding reflections gives two independent translations of order three. The projected row multiset would have cardinality divisible by nine, contradicting its six rows. Therefore $Q$ must cover $(2,0)$, and the only quadric monomial of this weight is $X_2^2$. This rules out a smooth auxiliary quadric under these hypotheses. A quadric combining different characters or a matrix outside the stated row grading remains possible.

From the repository root run:

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/fermat_three_layer_growth.py
~~~
