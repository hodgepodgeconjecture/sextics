# The first lift of the star and the next obstruction

**Result for review.** For the [1291-line star](cyclic-prym-star.md), the three middle rows at each vertex and every ordinary row can be solved simultaneously modulo 25 on a two-dimensional base. In the divided equations the next system has coefficient rank **6** and augmented rank **7** after elimination of 7740 leaf variables. In particular the star through the displayed seed does not lift modulo 125 over an unramified trait. There is also an obstruction to an actual characteristic-zero smoothing at a general point of this surface, even after ramification.

We treat the indicated nodal maps with a central component and 1290 leaves, each mapped isomorphically to its line. Extra components, other incidence patterns, and lifts of rationally equivalent cycles of different shape are outside this test.

## One chart for all the nodes

Use the protected polynomial and the affine chart $y=1$. In record order, at the center use $A u+B$ with $A_y=0$, $A_T=B_y=1$. On the $i$th leaf use $D_i w_i+P_i$ with $(D_i)_y=0,(D_i)_T=1$ and $P_i=B+s_i A$ on the special fiber. Use variables with these same coordinate normalizations over the valuation ring, with the $s_i$ distinct in the residue field. In the lift fix $B_T$ to a constant lifting its value at the seed. On the surface chart, translating $u$ lets us make the same choice for all central lines, changing the $s_i$ correspondingly. This forgets the special contact mark $B$ on the central line as a free variable.

The rational function of interest is
$$
     g(u)=A u+B+\sum_i\frac{5\lambda_i D_i}{u-s_i},
          \qquad w_i=\frac{5\lambda_i}{u-s_i}.                         \tag{1}
$$
Each $\lambda_i$ is a unit. The proper family of domains is obtained by adjoining the graphs of $(u-s_i)w_i=5\lambda_i$ with $u,w_i$ in projective lines. Near each node this is precisely the indicated node chart and the other $w_j$ are regular functions. The expression $A u+B+\sum D_i w_i$ maps to projective space, since $y=1$ away from poles and at each infinity the leading vector has $T$ coordinate 1. The central infinity and the leaf infinities are disjoint. This works also over a quotient of the valuation ring.

For an actual smoothing with this special map the chart follows from partial fractions. Here are details. After splitting the components and sections, the pullback of $y=0$ consists of simple zeros, one on each component away from the nodes. They lift to sections by smoothness and simplicity there, with no other zeros by degree. Mark the central zero as infinity. A coordinate on the central line lifts by the degree-one bundle of this section, contracting the special leaves. Indeed that bundle has two sections and zero first cohomology on the special tree by normalization, is generated there, and the sections lift by cohomology and base change. The generic curve is a smooth rational curve with a section. The leaf zeros have distinct finite coordinate values $s_i$ reducing to their attachment points. The generic partial fractions have the form (1) initially with arbitrary nonzero residues $\mu_i D_i$ in place of $5\lambda_i D_i$. At each leaf pole its direction is the image of that zero, giving the stated normalization by $T$. All coefficients are integral. For example, evaluate at enough distinct sections on the smooth central open, away from the poles. The interpolation matrix for $u,1,1/(u-s_i)$ is invertible on reduction by clearing the distinct simple factors. The residues reduce to zero because the central map is linear. Affine changes of $u$ now impose the two $T$ normalizations on the central polynomial part.

In the coefficient of $w_i^4$ at the $i$th pole, now using $w_i=\mu_i/(u-s_i)$, one obtains exactly
$$
 5 E_2(D_i,\widehat P_i)+\mu_i \nabla F(D_i)\cdot\widehat A_i,\quad
 \widehat P_i=B+s_i A+\sum_{j\ne i}\frac{\mu_j D_j}{s_i-s_j},\quad
 \widehat A_i=A-\sum_{j\ne i}\frac{\mu_jD_j}{(s_i-s_j)^2}.
$$
Here the divided coefficient $E_2$ is integral before reduction. In fact the two terms use respectively four and five factors of $w_i D_i$. Both $E_2(D_i,P_i)$ and $H(D_i,A)$ are nonzero on our open. Hence every $\mu_i$ must be five times a unit even after ramification.

## The equations and the first lift

Use the polynomial part of $F(g)$ at $u=\infty$ in powers $0$ through $6$, and the principal part at each pole in **positive** powers of $w_i$, from $1$ through $6$. These coefficients are regular expressions in the parameters with the differences $s_i-s_j$ inverted. They are the coefficients of a partial fraction decomposition in the basis $1,u,\ldots,u^6,w_i,\ldots,w_i^6$. One can first work with independent variables over a characteristic-zero field where rational partial fractions are unique, then use the identity integrally. It holds as an identity of sections on the graph family allowing pole orders six at the marked infinities, including after reduction. The sections in this basis are independent on the special tree by restricting to the individual components and they give the full degree count.

For each component divide the three coefficients at powers $2,3,4$ by five. They are divisible as polynomials over the indicated base ring, since modulo five all corrections in the local expansions disappear and the Fermat form has only the four outside terms. The resulting **normalized system** has $7+6n$ equations in $8+6n$ variables for $n=1290$. A characteristic-zero solution must satisfy it integrally. For a lift just modulo 25 only the undivided rows need to vanish modulo 25, so that the three normalized middle rows are needed modulo five.

On reduction the ordinary central conditions are the four Hermitian pairings for $A,B$. The ordinary leaf rows are $H(P_i,D_i),H(D_i,P_i),H(D_i,D_i)$. The middle leaf rows, in ascending power, are
$$
 E_4(D_i,P_i),\quad E_3(D_i,P_i),\quad E_2(D_i,P_i)+\lambda_i H(D_i,A).
$$
The central quadratic is
$$
        \Phi(A,B)+\sum_i \lambda_i H(A,D_i)(U-s_iV)^2 .
$$
For example the extra positive-power term on the leaf comes from $5\lambda_i A/w_i$ paired with $w_i^5 D_i^{[5]}$. The regular changes of the constant vector have only outside effects. At the center take the polynomial parts of $u^5/(u-s_i)$ to obtain the three middle terms, using $1/2=-2$ modulo five.

These rows all vanish on the marked surface by the [sum rule and sixfold contact](cyclic-prym-star.md#six-contacts-merge). In particular
$$
                       \lambda_i=-E_2(D_i,P_i)/H(D_i,A) .
$$
For each leaf the six normalized rows have invertible Jacobian in its four direction coordinates, $s_i,\lambda_i$. First differentiate $H(D_i,P_i)$ in $s_i$ with nonzero coefficient $H(D_i,A)$ and no direction derivatives. Then use the four-row direction Jacobian of the contact, and finally the coefficient of $\lambda_i$. The four ordinary central rows have independent gradients, as in the Fano variety calculation. Thus all ordinary rows have independent gradients, including those on the leaves since they are a subset of the six independent rows there. Lifting over the square-zero ideal from five to 25 solves them. All middle rows of the original system are already zero modulo 25. For the family take an étale coordinate chart on the smooth surface splitting the leaves, lift that étale chart modulo 25, and work locally with the invertible minors. This gives the simultaneous first lift, with all node parameters nonzero modulo 25.

## The order-125 test and why ramification does not help here

At the displayed point choose any lifts of the parameters. Compute the normalized system modulo 25 and divide its values by five. Linear correction in increments of five would have to cancel this vector. The ordinary rows of the normalized system are needed here only modulo 25. Failure to solve the system already obstructs vanishing of the original equations modulo 125.

Eliminate the six columns and rows of each leaf. With central columns $A_u,A_v,A_x,A_w,B_u,B_v,B_x,B_w$ take the central rows in order $0,1,5,6,2,3,4$. The replay gets pivots in the first six columns on the first six rows. The final reduced row is
$$
                           (0,0,0,0,0,0,0,0\mid1).                  \tag{2}
$$
The sign convention is matrix times correction plus constant equals zero. The replay also applies the corrections with the last two variables free set to zero and substitutes again before division. All leaf rows and all other central rows pass at the needed orders, with coefficient **50** modulo 125 in power four of the central polynomial part of $7F$.

For the ramified implication consider the smooth scheme cut out by the normalized leaf rows and the first six central rows. Near the chosen point it is smooth of relative dimension two over the unramified base, by the same pivots. We can work étale locally with one ordering of the leaves. The last normalized function $f$ vanishes on a neighborhood of this point in its special fiber. Indeed the two-dimensional marked surface maps to this special fiber by the construction, translating $u$ to fix $B_T$. It has two-dimensional image. The mark of a nonzero rank-one quadratic is unique and is recovered algebraically from the line, as the kernel. Thus forgetting it does not drop dimension. The special fiber is smooth of dimension two here, and we use the component through the point. Alternatively the induced map of local germs has a left inverse given by recovering that kernel. The sum rule makes $f$ zero on the dense image, hence zero on this reduced special fiber locally.

Consequently $f=5h$ on this smooth scheme near the point. The value of $h$ on reduction is independent of the chosen first corrections satisfying the first rows. Equation (2) gives value 1. Thus $h$ is a unit there and on a dense open of this special component. No trait of mixed characteristic with center there, of any ramification, can satisfy $f=0$. This proof uses the surface identity and the full minor. A rank mismatch for one unramified lift by itself would not justify the ramified conclusion.

## Exact replay

Use Python 3.10 or later, python-flint 0.9.0, SymPy, PyYAML and a C++17 compiler. Run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_star.py
~~~

The [program](cyclic_prym_star.py) reads the six mixed monomials from the protected record. It compiles a [candidate generator](cyclic_prym_star_directions.cpp) in a temporary directory and uses a [finite algebra](cyclic_prym_star_ring.py) for the checks. No stored list of algebraic points is needed.

### Recovering the directions

Write $t=z^5$, $P=B+tA$. On $D_y=0$ the cross equations are the two linear equations in $D$ with rows $x=P^{[5]}$, $y'=B^{[1/5]}+zA^{[1/5]}$. Eliminate the first two coordinates, scaling the resulting basis by the two-column minor. The residual forms in three variables have degrees $6,3,2$. On degree-nine monomials, choose for each row the first pure power of the indicated degrees dividing the row monomial and multiply the corresponding equation by the quotient. The generator interpolates the determinant and three entries of the adjugate applied to a fixed vector. Indeed at a simple rank drop the right kernel should give the monomial evaluations, whose first three coordinates have the ratios of the desired point when the first coordinate is nonzero. The bound 5367 uses $10,27,18$ rows of coefficient degrees at most $156,93,72$. Interpolation takes place over the extension of order $5^6$.

The generator is only a search. Intersect the candidate factors with actual equations and keep a squarefree monic polynomial $r$ of degree 1290 with nonzero constant term. In $k[z]/r$ the recovered direction is normalized to $D_T=1$. The code changes generators to $t=z^5$ and checks the inverse substitution. The resulting modulus $m$ has the fifth powers of the coefficients of $r$. It is squarefree, so the $t$ values are distinct. The replay checks every Hermitian equation and divided row, unit conditions including $E_2,H(D,A)$, and every direction minor by invertible elimination on this algebra. In particular no irreducibility or completeness assumption about the candidate search is used.

### The trace and the higher rows

Lift the coefficient field by $b^3+3b+3$ and the finite algebra by a monic lift of $m$, using coefficients modulo 125. All 1290 sheets can be handled simultaneously. For a function $a$ on the roots, the rational function
$$
       \sum_i\frac{a(s_i)}{u-s_i}
                 =\frac{(a m'\bmod m)(u)}{m(u)}
$$
is the partial fraction identity over the unramified splitting algebra. The coefficient at $1/u$ is the trace. At each $s_i$ subtract the principal part and take the constant and linear coefficients $c_0,c_1$. For numerator $N_0$ they are
$$
      c_0=(N_0'-a m''/2)/m',\qquad
      c_1=(N_0''/2-c_0 m''/2-a m'''/6)/m'
                     \quad\bmod m .
$$
All these divisions are by units. The same trace identity over the residue field is used for changing generators in the finite algebra by taking every fifth moment.

Use $a=\lambda D$ componentwise. At infinity take the first five moments of $a$ for the negative powers in (1), which suffice through power zero in the sextic. At leaf $i$, the expression to substitute for its positive powers is
$$
           D_i w_i+P_i+5c_{0,i}
                 +\frac{5\lambda_i}{w_i}(A+5c_{1,i})\pmod {125}.
$$
Terms further down the Laurent series are divisible by 125. After $s_i$ moves by $5\delta_i$ the code uses the updated $a$ and adds
$5(\delta_i c_{1,i}(a)-c_{1,i}(a\delta))$ to $c_{0,i}$, which is the first-order change of the regular part by variation of the differences $s_i-s_j$. Higher changes have no effect at the stated order.

The linearized system uses the four Hermitian derivatives and the derivatives of the divided coefficients. For each central middle row $j=2,3,4$ in ascending power add the derivative of
$$
                       \operatorname{Tr}(\lambda s^{4-j}H(A,D)).
$$
This is the Schur complement after solving on each leaf. For the two surface derivatives of the leading trace instead differentiate the contact equations on the surface including $H(v,B)=0$. At each leaf first solve $\delta s=-H(D,\delta B+s\delta A)/H(D,A)$ before differentiating its four remaining direction equations. The two calculations use different column sets.

The expected signed moments are $(b^2+4b+4,0,0)$, the two source traces are $2b^2+1,3b^2+4$, and the final rank and substitution are (2) and 50. The finite checks are exact. The geometric arguments and their scope require review. Prepared with OpenAI Codex assistance. No protected certificate or Lean verification is claimed.
