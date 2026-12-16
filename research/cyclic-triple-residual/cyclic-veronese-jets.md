# Second-order lifting and end-layer expansion are incompatible

Consider the [Veronese curves](cyclic-veronese.md) on the Fermat sextic. Allow any assignment of the six quadratic monomials to the six ambient coordinates and any choices of the sixth roots. Work at the generic curve parameters over a field of characteristic zero, with ambient coefficients constant in the curve parameters.

**Result.** Suppose an invariant family through Fermat lifts to this incidence through order two. Allow arbitrarily many velocity directions and arbitrary invariant second derivatives of the sextic. Then the velocities fail the end-layer expansion test of the [simplicity argument](cyclic-two-parameter-simplicity.md). In particular **no pair** can pass both tests, even with independent kernel corrections. This excludes the proposed combination of hypotheses. Failure of a sufficient arithmetic test alone says nothing conclusive about actual simplicity.

The [local calculation](cyclic-veronese-arcs.md) separately treats ramification over the specified plane. Both calculations use the exact [fixed record](../../data/cyclic-triple-residual/instance.rec), with pole parameter one and source $u^3x^3$.

## Weights and roots

Use the original order
$$
 M=(a^2,bc,b^2,c^2,ab,ac),\qquad
 z=(p,q+1,q,1,p+q,p+1),\qquad \lambda_i^6=z_i .
$$
Here $p,q$ are independent curve parameters. Put $g=a^6+b^6+c^6$ and $h=pa^6+qb^6+c^6$. For the identity assignment the embedding is $\phi_i=\lambda_i M_i$ in the ambient order $u,v,T,x,y,w$. In general the digit in position $i$ of an assignment gives the index of the scaled quadric used for the ambient coordinate $i$, starting at zero. Transport ambient exponent vectors into the order of $M$ before restricting. The ternary weight $\rho(m)$ is the exponent of $M^m$ modulo six. Write a weight such as $(1,2,3)$ as `123`.

The incidence is $F(\phi)-gh=0$ in the 91 coefficients of ternary forms of degree twelve. In normalized variations $\delta\phi_i=\lambda_i d_i$, its differential in the 92 curve and factor coefficients is
$$
 J(d,G,H)=6\sum_i z_i M_i^5 d_i-hG-gH.
$$
Every weight block has maximum rank. There are 17 one-dimensional cokernel blocks, and the kernel weights are zero and the six permutations of `015`. In each obstructed block the replay takes a row $f$ annihilating $J$ with last entry one. **Every entry is nonzero.** Thus an individual ambient monomial in this block contributes $\lambda^m f(M^m)\ne0$.

The five nonconstant sixth roots have independent exponents modulo six over $\mathbb C(p,q)$. Indeed, at the prime of each of the five distinct linear factors the other roots give unramified extensions, so adjoining its own sixth root has degree six by valuation. This argument applies successively and gives the full monomial basis. The exponent at the constant root is determined modulo six by total degree whenever the total is a multiple of six. We may take that root to be one by a common projective scaling. Hence different sextic monomials in an obstructed block cannot cancel with constant coefficients. The pure sixth powers all have weight zero.

There are 49 invariant monomials. First remove velocity terms divisible by a fifth power via infinitesimal coordinate changes. Each such term is a multiple of a Fermat partial by a linear coordinate of matching group character, so the change commutes with the given diagonal group. It acts on the embedding too, and the resulting second derivatives are still allowed. These terms also act by zero on the box shifts. Of the remaining 41 monomials retain those outside the obstructed blocks.

## Polarized equations

For each retained $m$ take a lift $v_m=(d_m,G_m,H_m)$ satisfying $Jv_m=-M^m$ by pivot columns. The actual lift has the extra factor $\lambda^m$. For each unordered pair, project the mixed second derivative to the cokernel in weight $\rho(m)+\rho(n)$. With the root factors stripped the scalar is

$$
 R_{mn}= f\left(
 30\sum_i z_i M_i^4 d_{m,i}d_{n,i}
 -G_mH_n-G_nH_m
 +D(M^m)d_n+D(M^n)d_m\right).
$$

Here $D$ differentiates as a polynomial in the six slots. This includes the diagonal Hessian when $m=n$. The three polarized equations for two velocities are the coefficients of the square of a general linear combination, with its corresponding combined lifts and ambient correction. The same argument handles larger spaces. A general combination uses every monomial in their union of supports. Write its coefficients as $c_m$.

There is no sum of two kernel weights in the cokernel. At a proposed upper bound $E$ on the support, **discard** every row whose weight can be the sum of a kernel weight and a velocity weight from $E$. This allows even more freedom than common kernel corrections would provide. No choice of lifts can change the retained rows. In particular the rows `222` and `444` are always retained. A retained row requires

$$
 \sum_{m\le n}(2-\delta_{mn})c_mc_n\,\lambda^{m+n}R_{mn}
 + \sum_\ell e_\ell\,\lambda^\ell f(M^\ell)=0 ,
$$

where $e_\ell$ are arbitrary invariant ambient second derivatives of the indicated weight. Group by ambient exponents modulo six, replacing any carry of six by the corresponding $z_i$. Inside a group clear denominators in $p,q$ and take the coefficient matrix over $\mathbb Q$. Whenever the coordinate of a pair is zero throughout its nullspace, $c_mc_n=0$. This test works for arbitrary complex constants by base change. Computing it with the full list of monomials remains valid on every smaller support.

For the original assignment 19 monomials survive first order. The two indicated rows force `000213`, `103011` and `200112` to vanish. The remaining incompatible pairs from these rows are

| Weight | Pairs |
| --- | --- |
| `222` | `020040·110211`, `020220·040200`, `020220·110031`, `020400·040020`, `040020·220002` |
| `444` | `020040·040200`, `020040·110031`, `020220·040020`, `110211·220002` |

For example in the `444` group of ambient residue `000240`, the ambient correction, square of `000123`, product `020040·040200` and product `020220·040020` give the four functions

$$
 1,\quad -1/6,\quad
 -\frac{(p+1)(q+1)}{(p-1)(q-1)},\quad
 \frac{(q+1)(p^2+4p+1)}{3(p-1)(p-q)} .
$$

The last two coordinates must vanish by their poles. The square can be absorbed. Merely checking which products have the right ternary weight would lose this distinction.

## Finite exclusion

For each support bound $E$ join a first label $a$ to every last label $a+m+n$ in the box for $m,n\in E$, now back in ambient order. Every two-step operator has this support or smaller. The end test requires

$$
 41\,|N(I)|\ \ge\ 26\,|I|
$$

for each subset $I$ of the first layer. Indeed the 26 copies of that coordinate subspace must inject into 41 copies of its neighbor span. A maximum flow with left capacities 26 and right capacities 41 finds cuts. Each exclusion is checked by recounting the neighbors of the actual subset and verifying the strict reverse inequality.

After testing this bound, remove forced squares. For an incompatible pair incident to $m$, branch by deleting $m$ or by deleting all its incompatible neighbors. Recompute which rows are free of kernel terms at every node. These branches cover every possible support, and a failed expansion bound persists under deletion.

Permutations of $a,b,c$ preserve the general seed after renormalizing the coefficient of $c^6$ in $h$ and a common projective rescaling. For this test only, swapping $x,y$ also preserves the invariant velocity space and the three label sets. The [replay](cyclic_veronese_jets.py) partitions all 720 assignments into 60 orbits of size 12. In 30, the full first-order support already has a deficient subset. In the other 30, every branch has such a subset after the second-order conditions. This proves the result without a choice of test velocities or a probabilistic rank estimate.

Run from the repository root with Python, NumPy, SciPy, SymPy and PyYAML.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_veronese_jets.py
~~~
