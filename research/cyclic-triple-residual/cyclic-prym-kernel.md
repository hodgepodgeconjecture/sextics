# A square identity for a surface with a cyclic deficiency module

**Theorem for review.** In the [surface construction](cyclic-prym-adjoint.md#2-starting-from-a-center), take a surface cut out by the rank drop of four sections of a rank-five kernel bundle from six forms. For the **ordinary ideal square**, the normal derivative always interpolates. This holds for arbitrary syzygies on $X$, including ones that do not lift to syzygies on projective space. It holds for unequal twists and for forms that do not make a regular sequence on projective space. In particular **no smooth surface of this form** supplies the proposed obstruction.

The argument gives a polynomial lift for the square of a specific section that itself represents the generator of the deficiency module. The proof also gives a test for more than six forms. A [second argument](cyclic-prym-symbolic.md) treats all symbolic squares and any number of forms. Both arguments leave open the use of just a proper component and other presentations. We give no successful support.

## Setup

Take the [smooth sextic](../../data/cyclic-triple-residual/instance.rec) $X=(F=0)$, and let $f=(f_1,\ldots,f_m)$ be forms of positive degrees $a_i$ with no common projective zero **on $X$**. Put
$$
       P=\bigoplus_{i=1}^m\mathcal O_X(-a_i),\qquad
       E=\ker(f\colon P\to\mathcal O_X),\qquad
       C=\bigoplus_{i=1}^{m-2}\mathcal O_X(-b_i).
$$
Use a map $\beta\colon C\to E$ of generic rank $m-2$ whose maximal minors define a reduced surface $S$ of pure codimension two on $X$. Write $\beta_i$ for the columns, $\mathcal I$ for the ideal of $S$ on $X$, and $h=\sum b_i-\sum a_i$. The Hilbert–Burch sequence is
$$
           0\to C\xrightarrow{\beta} E\xrightarrow{q}
                                      \mathcal I(h)\to0 .
$$
The determinant map $q$ is obtained by appending the argument to the columns and using $\det E=\det P$. We also use $q$ for a lift to a row on $P$. All rows, columns and exterior elements use the twists dictated by these sums. Thus the $i$-th entry of $q$ has degree $h+a_i$.

Write $R=\mathbb C[Z]/(F)$ for the homogeneous coordinate ring in this note, and $J=(f_1,\ldots,f_m)$ in that ring. The vanishing of intermediate cohomology of line bundles on $X$ and the two sequences give
$$
        H^1(\mathbb P^5,\mathcal I_{S/\mathbb P^5}(t))
                  \simeq H^1(X,E(t-h))\simeq (R/J)_{t-h}.            \tag{1}
$$
On $S$ the row has the form $q=\lambda f$. The section $\lambda$ of $\mathcal O_S(h)$ represents the generator in (1) up to sign. Indeed apply $q$ to local lifts of $1$ under $f$. Their differences give precisely the connecting class modulo polynomial lifts. Changing the row by a polynomial multiple of $f$ shifts $\lambda$ by a polynomial. We will use a particular choice of row.

## A pair of exterior primitives

For now suppose $m=6$. Denote contraction on multivectors by $\delta=\iota_f$. All positive Koszul homology in positions at least two vanishes over $R$. Indeed $R$ is Cohen–Macaulay of dimension five, and the basepoint-free ideal has height five. The homology is supported at the vertex. In the local ring one may take five independent constant linear combinations of the entries that form a regular sequence, by successive prime avoidance over the infinite field. After the Koszul resolution on these five, only a one-element complex remains. The graded vanishing gives homogeneous primitives.

Use polynomial representatives with
$$
      f\beta_i=F r_i,\qquad A=\beta_1\wedge\beta_2,\quad
      B=\beta_3\wedge\beta_4.
$$
Here $A$ denotes a bivector, separate from the source polynomial. Pick three-vectors $U,V$ with
$$
             \delta U=A-F K,\qquad \delta V=B-F L                   \tag{2}
$$
for polynomial bivectors $K,L$. They exist since $A,B$ are cycles modulo $F$. For the coordinate volume $\mathrm{vol}$ on six-vectors put
$$
\begin{aligned}
 q(w)&=\mathrm{vol}(U\wedge B\wedge w),\\
 q'(w)&=\mathrm{vol}(A\wedge V\wedge w),\qquad
 q_0=(q+q')/2 .
\end{aligned}
$$
Both rows lift the same maximal-minor map, with common orientation. In fact on $X$ the five-vectors contract by $f$ to $A\wedge B$. On $X$ also
$$
                 q-q'=\mathrm{vol}(U\wedge V) f
$$
by contracting the six-vector and wedging with $w$. Write $\lambda,\lambda',\lambda_0$ for their coefficients on $S$.

### The square lifts

Form the five-vector
$$
                        W=(\iota_q U)\wedge V .
$$
Its contraction by $f$ vanishes on $X$. Indeed $q$ kills all four columns there, so $\iota_q A=\iota_q B=0$. Moreover $\iota_q(U\wedge B)=0$, since $q$ is the volume dual of that five-vector. Thus $(\iota_q U)\wedge B=0$ too. These are exactly the two terms needed in $\delta W$.

It follows that $\mathrm{vol}(W\wedge -)=p f$ on $X$ for a global section $p$ of $\mathcal O_X(2h)$. This is a polynomial restriction, by the hypersurface sequence. On $S$, $W=\lambda A\wedge V$ and therefore $p|_S=\lambda\lambda'$. This proves
$$
       \boxed{\qquad
        \lambda_0^2=\left.(p+\mathrm{vol}(U\wedge V)^2/4)\right|_S .
        \qquad}                                                       \tag{3}
$$

### Normal errors lift after multiplication

Define the polynomial row $g$ by $q_0\beta=F g$. Then each $g_i$ reduces to an element of $J$ on $X$. We prove this first for $q$. It kills $\beta_3,\beta_4$ identically. For $i=1,2$ put
$$
       Z_i=U\wedge\beta_i,\qquad H_i=K\wedge\beta_i+r_i U .
$$
Equation (2) gives $\delta Z_i=-F H_i$, hence $\delta H_i=0$ already in the polynomial ring. Both $Z_i$ and $H_i$ are cycles modulo $F$, in positions four and three. Thus their entries belong to $J$ modulo $F$ by the same Koszul argument. Contracting the zero seven-vector $Z_i\wedge V$ gives
$$
        q(\beta_i)=F\,\mathrm{vol}(H_i\wedge V+Z_i\wedge L).
$$
This proves the claim for $q$. Interchange the pairs for $q'$ and average. In particular every $\lambda_0 g_i$ on $S$ is polynomial since $\lambda_0 f=q_0$ there.

## Passing to all ordinary squares

Suppose the homogeneous polynomial $D$ of degree $d$ restricts to a section of $\mathcal I^2(d)$ on $X$. We record why we need not assume that this section globally lifts to a symmetric square of $E$. The ordinary square has the resolution
$$
 0\to\bigwedge^2 C\to C\otimes E\to\operatorname{Sym}^2 E
                  \to\mathcal I^2(2h)\to0 .
$$
Indeed append $\mathcal O_X(2h)$ and the quotient by $\mathcal I^2$ at the right using the two copies of the determinant map. The complex is exact off $S$ where $\beta$ is a subbundle. In codimension two on $S$ the rank of $\beta$ drops by just one, since a larger drop makes all maximal minors vanish to order at least two, contradicting generic reducedness. The map from $\bigwedge^2 C$ retains full rank there since the kernel of $\beta$ has dimension one on the fiber. Thus the three rank-drop bounds from left to right are at least $3,2,2$, and the Buchsbaum–Eisenbud exactness criterion gives the resolution.

Modulo the image of $C\otimes P$ in $\operatorname{Sym}^2 P$, the local lifts agree. That image has zero $H^1$ in all twists. The kernel of $C\otimes P\to\operatorname{Sym}^2 P$ is $\bigwedge^2 C$ by the subbundle calculation off $S$ and extension of the unique preimage across codimension two. Now use the line bundle vanishings. We obtain a global symmetric polynomial matrix $M$ representing a lift in $\operatorname{Sym}^2 P(d-2h)$. It satisfies
$$
           D=q_0 M q_0^{\mathsf t}\bmod F,\qquad
           M f^{\mathsf t}=\beta c+F w                                \tag{4}
$$
for some polynomial columns $c,w$. In fact on $X$ the contraction in the second equation lands in $\operatorname{im}\beta$ by construction, and $\beta$ identifies its source with that image. The entries of $c$ thus lift from line bundle sections too.

On $S$ write $\nabla D=\lambda_D\nabla F$. This makes sense since $D$ vanishes doubly there. Replacing $D$ by the first expression in (4) only changes $\lambda_D$ by a polynomial. Differentiate **before** restricting to $S$. In row notation,
$$
 \boxed{\quad \lambda_D=
      2\lambda_0 g c+\lambda_0^2(f w-r c)\quad
       \text{up to polynomial restriction} .\quad}                  \tag{5}
$$
Indeed $(d q_0)\beta=(g-\lambda_0 r)dF+\lambda_0(df)\beta$ on $S$ by differentiating both row products with $\beta$. Also $f M f^{\mathsf t}=F(r c+f w)$. Substitution in $d(q_0 M q_0^{\mathsf t})$ cancels the two terms in $(df)\beta c$ and gives (5). Both summands interpolate by (3) and the normal error calculation. Hence every sextic multiple interpolates too. This proves the theorem.

## Scope of the exterior calculation

* For a reduced surface the derivative condition in the center search gives membership in the symbolic square, by checking at smooth generic points. At a local complete intersection it is the ordinary square. Even in the singular case, in this setup a difference requires a curve of rank drop by at least two. In fact away from that locus the determinantal normal form gives a local complete intersection. At closed points the displayed square resolution gives projective dimension at most three for the quotient, hence positive depth on the smooth fourfold. Thus no embedded prime at a closed point can account for a difference.
* For $m>6$ this exterior argument requires control of some Koszul products. Split the $m-2$ columns into blocks of sizes $a,b\ge1$, with products $A,B$ in positions $a,b$. If both products are boundaries on $X$, and $a,b\ge m-5$, the same cancellation holds. Take primitives of degrees $a+1,b+1$ in the exterior algebra. The row for $A\wedge V$ needs the sign $(-1)^a$ so that contraction gives $A\wedge B$. The difference of the two rows is still a signed $\mathrm{vol}(U\wedge V) f$, and the dual of $(\iota_q U)\wedge V$ restricts to $(-1)^a\lambda\lambda' f$. The normal error argument uses only cycles in positions strictly greater than $m-5$, which are boundaries by the regular sequence argument with $m-5$ remaining elements. The other signs there do not affect ideal membership. In particular with **seven** generators a single pair whose product vanishes in Koszul homology suffices for exclusion, using a complementary triple. For five generators any split into one and two works.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_kernel.py
~~~

The [replay](cyclic_prym_kernel.py) checks contractions, the square identity, divisibility identities in the exterior algebra and the differential expansion. It is a finite check on the calculations. The geometric, resolution and universal arguments require mathematical review. Prepared with OpenAI Codex assistance.
