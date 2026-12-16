# The symbolic square and deformation of a determinantal presentation

**Theorem for review.** In the [surface-center search](cyclic-prym-adjoint.md#2-starting-from-a-center), take the maximal-minor locus of a map from a direct sum of line bundles to the kernel of a basepoint-free row of forms on $X$. Suppose the rank-drop scheme is reduced of pure codimension two. Then **every normal derivative on this entire surface interpolates by a polynomial**. This covers the symbolic square, any number of generators, unequal twists and syzygies defined only on $X$. It includes the proposed surface of three twisted tangent fields. It leaves open proper subcenters and other presentations.

The proof uses a skew matrix for the last column of a determinant. The matrix can be chosen while keeping the other cofactor rows zero on the surface. For a nonsplit source the argument gives a deformation test and identifies cohomological obstructions to its use. This complements the [ordinary-square calculation](cyclic-prym-kernel.md) with its separate square identity for the deficiency generator. This note and its [replay](cyclic_prym_symbolic.py) were prepared with OpenAI Codex assistance. No successful surface or Lean certificate is asserted.

## 1. The statement, including nonsplit sources

Let $X=(F=0)\subset\mathbb P^5$ be a smooth sextic over $\mathbb C$. On $X$ take
$$
 B=\bigoplus_{i=1}^m\mathcal O_X(-p_i),\qquad
 E=\ker(f\colon B\to\mathcal O_X),\qquad
 \alpha\colon \mathcal A\longrightarrow E .
$$
Here $m\ge3$, the $p_i$ are positive, the forms in $f$ have no common zero on $X$, and $\mathcal A$ is a vector bundle of rank $m-2$. Let the maximal minors of $\alpha$ cut a reduced surface $W$ of pure codimension two on $X$. In particular $\alpha$ is generically injective. Put
$$
        \det\mathcal A=\mathcal O_X(-a),\qquad
        h=a-\sum_i p_i,\qquad d=h+k .
$$
Use a degree-$d$ polynomial $D$ whose restriction to $X$ vanishes to order at least two at the generic points of $W$. This is the **symbolic square** condition. By reducedness there is a unique
$$
 \lambda_D\in H^0(W,\mathcal O_W(d-6)),\qquad
                \nabla D|_W=\lambda_D\nabla F|_W .
$$
We may assume $D|_X\ne0$, since otherwise $\lambda_D$ is a polynomial restriction immediately.

When $\mathcal A$ splits, $\lambda_D$ is always the restriction of a degree-$(d-6)$ polynomial, with negative degree meaning zero. In particular $A\lambda_D$ always interpolates for the fixed sextic label $A$.

More generally, the following are sufficient vanishings for the determinant construction, with cohomology on $X$,
$$
\begin{gathered}
 H^1(\mathcal A(k))=H^1(\mathcal A(d))=
 H^1(\mathcal A\otimes B(k))=0,\\
 H^2(\operatorname{Sym}^2\mathcal A(k))=
 H^1(\textstyle\bigwedge^2\mathcal A(k))=0.                            \tag{1}
\end{gathered}
$$
Twists on symmetric, exterior and tensor products apply to the whole product. Under (1) one has both conclusions below.

* If $\mathcal A$ and its map to **$B$** extend to the first thickening $F^2=0$ in projective space, then $\lambda_D$ is a polynomial restriction.
* For a sextic $P$, if $\mathcal A$ and its map to **$B$** extend to $X_\epsilon=(F+\epsilon P=0)$, $\epsilon^2=0$, then $P\lambda_D$ is a degree-$d$ polynomial restriction.

In both statements the target is the same sum of twists extended to the indicated scheme. The map need not take values in the deformed kernel, and no deformation of $W$ or its singular locus is required. In the split case (1) holds by the intermediate cohomology vanishings for line bundles on $X$. The map lifts to projective space by lifting polynomial entries, proving the claimed special case once the two conclusions are shown.

## 2. Choosing the appended column and the cofactors

Write $\mathcal I=\mathcal I_{W/X}$. The maximal-minor resolution and the hypothesis on codimension give
$$
       0\longrightarrow\mathcal A\xrightarrow{\alpha} E
             \xrightarrow{q}\mathcal I(h)\longrightarrow0 .         \tag{2}
$$
The determinant row $q$ appends its argument to the columns of $\alpha$ and uses $\det E=\det B$. The first vanishing in (1) lifts $D|_X$ to a column $\beta\in H^0(E(k))$ with $q\beta=D$. The combined columns $[\alpha,\beta]$ have rank at most $m-3$ on $W$. Indeed at the generic points of $W$, $D$ lies in $\mathcal I^2$ and thus has another local lift through (2) with all entries in the ideal. Modulo that ideal $\beta$ lies in the image of $\alpha$ there. The rank bound extends by reducedness.

Use the cofactor maps for the determinant of $[\alpha,\beta]$. Besides $q$ the map is $Q\colon E\to\mathcal A(d)$, with
$$
      Q\alpha=D\,\mathrm{id}_{\mathcal A},\quad Q\beta=0,\qquad
      \alpha Q+\beta q=D\,\mathrm{id}_E .                              \tag{3}
$$
Extend $q,Q$ from $E$ to $B$, using $H^1(\mathcal O_X(h))=0$ and $H^1(\mathcal A(d))=0$. We keep the same names for the extensions. Since on $W$ the cofactor maps vanish on $E$ by the rank bound, the extended rows have the form
$$
             q|_W=\lambda f,\qquad Q|_W=\Lambda f
$$
with $\lambda\in H^0(\mathcal O_W(h))$ and $\Lambda\in H^0(\mathcal A(d)|_W)$.

We claim that the column and extensions can be chosen with
$$
                              Q|_W=0 .                               \tag{4}
$$
For split $\mathcal A$ the direct proof is that $\lambda$ generates the cyclic deficiency module in [the kernel calculation (1)](cyclic-prym-kernel.md#setup). Each entry of $\Lambda$ is thus a polynomial times $\lambda$ plus a polynomial. The following argument gives the required version under (1).

Take local lifts $u_i$ in $B$ of $1$ under $f$, on an affine open cover. The connecting cocycle for $\Lambda$ is $Q(u_i-u_j)$ in $\mathcal A\otimes\mathcal I(d)$. It lifts in cohomology through
$$
              \mathcal A\otimes E(k)\xrightarrow{1\otimes q}
                           \mathcal A\otimes\mathcal I(d).           \tag{5}
$$
Here is why the indicated symmetric-square vanishing suffices. For any local $v\in E$, the element $Q(v)$ lies in $\mathcal A\otimes\mathcal I(d)$. Lift it locally through (5) to $M$. Then
$$
       (\alpha\otimes 1)M-v\otimes\beta+\beta\otimes v
                         \quad\text{lies in }E\otimes\alpha(\mathcal A)(k)
$$
by (3) and exactness of (2). Taking exterior products shows that $v\wedge\beta$ is in the image of $\mathcal A\otimes E(k)\to\bigwedge^2 E(k)$, $b\otimes w\mapsto\alpha b\wedge w$. Any lift of $v\wedge\beta$ under this map lifts $Q(v)$ under (5), by contracting with $q$ using $v\wedge w\mapsto vq(w)-wq(v)$ and then using injectivity of $\alpha$ as a sheaf map.

The kernel of the exterior map is $\operatorname{Sym}^2\mathcal A(k)$. This holds off $W$ by the subbundle calculation. Across codimension two the unique section in that locally free kernel presentation extends by normality, proving the sheaf identity. Thus $H^2(\operatorname{Sym}^2\mathcal A(k))=0$ lifts the cocycle $(u_i-u_j)\wedge\beta$ in cohomology to $\mathcal A\otimes E(k)$, proving the claim about (5).

By $H^1(\mathcal A\otimes B(k))=0$ this last cohomology class is the connecting class of some $s\in H^0(\mathcal A(k))$ under the kernel sequence of $f$. Pushing through (5) gives the connecting class of $\lambda s$ because $q u_i$ lifts $\lambda$. Hence $\Lambda=\lambda s+g|_W$ for some $g\in H^0(\mathcal A(d))$. Replace
$$
            \beta\ \longmapsto\ \beta+\alpha s,\qquad
            Q\ \longmapsto\ Q-sq-g f .
$$
These are exactly a determinant column operation and a change of cofactor extension. They preserve $D$ and (3) and prove (4).

## 3. The skew matrix

On $B$ the operator in (3) differs from $D$ times the identity by a map factoring through $f$. Thus for some $z\in H^0(B(d))$,
$$
                 \alpha Q+\beta q=D\,\mathrm{id}_B+z f .
$$
Applying $f$ gives $fz=-D$, and restriction to $W$ gives $z|_W=\lambda\beta|_W$ by (4).

There exists a matrix $L\in H^0(B\otimes B(k))$ satisfying both equations
$$
                         L f^{\mathsf t}=\beta,\qquad
                         L q^{\mathsf t}=z .                         \tag{6}
$$
For the first, the obstruction to lifting $\beta$ through contraction with $f$ belongs to $H^1(B\otimes E(k))$. Its image under contraction with $q$ in $H^1(B\otimes\mathcal I(d))$ is the connecting class of $\lambda\beta|_W$, using the same local lifts $u_i$. This class is zero by $z$. The map on these cohomologies is injective by $H^1(B\otimes\mathcal A(k))=0$ and (2). This gives the first equation. The difference $z-L q^{\mathsf t}$ now vanishes on $W$, so lifts through $B\otimes E(k)$ by the same vanishing. Add that lift to $L$, preserving the first equation and giving the second.

For a local section $v$ of $B$, lift $Q(v)$ through (5) locally by (4). In local frames of $\mathcal A$ write its lift as columns $w_i$ in $E$ with $q w_i=Q_i(v)$, using $Q_i$ for the rows of $Q$ and $\alpha_i$ for the columns of $\alpha$. Consider the matrix
$$
          T_v=\sum_i\alpha_i w_i^{\mathsf t}
                       -v\beta^{\mathsf t}+\beta v^{\mathsf t}-(fv)L .
$$
Then
$$
                          T_v f^{\mathsf t}=T_v q^{\mathsf t}=0 .
$$
The first equality uses $fw_i=f\beta=0$ and (6). The second is $\alpha Q(v)-Dv+\beta q(v)-(fv)z=0$. Thus every row, transposed, is in $E$ and killed by $q$, so lies in the image of $\alpha$ by (2).

Add the transpose of $T_v$ and take $fv=1$ locally. This puts $L+L^{\mathsf t}$ in the sheaf image of
$$
      \mathcal A\otimes B(k)\longrightarrow \operatorname{Sym}^2 B(k),
      \qquad b\otimes w\longmapsto
                     (\alpha b)w^{\mathsf t}+w(\alpha b)^{\mathsf t}.
$$
The kernel is $\bigwedge^2\mathcal A(k)$ by the subbundle calculation and extension across codimension two as above. The last vanishing in (1) gives a **global** $M\in H^0(\mathcal A\otimes B(k))$ with
$$
               L+L^{\mathsf t}=\alpha M+(\alpha M)^{\mathsf t}.
$$
Thus $K=L-\alpha M$ is skew. Replacing $\beta,Q$ by
$$
            \beta'=K f^{\mathsf t},\qquad
            Q'=Q+(M f^{\mathsf t})q-(M q^{\mathsf t}) f
$$
preserves (3) and (4), and $q\beta'=D$ still holds on $X$. The skew matrix lifts by polynomial entries on projective space since $B$ splits. Hence **the last column can be made to satisfy $f\beta'=0$ identically in ambient polynomials while the cofactor map $Q'$ vanishes on $W$**.

## 4. Interpolation and deformation

Drop the primes and use the last choice of $\beta,Q$. First assume a lift $\widehat\alpha$ of $\mathcal A\to B$ to the first thickening of $X$, with a lift of $\mathcal A$. Use hats for the lifted data there. The determinant of the lifted bundle can be identified with the same line bundle twist compatibly with the chosen identification on $X$, since $H^1(\mathcal O_X(-6))=0$ and units on $X$ are constant. Use the polynomial lift of $\beta$ from Section 3. Form the ambient determinant row, with the common determinant sign chosen to agree with $q$,
$$
                 \widehat p(v)=\det[v,\widehat\alpha,\widehat\beta].
$$
This construction uses the determinant of the whole bundle $\widehat{\mathcal A}$, so the row is global. Its reduction is $D f$, by evaluating on a lift of one under $f$ and on $E$. Consequently
$$
        \widehat p=D f+F V,\qquad
        f\widehat\alpha=F g,\qquad f\widehat\beta=0 .
$$
The coefficients $V,g$ of $F$ are global sections on $X$, with twists reduced by six. Since the determinant row kills the lifted columns, $V\alpha=-Dg$ and $V\beta=0$. Thus $V+g Q$ kills $E$ on the dense open where $D$ is nonzero, hence everywhere. It is $C f$ for a global section $C$ of $\mathcal O_X(d-6)$.

At a point of $W$ all first derivatives of the determinant row vanish, since each derivative term retains $m-2$ columns of a list of rank at most $m-3$. First derivatives here are well defined in local trivializations modulo $F^2$ at points of $X$. Differentiation gives $V|_W=-\lambda_D f|_W$. By (4), $-\lambda_D=C|_W$, proving interpolation by lifting $C$ to a polynomial.

On $X_\epsilon$ instead use
$$
      \widehat p=D f+\epsilon V,\qquad
      f\widehat\alpha=\epsilon g,\qquad f\widehat\beta=0 .
$$
Now $V+gQ=Cf$ with $C$ of degree $d$, and determinant identification uses $H^1(\mathcal O_X)=0$. At any point of $W$ choose an infinitesimal lift to $X_\epsilon$ using smoothness. The first variation of $\widehat p$ is zero by the same rank argument, while the variation of $D$ equals $-P\lambda_D$. This gives $C|_W=P\lambda_D$. The equalities on $W$ are sheaf equalities by reducedness.

### Obstructions for a nonsplit source

For the deformation by $P$ the standard obstruction to lifting $\mathcal A$ belongs to $H^2(\operatorname{End}\mathcal A)$. After a lift is chosen the obstruction to lifting $\alpha$ as a map to $B$ belongs to $H^1(\mathcal A^\vee\otimes B)$. For the first thickening both groups acquire twist $-6$. Indeed lift transition matrices on an affine cover. Their failure to satisfy the cocycle relation is a two-cocycle in endomorphisms tensored with the square-zero ideal, and after correcting it the differences of local lifts of the map give the second obstruction. Under (1), a nonzero test for $P$ thus requires a bundle obstruction or a map obstruction for every lift of the bundle.

The earlier steps also display precise sufficient tests if (1) is unavailable. One needs a lift of $D$ in (2), an extension of $Q$ to $B$, the decomposition $\Lambda=\lambda s+g|_W$, the simultaneous matrix lift (6), and a global lift of $L+L^{\mathsf t}$ through the symmetric map of Section 3. A failure of a vanishing in (1) alone does not establish failure of these lifting steps.

### The tangent surface

For $f=(\nabla F)^{\mathsf t}$, the bundle $E(6)$ modulo the radial column $x$ is $T_X$ by the Euler and normal sequences, so adjoining $x$ with $fx=6F$ realizes three twisted tangent fields in the split setup. Each tangent field lifts by Euler to a polynomial column, and subtracting a polynomial multiple of $x$ makes it kill $F$ identically, giving a skew gradient lift by regularity of the partials. The rank condition modulo the radial column is exactly the original tangent rank condition. Thus the result applies even if the three fields have a curve of rank at most one.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_symbolic.py
~~~

Use Python 3.10 or later with SymPy. The [calculation](cyclic_prym_symbolic.py) checks the column operation, the two contractions of $T_v$, the rank-drop row divisibility and the ambient normal correction in local models with $m=3,5,6,7$. In each model the original columns drop rank along $(s,u)$, the determinant is $s^2+u^2$ on $X$, and the recovered normal coefficient at the center is 5. These checks concern the matrix identities. The global cohomology, lifting and geometric arguments require mathematical review.
