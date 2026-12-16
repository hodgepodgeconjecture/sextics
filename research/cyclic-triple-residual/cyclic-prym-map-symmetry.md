# Symmetry of a central image that can move

Use the Fermat member $X_0$, the original pencil $F_0-tS$ and the [formal map test](cyclic-prym-formal-image.md). Suppose a morphism $f\colon Y\to X_0$ of generic rank three from a smooth connected projective threefold has a compatible lift to all orders in this pencil, allowing the smooth proper source to vary. Put $P=f^*$ on $H^4$. Write $V$ for the central fiber of the protected pair and assume $P(V)\ne0$. Thus even detection in the conjugate sector suffices for the hypotheses here. If the detected class is a double-pole class with that numerator weight, the [formal transfer](cyclic-prym-formal-image.md) also works in the conjugate sector by conjugating the irreducible local systems in the final step.

**Necessary conditions for review.**

1. Every class with nonzero projection to $V$ has nonzero pullback. In particular this applies to linear combinations involving other sectors.
2. Every permutation part of a Fermat automorphism preserving the **image** must preserve or interchange the triples $(u,v,T)$ and $(x,y,w)$. No symmetry of the lift is assumed.
3. For a ruling by rational curves, any Fermat automorphism preserving the individual general curves must lie in the group of order six of weights $(2,0,0,3,3,1)$.
4. For the [tilted intersections of four quadrics](cyclic-prym-three-reflections.md), all 180 coordinate assignments fail, even with arbitrary boundary behavior. This rules out formal lifting with protected detection even if the ruling disappears in the putative lift.

The last two conclusions concern a ruling on a smooth model of the image, or more generally a generically finite cover of it with such a family. The curves are understood as geometric generic curves of an algebraic family over a surface. The four-quadric statement assumes smooth integral generic complete intersections. These conditions do not preclude the [actual first-order motion and nonzero cylinder forms](cyclic-prym-three-reflections.md) at Fermat. Prepared with OpenAI Codex assistance.

## No cancellation by a different sector

In flat coordinates the entire kernel of $P$ respects the Hodge decomposition on a disk. Indeed the [argument by lengths and filtered minors](cyclic-prym-formal-image.md#rank-forced-on-a-projective-central-source) works on all of $H^4$. Take the orthogonal complement $U$ of this kernel using the polarization. This too is a flat rational Hodge subspace. The rational sector projectors for the group of 18 are self-adjoint for this polarization. Their images are the sums for a character and its inverse, counting coincident characters once.

The projection of $U$ to $V$ is nonzero by the hypothesis, hence onto. Indeed the two complex character sectors of $V$ are [locally Hodge irreducible](cyclic-prym-line.md#reading-a-flat-projector-from-taylor-coefficients), conjugate and nonisomorphic by the different $(3,1)$ dimensions 41 and 26. A nonzero flat rational Hodge subspace in their sum projects onto both and cannot be the graph of an isomorphism.

By the [sector counts](cyclic-prym-single.md#removing-the-other-characters), all other rational sectors except the one containing the volume have $(3,1)$ dimension strictly less than 67. The volume sector has 67, but the projection of $U$ there misses at least one dimension. The volume itself is in the flat kernel by dimension on every infinitesimal lift. Thus its derivative at zero, with nonzero $(3,1)$ part $\gamma_S$, is in the kernel too. Equivalently use the first-order normal sequence. Orthogonality now gives the strict bound for this last projection.

Intersect $U$ with the kernel of each other rational projection in succession. At each step the loss of dimension in type $(3,1)$ is less than 67. Thus the projection to $V$ stays nonzero and must again be onto. In the end $U$ contains $V$. This proves
$$
                             \pi_V\ker P=0.                           \tag{1}
$$
Here the orthogonal decomposition on rational Hodge subspaces follows from positivity of the polarized Hodge metric.

For purposes of computing the kernel one may resolve the image and use its map to $X_0$. Indeed resolve the common graph and use injectivity by generically finite trace on both smooth targets of dimension three. This also works for any generically finite cover of the image. In particular the kernel is stable under every Fermat automorphism preserving that image.

## What the uncorrected pencil kills

Let $m$ index factorial-normalized Fermat residues, $0\le m_i\le4$, with numerator weight
$$
              w(m)=(m_T\bmod3,\ m_u+2m_w\bmod3,\
                              m_x+m_y+m_w\bmod2).
$$
In degree six write $\mathcal W$ for the labels of weights $(0,0,0),(1,0,0)$, and $\mathcal V$ for $(0,0,1),(1,0,1)$. Both sets have size 67.

Every one of the 67 classes of $\mathcal W$ lies in the kernel. For the [sufficient first-order test](cyclic-prym-maps.md) related conclusions used a corrected arc. Here only the actual pencil and existence of lifts are used. In flat coordinates every coefficient of the volume on the actual pencil is killed by $P$. This follows from the constant-sheaf comparison on every infinitesimal neighborhood since top four-forms pull back to zero. Each central Hodge component is killed separately.

For a check, write $s_1,\ldots,s_6$ for the exponent vectors of the terms of $S$. In order $j$ enumerate nonnegative $c_i$ with $\sum c_i=j$. Set $a=\sum c_i s_i$, $b_i=a_i\bmod6$ and discard the term if any $b_i=5$. Add to the coordinate of $b$ the number
$$
       \frac1{\prod_i c_i!}\prod_{i=1}^6
                     \prod_{k=0}^{\lfloor a_i/6\rfloor-1}
                           \frac{b_i+1+6k}{6}.                       \tag{2}
$$
This is the expansion of $S^j/F_0^{j+1}$ by Fermat reduction. A term with exponent at least six loses six in that coordinate and supplies $(a_i-5)/6$ after factorial normalization. A remaining exponent five gives zero. The box classes are pure of the indicated type by independent diagonal rotations at Fermat.

The first matrix below uses degree-six coordinates of weight zero. The second uses degree 18 of the same weight. Its complex conjugate coordinates in degree six are indexed by $4-b_i$ coordinatewise and have weight $(1,0,0)$. The determinants use lexicographic columns.

| Degrees | Orders | Size | Modulo 101 | Modulo 109 |
|---|---|---:|---:|---:|
| 6 | 1 through 41 | 41 | 29 | 66 |
| 18 | 3 through 28 | 26 | 43 | 106 |

All divisions are by units at both primes. This proves the assertion since $P$ commutes with complex conjugation.

Every projective automorphism of the Fermat sextic is monomial with sixth-root factors up to common scaling. Indeed weak Lefschetz gives preservation of the hyperplane class, and the Hessian determinant of the equation cuts the coordinate arrangement. Each permutation carrying any member of $\mathcal W$ to $\mathcal V$ is forbidden by (1), regardless of the scalar factors. Of the 720 permutations, the [enumeration](cyclic_prym_map_symmetry.py) leaves exactly the $2(3!)^2=72$ preserving the unordered partition into triples.

For the particular exchange of $v,x$ there is a shorter test. The term $u^2xyw^2$ of $S$ goes to $u^2vyw^2$, a protected monomial. All six terms are distinct in the Fermat box, so the image of $\gamma_S$ under this exchange violates (1).

## A fiberwise representation test

Let a smooth projective model of an incidence family of curves map generically finitely to the image. If a finite group of ambient symmetries preserves the individual integral curves, use the family of the curves themselves after changing the parameter surface generically finitely if needed. Its incidence has the group acting trivially on the base. One may use an equivariant resolution, or the action on regular forms by birational pullback. Over a smooth open, holomorphic two-forms have only the following two pieces in the cotangent filtration.

* The horizontal piece has trivial group action by connectedness of the fibers.
* The mixed piece is contained generically in base one-forms tensored with the holomorphic differentials of the normalized generic curve.

Here the statements give bounds on representations. One first restricts a global form to the open and projects to the mixed quotient. Its kernel consists of horizontal forms, and a regular form zero on that open is zero. In particular, an absent representation in these pieces is absent in $H^{2,0}$ and hence also in $H^{3,1}$ of the smooth projective model by hard Lefschetz with an invariant polarization. For a proposed formal lift this is impossible whenever a vector transforming in the absent representation has nonzero projection to $V^{3,1}$, by (1).

For rational fibers only the trivial representation remains. Thus a symmetry preserving each general curve would act trivially on all protected labels. More explicitly, the difference between each label and its transform is in the kernel, so its projection is zero. The transformed label is a scalar times a single box label, hence must be the original label with coefficient one. The labels distinguish every pair of coordinates. For diagonal sixth-root weights $g$, the equations $(m+\mathbf1)\cdot g=0\bmod6$ for $m\in\mathcal V$ give exactly the six powers of $(2,0,0,3,3,1)$ modulo the common scalar, as checked in the replay.

## All assignments in the tilted family

Write $(a,b,c,e,d,f')$ for a permutation of the six coordinate functions, with $\{a,b\}$ unordered and $\{d,f'\}$ unordered. Consider smooth integral generic curves
$$
        c^2=A_2,\qquad e^2=B_2,\qquad a^2+b^2=C_2,\qquad ab=cL ,
$$
where the three quadratics and the linear form are binary in $d,f'$. Require the curves to lie in the Fermat sextic. The [specific construction](cyclic-prym-three-reflections.md) takes $(a,b,c,e)=(v,x,u,T)$. Among the 180 assignments, 108 put $a,b$ in different triples. Exchanging $a,b$ preserves each such curve and violates the permutation test.

In the other 72 assignments take the sign group
$$
       a\mapsto\epsilon_a a,\quad b\mapsto\epsilon_b b,\quad
       c\mapsto\epsilon_a\epsilon_b c,\quad e\mapsto\epsilon_e e
$$
and the exchange of $a,b$. There is no representation in the two pieces above with positive exchange sign and one-dimensional sign character having equal exponents on $\epsilon_a,\epsilon_b$ but a different exponent on $\epsilon_e$. In fact this character is nontrivial. By adjunction the holomorphic differentials are represented by quadratics times the residue character. The latter has sign factor $\epsilon_a\epsilon_b\epsilon_e$ and negative exchange sign, by the ambient determinant divided by the characters of the four equations. Among quadratics with equal exponents on the first two signs the only exchange-odd direction is $a^2-b^2$, on which all three sign exponents agree. Passage to a quotient cannot add representations.

For each assignment the replay finds $m\in\mathcal V$ satisfying
$$
        m_a\ne m_b,\qquad m_a\equiv m_b\bmod2,\qquad
                           m_a+m_c+m_e\equiv0\bmod2.
$$
Subtract from the numerator its exchange. Taking account of the volume determinant gives a class of positive exchange sign, with sign exponents $m_a+m_c,m_b+m_c,m_e+1$ modulo two. These have exactly the absent pattern. The projection is nonzero since the original protected coefficient survives. One does **not** need the exchanged label itself to be protected.

## A test when the exchange is inside one triple

Consider the three commuting reflections changing the signs of $T,x+y,x-y$ independently. In these coordinates the Fermat equation is invariant. The following larger family need not have the extra signs in the tilted construction. Take a smooth conic $D$ in $[u:v:w]$, and three quadratic sections $b,c,d$ on it, with
$$
             u^6+v^6+w^6+b^3+c^3-3cd^2=0 \quad\text{on }D .
$$
Above $D$ take
$$
             T^2=b,\qquad x^2+y^2=c,\qquad xy=d .
$$
Suppose a surface parametrizes smooth integral complete intersections of this kind and the image in $X_0$ has dimension three. The quotient of the generic curve by the three reflections is $D$. Indeed the three squares are $b,c+2d,c-2d$ and the whole cover has degree eight. The invariant holomorphic differentials vanish since the quotient has genus zero.

It follows that on a smooth projective model of the family **all invariant holomorphic two-forms come from the parameter surface**. The mixed piece vanishes. The horizontal form from the smooth open extends on a resolution of the parameter surface by taking a generically finite multisection and using proper trace divided by its degree. Thus for an invariant class of type $(3,1)$ nonvanishing of the pullback is equivalent to nonvanishing of its cylinder on the parameter surface. Indeed by duality a nonzero invariant pullback pairs with the conjugate of some holomorphic two-form, which can be averaged. The pairing with a base form is precisely integration along the curves followed by pairing on the base.

The invariant residues with the following numerators give a necessary test. Divide out the displayed common factor **in the numerators** and use the indicated cubic sections on the conic.
$$
\begin{array}{c|l}
\text{common factor }T(x^2-y^2)&\text{remaining restrictions}\\ \hline
\mathcal W & vb,\quad v^3,\quad u^3,\quad vc,\quad vd\\
\mathcal V & uvw,\quad w^3
\end{array}
$$
For instance the first row comes from $vT^2,v^3,u^3,v(x^2+y^2),vxy$. Direct expansion gives labels in $\mathcal W$ or $\mathcal V$ as indicated. The common factor transforms by the determinant of the reflections, as required for invariant classes.

The cylinder evaluated at a parameter depends only on the restriction of the numerator to its curve, by the [normal trace calculation](cyclic-prym-obstruction.md). The cylinder forms of all five in the first row must vanish identically. Those of the second row must be linearly independent over $\mathbb C$ by (1). In particular **$b=\lambda uw$ is impossible**, even with $\lambda$ varying. Indeed $vb=\lambda uvw$ makes the two corresponding cylinder values proportional at every parameter. The function $\lambda$ is generically nonzero by integrality of the complete intersection. This forces vanishing for the first member of the second row, contradicting (1). The same reasoning rules out any family in which a fixed nonzero complex combination of the second row lies generically in the moving span of the first.

For **individual curve lifts** the two-sign components of $S$ impose the extra necessary condition
$$
                  uw b\in\langle J_D,b^2,c^2-d^2,cd\rangle
                                         \quad\text{on }D.            \tag{3}
$$
Here $J_D$ is the quotient by the conic equation after choosing ambient quadratic lifts of $b,c,d$ in the sextic equation above. Indeed use the four defining quadrics, beginning with the conic. The four coefficients in the first normal equation are $J_D,3b^2,3(c^2-d^2),-6cd$, respectively. The only two-sign terms in $S$ come from $uywT^3$, giving coefficients $\pm uwb/2$ on $T(x\pm y)$. In degree two each of these two-sign spaces has dimension one. Factoring the corresponding monomial identifies its degree-six space with quartics on $D$ by freeness in the three square roots. The span in (3) is independent of the chosen lifts since these can change $J_D$ on $D$ only by the other three columns. This is a search test for a first-order family. A deformation of the whole threefold map need not preserve its individual curves.

## Replay

Use Python 3.10 or later, NumPy, SymPy, PyYAML and python-flint.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_map_symmetry.py
~~~

The script sums (2) over $\binom{47}6$ tuples and compares orders through four with direct polynomial multiplication. It tests the permutations, diagonal weights and tilted assignments by enumeration. The two nonzero determinants in each characteristic and the enumerations are finite checks. The geometric statements require review. No protected certificate is claimed.
