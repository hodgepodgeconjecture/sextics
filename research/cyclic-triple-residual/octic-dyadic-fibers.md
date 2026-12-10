# Dyadic obstructions and the complex dimension of the invariant octic locus

For the protected cyclic-triple-residual sextic, the 62 necessary homogeneous quadrics for an invariant degree-eight denominator have the following properties.

* Their projective common zero set over the complex numbers has dimension **at most one** by the subsequent [projection-line calculation](octic-projection-line.md). The construction below gives a linear projection to projective 3-space with finite fibers. Seven specified fibers are empty over the complex numbers. Over each of seven binary center classes, every 2-adic rational center has empty geometric fiber, even after arbitrary coefficient extension.
* They have **no projective point over any number field of degree one, two or three**. This includes the part at $t=0$ as well as the chart $t=1$.
* Both statements concern the relaxed necessary system. They apply to actual certificates because every invariant degree-eight certificate supplies a point of this system. Geometric emptiness of the entire system remains open. A geometric point of the relaxation would still have to pass the full ordinary numerator test.

Here invariant means the denominator has trivial character under the three diagonal weights used in the [octic calculation](first-octic-direction.md). This restriction is stronger than requiring an even denominator. The results leave mixed-character denominators and the other characters of degree eight open.

## The integral model and its special fiber

Use the ordering $(t,v_1,\ldots,v_{35})$ in the [exact equation exporter](octic_equations.py). The [integral-model replay](octic_dyadic_model.py) constructs its 62 integer quadrics directly from the pinned polynomial and the ordinary numerator space. Saturate their **row span in degree two** at 2. This operation preserves the generic equations. When a remaining coefficient block is even, halving each row gives another valid equation. Each odd pivot is a unit over the integers localized at 2. The computation starts modulo $2^{300}$, tracks each loss of precision, and retains ten certified digits at the first stage.

Change coordinates with the following integer matrix. Its first five columns are the sums of unit vectors indexed by
$$
(0,14,31),\ (2,7,14),\ (3,8,15),\ (4,9,16),\ (5,10,17).
$$
Complete these with $2e_i$ in ascending order, omitting the indices $0,2,3,4,5$. Its determinant has absolute value $2^{31}$. Saturate the transformed row span again, retaining eight binary digits. Finally place coordinates $1,2,3,4$ of this basis first; call them $l=(l_0,l_1,l_2,l_3)$, followed by 32 normal coordinates $z$. The new equations have the form
$$
 2G(l)+K(l)z+X(z)=0,
$$
where $G,X$ are vectors of quadrics and $K$ is linear in $l$. The equalities used in the proof require fewer digits than the precision retained. In particular, generic polynomials whose coefficients are represented by these residues exist over $\mathbb Q$ by the integer operations above; the residues themselves are not being substituted as new characteristic-zero equations.

Over $\overline{\mathbb F}_2$ the reduced projective zero set is **exactly** $z=0$, a projective 3-plane. The replay first checks that all center-center coefficients vanish modulo 2. For the reverse inclusion it takes linear combinations of quadrics on each residual linear space. A sum of pure squares forces the corresponding linear form to vanish in characteristic two. A verified product of two linear forms splits the locus into two subspaces. Each branch recomputes the restrictions from the original equations. Every branch lies in the announced plane. These operations cover geometric points over every extension of the residue field.

The projective center of the projection $[l:z]\mapsto[l]$ is $l=0$. Its intersection with the generic zero locus is empty by properness, since its intersection in the special fiber is empty. Each fiber of the resulting morphism is projective and lies in the affine part of a linear space, so is finite. The image is closed. An empty geometric fiber therefore makes the image a proper closed subset of $\mathbb P^3$ and gives the bound two. For the underlying fiber-dimension statement see [Stacks Project, Tag 0D4I](https://stacks.math.columbia.edu/tag/0D4I).

## Seven empty fibers over an algebraically closed field of characteristic zero

A mask $m$ denotes the exact rational center $l_i=\lfloor m/2^i\rfloor\bmod 2$ for $0\le i<4$. Fix this center projectively. Any geometric point gives an algebraic point by base change and the Nullstellensatz. Embed its number field into $\overline{\mathbb Q}_2$. After projective normalization $l$ can be set equal to the indicated integral vector and all 32 normal variables have strictly positive valuation. This follows from the special-plane calculation.

Here is the local test used by the [complex-fiber replay](octic_complex_fibers.py). Write the exact affine equations after translation as
$$
 C+Jv+T(v)=0,\qquad C\in\pi\mathcal O^{62},
$$
where $T$ is homogeneous quadratic, the coefficients are integral, and $v$ reduces to zero. The successive coefficient rings have uniformizers with $\pi^e=2$. Points may lie in **arbitrary further ramified extensions**. Choose a basis $B$ for $\ker\bar J$, lift it integrally, and complete it by the coordinate columns whose images under $\bar J$ are pivots. Write $v=Bf+Pg$. The pivot matrix $JP$ has a unit minor, and $JB$ is divisible by $\pi$. Consequently
$$
 v_\pi(g)\ \ge\ \min\{1,2v_\pi(f)\}.
$$
For vectors use the minimum valuation of their entries. If $g$ had smaller valuation, its linear pivot term would have smaller valuation than the constant, the free linear term and every quadratic term, which contradicts the equations. Here and below $v_\pi(0)=+\infty$.

In the cokernel of $\bar J$ form the homogeneous leading equations
$$
 [\overline{C/\pi}\,h^2+\bar T(Bu)]=0.
$$
If $v_\pi(f)<1/2$, project with integral lifts of the left kernel of $\bar J$, divide by the square of a free component of smallest valuation, and reduce. This gives a nonzero solution with $h=0$. If $v_\pi(f)\ge1/2$, adjoin $\rho$ with $\rho^2=\pi$, put $f=\rho u$ and $g=\pi w$, and divide by $\pi$. Reduction gives the same equations with $h=1$. Thus an empty projective leading system rules out every lift. If its only point is $[1:u_0]$, the digit $u_0$ is forced. The pivot variables $w$ have a unique residue at that digit. Translate by both residues and repeat. In this substitution any discarded digit of order $p$ has new order at least $2p-2$, so two retained digits suffice at all three steps.

The first and second leading systems each consist set-theoretically of one projective point in the $h=1$ chart. The third leading system is empty in every row below. All three zero-set assertions are checked over $\overline{\mathbb F}_2$.

| Center mask | Free directions at the three successive tests |
| ---: | --- |
| 4 | 12, 10, 10 |
| 5 | 13, 11, 11 |
| 9 | 14, 11, 11 |
| 10 | 13, 11, 11 |
| 11 | 12, 10, 10 |
| 12 | 12, 10, 10 |
| 13 | 13, 10, 10 |

The calculation also covers entire residue classes of centers. Normalize the first odd center entry to one. For each of the seven masks there are eight projective lifts modulo 4, obtained by independently adding either 0 or 2 to its other three entries. All 56 pass the same exclusion. Since two binary digits suffice for the three-step valuation test, every center in $\mathbb P^3(\mathbb Q_2)$ reducing to one of the seven masks has empty fiber over $\overline{\mathbb Q}_2$. This is stronger than testing for points whose other 32 coordinates are in $\mathbb Q_2$.

For instance take the projective center line
$$
 [l_0:l_1:l_2:l_3]=[b:0:a:b].
$$
Its three binary projective residues have masks 4, 9 and 13. Thus no $\mathbb Q_2$-rational center on this entire line has a geometric lift. Over characteristic zero the line meets the closed projection image in at most finitely many points, since the line is not contained in the image. The [uniform line calculation](octic-projection-line.md) excludes the remaining algebraic centers on this line.

## Arithmetic obstructions on the entire projective system

The [local-field replay](octic_low_degree_fields.py) keeps all four center coordinates variable. For an unramified dyadic extension, write $z=2v$ and reduce the equations divided by 2. Project out the coefficient vectors of all products $l_i v_j$. On $l$ the surviving equations span $l_0^2,l_1^2,l_1l_2,l_2^2$. Thus the only possible projective residue is $(l,z)=(e_3,0)$. In the original 36 coordinates write a putative lift as $w+2y+4z'$ with $w=e_3$. For the integral quadratic vector $Q$ and its derivative $J$ at $w$, solve $Jy=-Q(w)/2\pmod 2$, obtaining $y=y_0+Uv$ modulo 2. The next condition, modulo the columns of $J$, is
$$
 \frac{Q(w)+2Jy_0}{4} + \frac{JU}{2}v + Q(y_0+Uv)=0\pmod 2.
$$
Its homogenization has no geometric point in the unit chart. This excludes every unramified extension already modulo 8.

For the six ramified quadratic extensions choose a uniformizer satisfying $\pi^2=2u+2b\pi$, with $(u,b)=(1,0),(-1,0),(5,0),(-5,0),(-1,1),(-3,1)$. These give radicands $2,-2,10,-10,-1,-5$ respectively. The other quadratic extension has radicand 5 and is unramified. Equivalently the eight square classes are determined by valuation parity and the odd unit modulo 8. The same quadratic tests below allow arbitrary unramified residue extension of each displayed field.

Substitute $z=\pi v$. Elimination on all mixed columns splits the rows into 35 with division by $\pi$ and 27 with division by $\pi^2$. Write the integral results as $P+\pi T$. The replay checks the corresponding polynomial identities over the quadratic integers before reducing. For a first lift at a residue $w$, the equations are $P(w)=0$ and $T(w)\in\operatorname{im} dP(w)$ over the residue field. Indeed integral representatives of residue coordinates can be taken in the maximal unramified subring; an even value there has valuation at least two in $\pi$. On a linear subspace $w=Bv$, projecting out all independent products $v_i y_j$ in $dP(Bv)y$ gives necessary quadratic equations on $v$. Recomputing these equations on each branch forces $w=e_3$ projectively when $l\ne0$. The next digit equation modulo $\pi^3$ contains the constant $P(w)/2$, since $2/\pi^2$ reduces to one. Its unit chart is geometrically empty for all six models.

For a totally ramified cubic extension of $\mathbb Q_2$ with residue field $\mathbb F_2$, choose $\pi^3=2$. Indeed if $s$ is a uniformizer, $2/s^3$ is a unit and has a cube root by Hensel's lemma, since the residue is one and 3 is a unit. The same substitution gives $P+\pi T+\pi^2 U$. The first-order test leaves the line spanned by $e_3,e_{31}$, with the coefficient of $e_3$ normalized to one. Test its two binary possibilities. In an expansion $w+\pi y+\pi^2 z'+\pi^3 h+\cdots$, the next digit equation gives 96 possible residues for $y$ in total. Of these, two pass the following linear compatibility test with the same shared $z'$ and $h$. Neither passes the final check modulo $\pi^5$. The carries at orders three and four are respectively $P(w)/2$ and $(T(w)+dP(w)y)/2$. The replay forms these as integers before reduction.

For a number field of degree at most three its dyadic local degrees sum to the global degree. The unramified cases, the ramified quadratic cases and the totally ramified cubic case exhaust the possibilities. This proves the arithmetic claim for the invariant octic chart. Local-field background is in [MIT 18.785, Lecture 11](https://math.mit.edu/classes/18.785/2021fa/LectureNotes11.pdf).

## Reproduction and remaining question

From the repository root run

```sh
python research/cyclic-triple-residual/octic_complex_fibers.py
python research/cyclic-triple-residual/octic_low_degree_fields.py
```

Each entry point reconstructs the 62 equations from the hash-bound instance. The first computation treats geometric points in characteristic zero. The number-field tests do not exclude geometric points of higher degree. The remaining question on this track is whether the finite projection has any image at all, and in particular whether a fiber supplies a point with $t\ne0$ passing the full ordinary equations. No certificate or Lean theorem for the protected target is obtained here.

Prepared with OpenAI Codex assistance for the research branch.
