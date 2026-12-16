# Four-line grids and a three-label obstruction

**Result for review.** Return to the [arithmetic plane](cyclic-two-parameter-simplicity.md). For each of the **41** first-layer labels there is an actual two-dimensional family of connected four-line curves on the Fermat member with nonzero trace on that label and zero trace on all 67 even labels. This includes $u^3x^3$. Yet no successful family over the plane can specialize entirely to such grids. Three labels give a strict contradiction to the common scalar in the [specialization formula](cyclic-surface-test.md#5-degenerating-the-surface). The obstruction allows arbitrary endpoint maps within each grid and arbitrary base ramification.

## 1. Curves and normalization

Use $Z=(u,v,T,x,y,w)$ indexed from zero, and write $m$ as a six-digit word. Use $\mathcal P$ and $\mathcal E$ from the [conic test](cyclic-surface-conics.md#1-setup). Split the coordinates as $I|J$ of sizes $2+4$ or $3+3$, with the first index in $I$ for a tie. Put $F_K=\sum_{i\in K} Z_i^6$ and $E_K=(F_K=0)$ in its coordinate space. A grid takes distinct $a,a'$ in $E_I$ and distinct $b,b'$ in $E_J$ and joins all four pairs. Its span is a $\mathbb P^3$ and in the coordinates of the four endpoints the equations there are $z_0z_1=z_2z_3=0$. This is a reduced nodal complete intersection of degree four and arithmetic genus one. The endpoints may vary over a surface. After a generically finite cover and resolution we may work with ordered maps into the factors. Pulling back to a cover multiplies all squared norms by the same positive degree.

For a surface cylinder $L$ on $X_0$ put
$$
 d_m(L)=\frac{\int L\omega_m\cup\overline{L\omega_m}}
                   {-\int_{X_0}\omega_m\cup\overline{\omega_m}}\ge0,
 \qquad \omega_m=\operatorname{Res}(Z^m\Omega/F_0^2).
$$
The sign is Hodge–Riemann for primitive $(3,1)$. For the individual join parametrized by $M=E_I\times E_J$, the trace is zero unless
$$
                         \sum_{i\in I}(m_i+1)=6.
$$
Call this condition active. For active labels $d_m=6$ on the whole $M$, or $1$ on a single component for $2+4$. **The uniform normalization matters** when comparing different labels.

Here is a proof. Blow up $X_0$ along the disjoint smooth centers $E_I,E_J$, with projection $\pi$. The strict transform $Y$ of the join divisor $F_I=0$ is the projective line bundle over $M$ of sums of the two tautological lines. Indeed the blowups record the missing projective direction at either end, and the equations on the two directions are just $F_I=F_J=0$. Write $p:Y\to M$ and $j:Y\hookrightarrow\widetilde X_0$. The normal bundle has degree $6-6-6=-6$ on a fiber. The divisor has degree six and multiplicity six at each center, using $F_I=-F_J$ on $X_0$. Each exceptional divisor meets a fiber once.

The join cylinder is $L=p_*j^*\pi^*$ with adjoint $L^\dagger=\pi_*j_*p^*$. Work in the full diagonal character $c=m+\mathbf 1$ modulo six, with no zero entry. There is no added blowup cohomology here. Indeed the other block acts trivially on each center and preserves the exceptional hyperplane class. Hence $\pi^*\pi_*$ is the identity in this character. Self-intersection gives
$$
             LL^\dagger=p_*\big(c_1(N_{Y/\widetilde X_0})\cup p^*(-)\big)=-6.
$$
The active trace is nonzero by the [join calculation](cyclic-surface-conics.md#3-lines-and-singular-conics), and $H^4(X_0)_c$ is one-dimensional by the Fermat box. Thus $L^\dagger L=-6$ there. In size two the six choices of endpoint are transitive under diagonal automorphisms, giving six equal contributions. This also proves the same normalization in other primitive bidegrees whenever the corresponding character occurs in $H^2(M)$, by applying $LL^\dagger$ to a nonzero vector there.

For an active label the join form on $M$ is a nonzero constant times the exterior product of the canonical monomial forms in the two blocks, with exponents $m_I,m_J$. This follows by adjunction and the character $c$ on each factor. In size two use the character function on the six points. A grid trace is the sum over its four lines, so in size three on both sides it factors as
$$
                 (a^*\alpha_i+a'^*\alpha_i)\wedge
                 (b^*\beta_j+b'^*\beta_j),\quad i=m_I,\quad j=m_J,
$$
up to that same constant. In size two the first parenthesis is a scalar. All these computations apply on a dense open and extend as identities of holomorphic forms.

## 2. Exact search at Fermat

Let $\zeta$ be a primitive sixth root. Take $a'=\zeta^e a$, $b'=\zeta^f b$ coordinatewise, with the last shift in each block zero and each vector nonzero. Vary $a,b$ over a component of $M$. This gives a genuine parameter surface, since the unordered endpoints can be recovered from the grid. On any of its four lines the normal evaluation has generic rank two and each degree-six monomial restricts nontrivially as in the join calculation. The squared multiplier on an active label is
$$
       N\big((m_I+\mathbf 1)\cdot e\big)\,N\big((m_J+\mathbf 1)\cdot f\big),
       \qquad (N(0),\ldots,N(5))=(4,3,1,0,1,3).
$$
Here $N(k)=|1+\zeta^k|^2$. The added ones include the volume character. Inverting either shift gives the same multiplier and just exchanges the endpoints after reparametrization, allowing a change of the initial point in size two. Count one of each inverse pair. Retain shifts killing all $\mathcal E$ with at least one nonzero $\mathcal P$ label.

| Size | Tested | Retained | Distinct original labels hit | Distinct conjugate labels hit |
|---|---:|---:|---:|---:|
| $2+4$ | 4,995 | 84 | 27 | 19 |
| $3+3$ | 3,610 | 394 | 32 | 18 |
| Union | 8,605 | 478 | 41 | 26 |

The [replay](cyclic_surface_grids.py) prints witness shifts and counts for each original label. For $300300$ one can use $012|345$ with $e=f=010$, of squared multiplier nine. Even joint injectivity on the **collection** is possible by including all ambient diagonal translates. The intersection of the kernels is then invariant under the full diagonal group and contains no character line. This observation alone says nothing about lifting the collection.

## 3. A necessary inequality for arbitrary grids

Use three labels, all among the original 41,
$$
                   r=010113,\qquad s=010023,\qquad t=010140.
$$
For any single grid family killing $\mathcal E$ we have
$$
                         3(d_r-d_s)\ \ge\ d_t .                    \tag{1}
$$
First, for diagonal shifts the triples of squared multipliers, setting inactive entries to zero, are exactly
$$
  (0,0,0),\ (4,0,0),\ (4,0,4),\ (4,0,12),\ (4,4,0),\ (16,0,0),\ (16,16,0).
$$
The finite test checks this by integer arithmetic. The normalization from Section 1 is common to all three. Any generically finite change of parameters preserves the inequality.

Now allow **arbitrary** endpoint maps. The only relevant splits are listed below. In each case the other entries are zero by inactivity. A pair such as $31:1010$ denotes an even row written in block order.

| $I$ | Active among $r,s,t$ | Reason for (1) |
|---|---|---|
| 04 | $t$ | $31:1010$ forces $d_t=0$ |
| 24 | $t$ | $13:0110$ forces $d_t=0$ |
| 35 | $r$ | Positivity |
| 45 | $r,t$ | Same second block |
| 15 | $r,s$ | If $d_s>0$ both maps on the second block are related by diagonal shifts |
| 014 | $s$ | $d_s>0$ forces diagonal shifts on both blocks |
| 025 | $r,s$ | $d_s>0$ forces diagonal shifts on both blocks |
| 035 | $s$ | $d_s>0$ is impossible |

### Two plus four

The first endpoints differ by a shift $(k,0)$. For 04 and 24 the indicated row shares its second block with $t$ and its first multiplier never vanishes, so the second sum of forms vanishes. For 45 the same second sum occurs for $r,t$ and the squared factors satisfy $N(5k)\le3N(2k)$. The constants have equal absolute value after normalizing the input norms, by Section 1 applied with the same second-block form. This proves the claim even for unrelated second endpoint maps.

For 15, $s$ has blocks $13:0002$. The even row $40:0002$ kills its trace unless $k=3$. At $k=3$ the four even rows
$$
          13:0101,\quad 13:0110,\quad 31:1001,\quad 31:1010
$$
force opposite pullbacks along $b,b'$ of the four canonical forms with monomials $Ty,Tx,uy,ux$ on the Fermat surface in $(u,T,x,y)$. If $d_s>0$ at least one map is dominant and then so is the other, since pullback of each of these nonzero two-forms must be nonzero. Ratios show that $[u:T]$ and $[x:y]$ agree for the two maps. The sextic equation then makes the relative scaling of the two pairs a sixth root of unity, constant on the irreducible parameter component. This reduces to Section 2.

### Three plus three

Suppose $d_s>0$. For each block the following table gives indices of one-forms whose sums must wedge to zero with the nonzero sum on the opposite block, by even rows sharing that opposite block with $s$.

| $I$ | First block | Second block |
|---|---|---|
| 014 | 003, 021 | 120, 300 |
| 025 | 030, 300 | 003, 012 |
| 035 | unused | 003, 111, 201 |

Whenever a block has two such distinct indices its two endpoint maps must be dependent. Indeed if their product dominates the product of curves, the wedge of those two sums is nonzero. On the product it is, up to sign, the alternating tensor of two independent canonical monomials. On the parameter surface the wedge must vanish, since both sums are proportional at the generic point to the indicated opposite one-form. For dependent maps all pullbacks from the block lie in one cotangent direction. This direction is transverse to the opposite sum by $d_s>0$, so every listed sum is actually zero. Both endpoint maps in that block must be nonconstant.

Ratios of the two forms with opposite pullbacks thus agree at the two endpoints. In every listed block we may take two indices differing by a transfer of one, two or three units between two slots (use 003 and 201 for the last row). The corresponding coordinate ratio is preserved up to a sixth root of unity, and the Fermat equation determines the remaining coordinate up to another sixth root. This gives diagonal shifts. In 014 and 025 both blocks are therefore diagonal, with the two initial endpoints dominating the product by nonvanishing. In 035 no diagonal shift kills all three second-block indices, since 111 has only even character entries. This proves (1).

### Consequence over the plane

Sum (1) with the positive central multiplicities in the specialization formula. If a moving family has any nonzero protected trace, the three totals must be **the same strictly positive number**, by the scalar adjoint on $V$. This contradicts (1). Thus some limiting surface must contribute outside the grid class. The same conclusion holds allowing additional components with zero trace on the three labels. The scope here is one grid as the general cycle on each contributing parameter component. Sums of distinct grids on a common surface can have cross terms. Other arrangements of four lines and other elliptic quartics are not classified.

## 4. Independent ordinary deformation check

For a diagonal grid, even an ordinary tangent lift in the plane's $B$ direction fails at general parameters. The grid is cut out by two linear equations for its span, taken separately by block, and the two quadratic equations above. In $F_0=F_I+F_J$ the multipliers of each block's equations can be taken in that block alone. They have degrees five and four. Thus on a join line $(\lambda a,\mu b)$ the image of the embedded normal map is contained in $(\lambda^4,\mu^4)$, even when the nodes smooth. For every split except $012|345$ the restriction of $B$ has a nonzero $\lambda^3\mu^3$ coefficient. There is a monomial with unique second-block exponent there, and degree three imposes no relation on the second factor.

For $012|345$, let $a'=\zeta^e a$. On the span of $a,a'$ divide the first-block Fermat polynomial by $z_0z_1$. The values of this quartic at the two endpoints are $6\sum_i\zeta^{e_i}a_i^6$ and $6\sum_i\zeta^{-e_i}a_i^6$. Only this multiplier contributes to the $\lambda^4\mu^2$ row. At a fixed $b$ the varying quadratic's $\mu^2$ coefficient must be the same on both lines. The two terms of $B$ in this bidegree have distinct second-block monomials and first-block exponents $h=130,013$. Thus for each $h$ the three numbers
$$
                    \zeta^{h\cdot e+e_i}-\zeta^{-e_i}
$$
must agree, since the only linear relation on the $a_i^6$ is their sum. No nontrivial shift meets both tests. The replay checks this in $\mathbb Z[\zeta]$. This tangent test alone does not handle ramification. Section 3 does.

## Replay

Run the [conic note's replays](cyclic-surface-conics.md#replay) first, then run `python research/cyclic-triple-residual/cyclic_surface_grids.py` with assertions enabled. These are finite checks supporting written arguments, with no claimed Lean proof or certificate for the fixed record.
