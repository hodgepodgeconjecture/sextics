# Two central lines and their Fermat neighbors

**Results for review.** Use the [arithmetic plane](cyclic-two-parameter-simplicity.md) and the [specialization identity](cyclic-surface-test.md#5-degenerating-the-surface). A join means a line of split $I|I^c$ from the [grid calculation](cyclic-surface-grids.md#1-curves-and-normalization). Each prescribed edge below is a meeting at a point with all six coordinates nonzero, between **crossing** splits. Thus all four cells of their intersection are nonempty.

* A four-line path with no meeting of the two outer lines cannot contribute under the 67 first-layer vanishing tests.
* Take two meeting central lines. Include arbitrary neighbors of either, allowing all crossing splits, coincidences, and arbitrary multiplicities. We call this a double star. The previous [seven-label inequality](cyclic-surface-stars.md) fails, even for 16 distinct lines.
* A **thirteen-label inequality** excludes a degeneration consisting of double stars. A different **nine-label inequality** excludes full two-ruling configurations on many quadrics sharing one line. Either exclusion allows diagonal grids on other components.

These are tests on the general cycle of **each** contributing central parameter component. A component with zero contribution to all tested pairings can be added. The two exclusions are separate. Neither permits ignoring cross terms by breaking a sum on one component into several configurations. The arguments allow arbitrary ramification and do not require reduced Hilbert limits. They do not cover general lines in fixed Fermat planes, arbitrary endpoint attachments or unrestricted graphs of switches. See the [single-surface construction](cyclic-surface-single.md) for a larger graph that passes the scalar test.

## 1. The four-line path and the common cover

Use coordinate indices $0,\ldots,5$ in order $u,v,T,x,y,w$. As in the [two-ruling calculation](cyclic-surface-crossings.md), let $c=h+\mathbf 1$, $r_I=\sum_{i\in I}c_i\bmod 6$. The cylinder $L_I(h)$ of a join on a Fermat input of character $c$ vanishes unless $r_I=0$. We call that split active. The [normalized pairing](cyclic-surface-polygons.md#1-scope-and-trace-formula) $d_h$ of an active line on a dominant parameter cover is strictly positive in all three layers. The normalization is common to all lines connected by the prescribed edges. In particular at a crossing with both splits active the two cylinders are opposite, by the quadric relation. We divide by the common positive factor throughout.

Order the lines after a generically finite cover. Each step across an edge is finite in both directions on the torus. Indeed scaling one block of a join gives six possible points for the new split, since the two partial sums determining the sixth power of the ratio are nonzero. If either sum were zero all four cell sums would vanish, impossible at a singleton cell. Thus if one line maps to a lower-dimensional set of join parameters the entire configuration has parameter image of dimension at most one. All its pairings vanish by pullback. Otherwise the line maps are dominant. We can compute on a common smooth projective model of the splitting field of the ratios below. Extra finite covers multiply all pairings by one degree. Resolve the join maps and their finite translates together, or take pairings on a common resolution of their graphs.

For a path $P,I,K,Q$ of four lines, any even first-layer input active on exactly one line is impossible. Of the 49,020 lists of splits (one orientation per unordered central pair), precisely 195 survive this necessary test. All have $P=K,\ Q=I$ as splits. Thus all four lines lie in the two rulings of the same quadric. Every pair from opposite rulings meets on the torus, including the outer pair. This proves the path assertion, even with positive multiplicities.

## 2. Phases on a cut

Write $F_T(z)=\sum_{i\in T}z_i^6$, $\xi^6=-1$, $\zeta=\xi^2$ primitive of order six. Start from the central intersection $z$. For a center oriented by a block $L$ of size two or three use a slot $i\in L$ and a nonempty proper subset $T$ of $L^c$. The two neighboring splits on this cut are represented by
$$
 P=\{i\}\cup T,\qquad Q=(L\setminus\{i\})\cup T.
$$
Choose the initial $P,Q$ lines through the points obtained by scaling $L$ by $\lambda,\xi\lambda$ respectively, with
$$
                      \lambda^6=-F_T(z)/z_i^6 .
$$
Other choices scale $L$ further by $\zeta^j$, so each six-term list of multiplicities enters by its Fourier sum at $r_L$. We use cuts with $T$ a singleton for a triple center except when specifying the central crossing.

If both lines are active, $r_L=2t$ modulo six with $t=c_i$, and
$$
                         L_Q(h)=-\zeta^t L_P(h).                      \tag{1}
$$
For $r_L=0$ this follows from $t=3$ and the two quadric relations. For size two let the other slot be $i'$ and $\rho=z_i/z_{i'}$. The swap followed by scaling $i$ by $\rho^2$ has eigenvalue $-\rho^{2t}$ on the input because $c_i=c_{i'}$. It sends the $P$ line to the $Q$ line with ratio $\rho\lambda$. Scaling further by $\xi/\rho$ on $L$ gives (1). For size three and $T=\{j\}$ take $\lambda=\xi z_j/z_i$. The [paired-star computation](cyclic-surface-stars.md#3-the-two-lines-in-a-pair) gives the swapped line at $z_j/z_i$ with cylinder $-\zeta^{-t} L_P(h)$. Our $Q$ line is its translate by $\zeta$ on $L$, giving (1). Replacing $T$ by its complement exchanges $P,Q$ and advances the second initial ratio by a further factor $\xi$. Applying (1) twice gives exactly the required translation by $\zeta$, since $r_L=2t$.

## 3. The terms with constant ratio

Orient the central blocks so $I\cap K=\{a\}$. Take $|I|\le |K|\le3$ and write
$$
 B=I\setminus\{a\},\qquad C=K\setminus\{a\},\qquad D=(I\cup K)^c,\qquad H=B\cup C.
$$
Here $B$ denotes a cell only. Normalize $z_a=1$, so $F_B=F_C=-1,\ F_D=1$. The two cuts with constant ratio supply the translates of $K,H$ from $I$ and of $I,H$ from $K$. Use initial ratios $1,\xi$ on either side. Use just one list for each of the $I,K$ rulings, including the central lines at index zero. The two $H$ lists must be compared.

Put $x=r_I,\ y=r_K,\ t=c_a$. If $H$ is active, $x+y=2t$ modulo six and the initial cylinders satisfy
$$
                        L_{H,K}=\zeta^{y-t} L_{H,I}.                  \tag{2}
$$
Indeed scaling $K$ by $\xi^{-1}$ instead of $\xi$ gives the same $H$ line as scaling $I$ by $\xi$ and then changing slot $a$ by $\zeta^{-1}$. The $B\cup C$ directions agree projectively and the other block changes only at $a$. Now advance the $K$ scale by $\zeta$.

For one label take the reference cylinder to be $L_I$ if $x=0$, otherwise $-L_K$ if $y=0$, otherwise $-L_{H,I}$ when $H$ is active. When none is active this part is zero. Put $p=t$ if $x\ne0,\ y=0$ and $p=3$ otherwise. The coefficients for index $j$ are as follows, using (1), (2) and the quadric relation.

| List | Required activity | Coefficient |
|---|---|---|
| $I$ translated by $K$ | $x=0$ | $\zeta^{jy}$ |
| $K$ translated by $I$ | $y=0$ | $-\zeta^{jx}$ |
| $H$ from $I$ | $r_H=0$ | $\zeta^{p+jx}$ |
| $H$ from $K$ | $r_H=0$ | $\zeta^{p+y-t+jy}$ |

Include also **all** other active neighbors on any side of frequency zero. They have the opposite cylinder to their own center. Thus use minus their totals from $I$ and plus their totals from $K$. Square the absolute value of the entire linear combination once. This retains the cross terms even at zero frequency.

## 4. Matching the remaining cuts

Only nonzero frequencies remain. We list the cuts on the two sides in groups. A matched pair uses the same initial $\lambda$ on both sides. Reorienting a center by complement is allowed separately for each cut.

* **Two and two.** Take $i=a$ on both sides. Use all subsets $T$ of $D$ of size one or two. The singleton coordinates in $B,C$ can be made equal by a fixed ambient diagonal action.
* **Three and three.** Write $D=\{d\}$ and take $z_d=z_a$. Use $I$ and $K^c$ as centers. Match every $(i,j)\in I\times I^c$ except $(a,d)$ to its image under the swap of $a,d$, with $T=\{j\}$ on the first side.
* **Two and three.** Write $B=\{b\}$. For $j\in D$ match $(a,\{j\})$ from $I,K$. For $j\in C$ match $(b,\{j\})$ from $I,K^c$. There are two unpaired cuts from $I$, with $i=a$ and $T$ a fixed member of $C$ together with a varying member of $D$. There are four unpaired cuts from $K$, with $i\in C$ and $T=\{j\}$ for $j\in D$.

The replay checks that these lists exhaust the neighboring splits once the constant cuts are removed.

**Orthogonality.** Over the rational field of the sixth powers, each nonsingleton cell has independent variables subject only to its specified sum. Adjoin the sixth roots of the individual variables, and of the pair sums used in the nonconstant two-element cuts in the list. The underlying affine linear polynomials in two free coordinates are distinct up to constants. For the triple cell they are its three entries and their pair sums. For two double cells they are the four entries and, when used, the two mixed sums with one fixed entry. Each has a simple zero on its own line. Inertia there scales just its root by $\zeta$, so these scalings are independent.

Under these actions the central point changes by a common ambient diagonal scaling, giving the same character factor for every line on a fixed input. A cut contributes in addition $r_L$ times the character of $\lambda$. This adds $r_L$ on the generator for $T$ and subtracts it on that for $i$, omitting constants. The replay checks distinct nonzero offsets for all group and oriented frequency pairs. Integration is invariant under the finite actions. Thus these terms are orthogonal to Section 3 and to each other except within a group at the **same oriented frequency**. This argument applies also to the middle layer.

**Comparison within a match.** When the oriented frequencies agree, the two $P$ activities agree and so do the two $Q$ activities. For equal center sizes the swaps of the singleton coordinates described above exchange the matched lines and fix $c$, since equality of frequencies implies equality of those two entries. The alternating volume form therefore makes the two initial cylinders opposite on either active split.

For the mixed case write the centers as $\{i,b'\}$ and $\{i\}\cup U$ with $|U|=2$, and take $T=\{j\}$ outside both. Equality says $c_{b'}=\sum_U c_l$ modulo six. For $Q$, choose $\lambda=\xi z_j/z_i$. Each initial $Q$ is the swap of $i,j$ on its own center followed by scaling that center's original block by $\zeta$. The two phase factors agree. With the input swapped both centers are active, so their cylinders are opposite.

For $P=\{i,j\}$ both fixed endpoints are the same $(\xi,1)$. Replace $c_i,c_j$ by the nonzero opposite entries $-c_{b'},c_{b'}$ modulo six. On this new input both centers and both $P$ lines are active. The quadric relations show the two $P$ cylinders are opposite. Returning to the original input multiplies both by the same nonzero constant. Indeed on the fixed component of the $P$ join space the two inputs give nonzero classes in the same one-dimensional Fermat eigenspace on the four-coordinate surface, since the four other entries agree. Pullback preserves their ratio. This proves the comparison without any choice of relative period normalization.

**Rows.** Put $k=\min(r_L,6-r_L)>0$. On each side use the Fourier sums of the $P,Q$ lists at $k$, multiplying the second by $-\zeta$ for $k=2$. At $6-k$ conjugate the whole expression. A solo activity gives the corresponding unit row up to a common phase. When both are active, (1) gives $(1,1)$ for $t$ odd and $(1,-1)$ for $t$ even, necessarily at $k=2$. At equal oriented frequencies subtract the matched rows on the two sets of variables before squaring. Otherwise use separate squares. In a match the slot entries agree when both lines are active. This proves the rule on both real and imaginary parts.

## 5. Middle vanishing and the inequality

The [generic cylinder kills both even sectors](cyclic-surface-test.md#3-a-cyclic-four-form). At specialization the 67 even first-layer restrictions hold componentwise by positivity of the holomorphic two-form norm. In this class we can use **120 more restrictions**. For every middle label the expressions above prove $d_h\ge0$ on each component, being sums of squares with the sign fixed by a single join. The same is true of diagonal grids by their shift formula. Consequently, for each middle label of $W$ the specialization sum is zero with positive central multiplicities and nonnegative summands. Every one of its squares must vanish. The conjugate sector adds no further middle equations. One cannot assume this sign for arbitrary middle images on an arbitrary limiting surface.

The [exact replay](cyclic_surface_double_stars.py) proves
$$
\begin{aligned}
 &d_{010443}+d_{113331}+d_{313113}+d_{340113}+d_{430221}+d_{443001}\\
 &\quad\ge d_{010113}+d_{023223}+d_{113421}+d_{313203}
                 +d_{340443}+d_{410001}+d_{443331}.                  \tag{3}
\end{aligned}
$$
For the central terms an Eisenstein row $u+v\zeta$ contributes $(2u+v)^2+3v^2$ after multiplying all squares by four. Take the rational kernel of the corresponding rows on the $67+120$ labels. Restrict the quadratic difference to this kernel and verify positive semidefiniteness by exact symmetric elimination. Do the same on each group of Section 4 and each $k$, now with two or four real columns, also valid on the imaginary parts. The different blocks can be tested independently even though their Fourier variables need not be independent.

| Matrix | Rank 0 | Rank 1 | Rank 2 | Rank 4 | Total |
|---|---:|---:|---:|---:|---:|
| Central | 164 | 10 | 13 | 8 | 195 |
| Other cuts | 4,624 | 200 | 36 | 0 | 4,860 |

On the 700 diagonal grids passing just the first-layer tests the gaps are $0,4,16,48$ with counts $648,4,44,4$. All labels in (3) are in $V$. Summing with the central multiplicities would give six copies of a common positive scalar at least seven copies, a contradiction.

## 6. Why the seven-label test fails

Take $I=023,\ R=123$, with the singleton coordinates $z_0=z_1$ at the central meeting. Take all twelve lines on the quadric of this crossing, whose sum acts as zero on primitive inputs. For the cut $(3,\{1\})$ from $I$ take the initial $13$ line and its translate by $-1$ on $I$. Take their images under swapping $0,1$ from $R$, of split $03$. All sixteen lines are distinct at general parameters and their union is connected.

Let $p$ indicate that $13$ is active and $r_I$ even. Let $q$ indicate that $03$ is active and $r_R$ even. Each surviving pair contributes twice its initial cylinder. The normalized value is
$$
              4(p-q)^2 \text{ if }r_I=r_R,\qquad 4(p+q) \text{ otherwise}.
$$
Indeed equal frequencies give the swap comparison, and unequal frequencies give different characters. The replay compares this formula against the central and outer rows on the entire Fermat box. The cycle kills $W\oplus\bar W$. The only nonzero entries in the [old inequality](cyclic-surface-stars.md) are $d_{023223}=d_{410001}=4$, giving gap $-8$. The new gap is $4$. This illustrates why keeping the matched terms matters.

## 7. Full quadrics through one central line

Here take a center $I$ and for **every** crossing $K$ allow all twelve lines of its quadric through the center with arbitrary multiplicities. This can extend beyond a double star. For $r_I\ne0$ only the $K$ lines contribute and the [one-center paired rows](cyclic-surface-stars.md#3-the-two-lines-in-a-pair) suffice. For $r_I=0$ all terms are multiples of the initial $I$ cylinder. Use one variable for its multiplicity and five per crossing $K$ with phases $\zeta^{jr_K}$ for $j=1,\ldots,5$. The contribution of each $K$ list with total $v$ is $-v$ on $r_K=0$ and zero elsewhere, so it is already covered by subtracting $v/6$ from each of the six $I$ coefficients for this quadric, accumulating index zero in the initial variable. This accounts for coincidences. The formula again gives nonnegative middle values.

Using the same kernel test on 25 central matrices and the first-layer test on 585 paired matrices gives
$$
 d_{223122}+d_{313113}+d_{430014}+d_{430104}
 \ \ge\
 d_{010410}+d_{223302}+d_{430344}+d_{430434}+d_{443304}.
$$
This holds also on all 700 grids. It excludes this second class by the same scalar argument. We do not combine the two inequalities across arbitrary mixtures of the two classes.

## Replay

After the [star replay](cyclic-surface-stars.md#4-exact-comparison), run from the repository root with assertions enabled.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_double_stars.py
~~~
