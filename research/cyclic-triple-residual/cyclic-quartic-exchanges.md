# Full-rank double covers with a reflection preserving the marked cubic

The [positive double-cover construction](cyclic-quartic-double.md) suggests looking for two motions on other reflection quotients. The obstruction below treats three possible exchanges at once. Its argument with the odd tangent space works even if the reflection quotient has a singular parameter space.

**Result.** In the [marked pair chart](cyclic-quartic-double-unitary.md#two-deformation-problems), let the reduction at five have a smooth double cover $z_0^2=Z_0$ of the parameter line and initial weight-one bundle $3K$, where $K$ is the pullback of $\mathcal O(1)$. Assume the following.

* $Z_0$ and the nonzero binary quartic $B$ are over $\mathbb F_5$. In particular $B$ is the same on both sheets.
* The four weight-one rows $X=P+c_0z_0$ have $c_0\ne0$, coefficients in $\mathbb F_{25}$ and rank four as sections.
* The linear reflection on $X$ induced by the deck involution preserves $\ell=T^3+vxy$ as a polynomial.

There is **no lift to the fixed member** through any such datum in this chart, even over ramified bases with varying line bundle and source. This allows all three exchanges of $v,x,y$. The last assumption is stronger than just imposing the marks. Outside this locus, and for different fields of definition, the result leaves the question open.

In fact keep the marking and replace the three terms
$$
 \frac57(Rvy^3+RT^3y+R^2xy),\qquad R=stB,
$$
by the same terms with additional integral multipliers $c,p,q$, respectively. For the $x,y$ or $v,x$ exchange a lift requires $\bar c=0$. For the $v,y$ exchange it requires $\bar p=0$. All three multipliers are one on the protected member. These necessary conditions by themselves give no lift when a coefficient vanishes.

## 1. Coordinates for the involution

Write $D=(st)^2(s^2+t^2)$ and $d=s^2-t^2$. In the reduced equation $\sum X_i^6=DB^3$ the odd part vanishes. As in the [coefficient calculation](cyclic-quartic-odd.md#two-coefficient-filters), the space of fifth powers of cubics has zero intersection with $Z_0^2$ times the cubics. Thus the span of the coefficient vectors of $P$ is orthogonal to $c_0$ in both orders for the Frobenius pairing. Its dimension is three and $c_0$ is nonisotropic, since their joint span has dimension four. Consequently the deck involution acts by a linear reflection preserving $\sum X_i^6$. This part works for arbitrary algebraic coefficients.

The singular locus of $\ell=0$ consists of the three coordinate vertices for $v,x,y$. A linear map preserving the cubic permutes them, hence acts on $T$ by a scalar. For an involution that scalar is one, by the $T^3$ coefficient after excluding the additions of multiples of $T$ to the other three rows. Those additions vanish by comparing the three coefficients involving $T$ and two distinct other variables. The scalars on $v,x,y$ have product one. A reflection has determinant $-1$, so the permutation is a transposition. Its two multipliers are inverse sixth roots of unity by preservation of the Fermat equation, and the remaining row is fixed.

For each ordered choice $(i,j)=(x,y),(v,x),(v,y)$, let $w$ denote the remaining variable. Take
$$
 i=\xi(b+z)/2,\qquad j=\eta(b-z)/2,\qquad w=\nu V,
 \qquad \xi,\eta,\nu\in\mu_6,\quad \xi\eta\nu=1.
$$
Indeed $\xi/\eta$ is the exchange multiplier. The sum $b$ is even and the difference $z$ is odd after rescaling. Normalize the first nonzero coefficient of $B$ to one by the common weight-one scale, using a square root in $\mathbb F_{25}$. We can also take $Z=z^2$ over $\mathbb F_5$. The scalar $z/z_0$ is in $\mathbb F_{25}^\times$, whose squares form $\mathbb F_5^\times\mu_3$. Multiplying $\xi,\eta$ by the same sixth root and adjusting $\nu$ removes the $\mu_3$ factor in $Z$.

Thus on the quotient we have binary forms $(V,T,b,Z,B,H)$ of degrees $(3,3,3,6,4,7)$ with
$$
 T^3+V(b^2-Z)/4=dH,\qquad V^6+T^6+3b^6+3Z^3=DB^3.                 \tag{1}
$$
The mark equation makes $H$ even. The cubic rows $V,T,b$ are independent.

## 2. Enumeration of the reduced presentations

On $s=1$ let $G_{ij}$ be coefficient $5i+j$ in $DB^3-3Z^3$, with $0\le i,j\le3$. The coefficients at $4,9,14$ must vanish. The matrix $G$ is over $\mathbb F_5$ and equals $C^{[5]t}\operatorname{diag}(1,1,3)C$, where $C$ consists of the three cubic rows. Thus $G$ is symmetric and of rank three. The [replay](cyclic_quartic_exchanges.py) matches the missing coefficients and the six antisymmetric differences, checking all $781$ normalized quartics and $5^7-1$ nonzero sextics.

| Condition | Pairs $(Z,B)$ |
|---|---:|
| Missing coefficients and symmetry | 206 |
| Squarefree binary sextic | 90 |
| Rank three | 30 |

For each such $G$, factor $G=K_0^{[5]t}K_0$ with $K_0$ of size three by four. Split off rank-one forms by ordinary symmetric elimination, using surjectivity of the sixth power onto $\mathbb F_5^\times$ to absorb their coefficients. The rows of $K_0$ and $C$ span the same space, namely the row space of $G$. Hence $C=U K_0$ and $U$ has orthogonal rows of norms $1,1,1/3$. There are 525 possibilities up to phase for the first row and 20 for the second after orthogonality, with the third direction then determined.

For each triple keep the phase of $T$ fixed, take the three phases of $b$ modulo sign and all six for $V$. A sign on $b$ is absorbed by changing $z$ to $-z$ and negating $\xi,\eta$. A phase on $T$ has cube $\pm1$. Its sign is absorbed by changing the same sign on $V$ in (1). In the error tests below simultaneous negation of $T^3,V$ preserves the lists of projective coefficients, as is seen directly in (2). The linearization also transforms by these constant scalings. Requiring the first equation at $t=1,-1$ gives **22,148 normalized presentations**. These are counts in this normalization, without quotienting by other isomorphisms.

## 3. Why the first divided condition holds at singular points too

Use the involution on the presentation that combines the deck map and the exchange. Lift the phases as sixth roots of unity with product one. The characteristic-five equations are invariant, as are the lifted marking and the pure Fermat part. The presentation space before imposing equations is smooth, by the [section and Picard calculation](cyclic-quartic-radical.md#all-the-unmarked-motions-in-the-symmetric-case). Work locally with the two even scales removed. The involution lifts to this ambient space through the required precision and has order invertible there. For example use the cover coordinate $z_0$, the pullback action on the Picard variety, and the induced action on sections after rigidifying the line bundle locally. Equivalently use the two charts on the parameter line for the infinitesimal line-bundle changes. One can choose even and odd local coordinates by averaging lifts of tangent coordinates.

The odd differential of (1) is the quotient section differential twisted by $-3$, including two Euler columns. In detail the odd changes of $V,T,b$ are constants times $z$. The change of the difference row is a binary cubic, so the change of its square is $z$ times an arbitrary cubic. The changes of $B,H$ are $z$ times forms of degrees one and four. There is no odd change of the branch equation, and the two Picard directions come from $z/t,z/t^2$ on $s=1$. Multiply by the weighted Euler vector and keep the nonnegative Laurent part before applying the differential, as in the [previous twist calculation](cyclic-quartic-double-unitary.md#the-divided-obstruction-including-ramification). The scale directions are even.

Omitting the first equation and $H$ gives a $16\times11$ matrix. It has rank 11 at every presentation. It suffices to check one per pair $(Z,B)$ since the unmarked equation and Euler columns are equivariant under the constant change of orthogonal frame. With the mark restored the matrix has size $23\times16$. It is injective as well, since the five extra $H$ columns are multiplication by $-d$ in the first equation alone.

Let $\varpi$ be a uniformizer and let $m$ be the valuation of five. In a lift, any first nonzero odd displacement of order less than $m$ would be killed by this injective differential. Indeed the equations modulo five vanish in their odd part on the entire ambient fixed locus, even off the solution space. This proves inductively that all odd coordinates are divisible by five. At order $m$ divide the odd equation by five. The odd displacement is now free to contribute an image of the differential and must cancel the odd error of the mixed terms at the original point. Even displacements of any positive valuation have no effect on that error after division and reduction. This argument uses no smoothness assumption on the zero scheme of (1). The squared mark term has valuation at least $2m$.

## 4. Which coefficients are forced to vanish

Suppress a common factor $z$ and put
$$
 E_1=RV(3b^2+Z),\quad E_2=4RT^3,\quad E_3=R^2V,\quad
 E_4=RV^3,\quad E_5=Rb(b^2-Z).
$$
These are degree-15 forms. The marking equation contributes zero to the odd error. Up to nonzero scalars, the three mixed errors in the sextic equation, with the multipliers reduced, are
$$
\begin{array}{c|l}
 xy& c\nu\eta^2 E_1 + p E_2\\
 vx& -q\eta E_3+c\xi\nu^2 E_4\\
 vy& p E_2+4q\nu E_3+c\xi\eta^2 E_5 .
\end{array}                                                     \tag{2}
$$
The replay verifies the expansions symbolically. For $c=p=q=1$ the projective possibilities in these column orders are $(i,1)$, $(-1,i)$ and $(1,j,i)$ with $i,j\in\mu_6$. In the second case the ratio uses $\xi^2\nu^3$, which runs through $\mu_6$.

Project the indicated columns onto the cokernel of the unmarked differential. If independent, they stay independent upon restoring the marks. For each loss of rank, project the same columns with seven initial zeros to the cokernel of the full differential. The last column lists the support of all possible dependencies in the marked test, with counts. A column belongs to this support exactly when deleting it leaves the rank unchanged.

| Exchange | Columns | Unmarked rank loss | Exact phase tests passing unmarked | Marked rank loss and support |
|---|---|---:|---:|---|
| $xy$ | $1,2$ | 28 | 4 | none |
| $vx$ | $3,4$ | 140 | 0 | 34 with $\{3\}$ |
| $vy$ | $2,3,5$ | 380 | 4 | 34 with $\{3\}$ and 50 with $\{3,5\}$ |

Each remaining loss of rank is one. In particular in the first two exchanges the $c$ column is always independent of the others, and in the third the $p$ column is always independent. This proves the result. The eight exact cancellations before restoring the marks give no marked lift.

## Replay and limitations

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_exchanges.py"
~~~

This is a mathematical obstruction with exact finite checks, pending review. It concerns the specified reductions and the first divided equations. It does not exclude other full-rank projections or construct a rational primitive. The protected instance remains open and this argument has not been formalized in Lean.
