# Stationary values at the limit of moving conics

**Proposition for review.** Let $F$ be a smooth conic over $\overline{\mathbb C(Z,a)}$ in the [Prym plane](cyclic-prym-plane-covers.md#the-plane-and-the-relevant-character), at $k=5/7$. Suppose the restrictions of $U,W$ are coprime and $U$ has six distinct zeros, necessarily of multiplicities $2,2,1,1,1,1$. Let $s$ count the distinct zeros of $W$. The following cannot hold together.

* The [twisted velocity test](cyclic-prym-conics.md#linear-pencils) at $F$ has kernel of dimension at least two.
* The ramification of $R=W^2/U^3$ over $\mathbb C^*$ has total weight at least $s$. Here only **constant values** count, with weight $e_P-1$ at each point of local degree $e_P$.

There is no simplicity requirement on $W$ or on the ramification away from $0,\infty$. The application is the [critical value argument](cyclic-prym-conic-critical.md). Prepared with OpenAI Codex assistance.

## The limiting sextic and its marks

Fix a general complex $\lambda=ak^2$, put $\epsilon=1/Z$ and $e=\epsilon^3$, and approach $\epsilon=0$. Choose $\lambda$ off the exceptional sets for the particular algebraic family under study and the finite tests below. Algebraic branches of the coefficients after projective normalization become holomorphic at zero after a finite base change. All prescribed constant critical values and their weights persist for small nonzero parameter by taking the corresponding branches as well. We use
$$
 \begin{aligned}
 \bar U&=U/\epsilon=e A_0^2+3B_0,&
 A_0&=y(kx+b y),\qquad B_0=v y^2(ky+2cx),\\
 \bar W&=W/27=x^6+v^6+y^6+d x^2v^2y^2+
                e A_0 B_0/3+2e^2 A_0^3/27 .
 \end{aligned}
$$
The coefficients $b,c,d$ are regular in $e^2$ with common limit $\lambda$. Thus the central pair is
$$
       3v y^2 L,\quad C_\lambda=x^6+v^6+y^6+\lambda x^2v^2 y^2,
                         \qquad L=ky+2\lambda x .
$$
The sextic is smooth since $\lambda^3+27\ne0$, by its partial derivatives. Call its intersections with $y=0,v=0,L=0$ the marks. We use the following facts.

1. There are 18 distinct marks with transverse intersections. No tangent to $C_\lambda$ at a mark passes through another mark.
2. Every line meets $C_\lambda$ in at least four distinct points.
3. Suppose a smooth conic meets $C_\lambda$ only at marks, with multiplicity at least four on $y=0$ and at least two elsewhere. Then it is one of the six
$$
            x^2=B v^2+C y^2,\qquad 3BC=-\lambda,\qquad
                         (1+B^3)(1+C^3)=0 .                          \tag{1}
$$

Here and below all specialized ranks are in the [exact replay](cyclic_prym_conic_limits.py), at $\lambda=4$ modulo 1009. All marks split there. The first assertion follows by checking the six intersections on each line and evaluating the tangent at every other point. For the second, write $v=b_1 x+c_1 y$ and use symmetry for the other charts. If the binary sextic has $j$ distinct zeros, the gcd of its two partials has degree $6-j$. Thus $j\le3$ exactly when multiplication by the partials on pairs of binary quadratics has a kernel, by cancellation in the polynomial ring. The same matrix detects the identically zero section. Its 28 maximal minors in the chart have degree 24. Multiplying by all monomials of degree at most eight gives a $1260\times561$ matrix of rank 525, unchanged on adjoining the row for 1. Thus there is no bad line in the special fiber. Projectivity of the dual plane gives the assertion generically.

For the third assertion enumerate all patterns using at most two marks on each line, with the stated minimum orders and total 12. At a point with order $m$ require the first $m$ coefficients from degree zero of the conic on a local parameter of the sextic to vanish. These are linear conditions on six coefficients. Discard a partial pattern as soon as the rows have rank six. Just six patterns survive, each of rank five, with multiplicity six at opposite points $(\pm r,1,0)$ or $(\pm r,0,1)$ for $r^6=-1$. This gives an upper bound at the geometric generic point. Indeed the marks form finite étale sets near the specialization and can all be labeled after an étale extension. The jets are regular there, using invertible partials, so every full rank test persists. Conversely (1) gives all six since on that conic
$$
                        C_\lambda=(1+B^3)v^6+(1+C^3)y^6 .             \tag{2}
$$

## Counting in disks and annuli

Where the limiting map to the plane avoids $C_\lambda$, $|R|$ tends uniformly to infinity on compact sets. Choose a closed disk about zero in the value plane containing all the constant values in question in its interior. Use a radius avoiding critical values on the boundary, varying slightly in a fixed interval if necessary. We count nonzero finite ramification inside its preimage. The inverse image is supported in small neighborhoods of the limiting contacts with $C_\lambda$. First use a smooth disk of the source about a contact. Suppose it contains $m$ zeros of $W$ with multiplicity, $m'$ distinct, and $k_0$ distinct poles of $R$ on the nearby conic. The integer $m$ is the limiting intersection order. Let $D_0$ be the part of the inverse image in this neighborhood. Then
$$
     \text{nonzero ramification weight in }D_0
           =m'-\chi(D_0)\ \le\ m'-1+k_0.                             \tag{3}
$$
In fact the map to the value disk has degree $2m$ with weight $2m-m'$ at zero. This gives the equality by Riemann–Hurwitz. Each complementary region bounded inside the source disk contains a pole by the maximum principle. Hence the planar domains have at most $k_0$ holes in total, giving (3). On a source **annulus** the same argument gives $m'+k_0$ as upper bound since there can be one additional hole separating its ends.

Two refinements for disks will be useful.

* At a simple limiting contact $m=1$ the nonzero weight is zero. In a local trivialization the critical equation would give $W'=(3/2)(W/U)U'\to0$ since $|W/U|=O(|U|^{1/2})$. This contradicts the simple zero of the limit.
* Equality in the upper bound in (3) requires a single connected domain with exactly $k_0$ holes. Its outer boundary surrounds all $k_0$ poles and the map has strictly positive winding there, by properness and the boundary orientation. Thus
$$
                       2m>3n,\qquad
        n=\text{sum of the orders of }U\text{ at these poles}.          \tag{4}
$$

In particular a contact with $k_0=0$ costs at least one unit from $m'$. Counts of zeros in these neighborhoods follow from conservation of intersection number. At a nodal limit one can also subtract the counts on the smooth disks from the total degrees, for a polynomial nonzero on both components.

## Singular limits

We describe the source neighborhoods explicitly. If the limiting conic is a pair of distinct lines, it is smooth away from one node, and the smoothing of that node gives an annulus. If the conic tends to a double line, complete the square in a coordinate normal to the line. In coordinates varying regularly the equation becomes $X^2=Q(S,T)$ with $Q$ a binary quadratic tending to zero. Divide $Q$ by its common parameter power and rescale $X$ by the square root of that power after base change. The resulting special fiber maps either as a smooth double cover of the line with two branch points, or as two lines each mapping isomorphically to the same line. In the latter case use the nodal description again. Near the node the equation has the local form $u v=\delta$ for a parameter function $\delta$ tending to zero, by translating the critical point and diagonalizing the nondegenerate quadratic part. The limiting map is defined everywhere since $S,T$ do not vanish simultaneously on the rescaled conic.

In the two-component case, each line other than a marking line has at least four contacts, at most one of them a tangency at a mark. Away from the node a simple contact contributes zero and an unmarked contact costs at least one by (3). A tangency at a mark has at most one pole nearby, since the line cuts the marking line simply. Thus each such component costs at least two units away from the node. A component mapping to a marking line costs at least five units, since its contacts are simple. If the node maps off the sextic there is no compensation. At a node over a mark, if neither component maps to a marking line there are at most two poles nearby, one for each intersection with the corresponding factor of $v y L$. At an unmarked node over the sextic there are none. If either component maps to a marking line there are at most four poles near the node, using the total degree four of $\bar U/y^2$ on the general conic or degree two of $y$ there. The marks are disjoint. In all cases the annulus bound falls short of recovering the losses. The total is strictly below $\sum m'=s$.

For a smooth double cover of a line other than a marking line, at least one of the four or more distinct contacts is simple or unmarked and off the two branch points. Its two inverse images cost at least two units. The only possible gains are at branched marked contacts. Each has at most two poles nearby and hence a gain of at most one. A gain requires $2m>3n$ with $n\ge2$, so the contact on the line must be multiple, since a simple one would give $m=2$. At most one mark is tangent. Finally, for a double cover of a marking line, at least four simple contacts are unbranched, for a loss of at least eight. There are at most four relevant poles in total. This completes the singular cases.

## Smooth limits and the rank test

Suppose the central conic is smooth. Any multiple contact with the sextic is transverse to a marking line through the contact point. Thus $k_0\le1$ there. No contact can contribute more than $m'$. For total weight at least $s$, every contact must be marked, multiple, and give equality in (3) with one pole. By (4) the contacts on $y=0$ have $m\ge4$ and the others $m\ge2$. We are left with (1).

We now use the hypothesis on velocities. Take the matrix of $T_1$ from the [linear pencils](cyclic-prym-conics.md#linear-pencils), in the coordinates $(\epsilon,\lambda)$ and normalized outputs. Use the two parameter columns
$$
        \binom{\bar U+3e\bar U_e}{3e\bar W_e},
        \qquad\binom{\bar U_\lambda}{\bar W_\lambda},
$$
and the three spatial derivatives of $(\bar U,\bar W)$, still dividing the first row by $y$ before forming the coefficient matrix. This is an equivalent test for $e\ne0$ using $\epsilon\partial_\epsilon$. Include columns for all multiples by $F$ from $S_2\oplus S_5$ in the outputs. The resulting matrix $M$ has size 51. There are three automatic kernel vectors from the spatial velocities divisible by $F$, so we require rank at most 46. This condition is closed.

At $e=0$ the entire smooth curve of diagonal conics $F=x^2-Bv^2-Cy^2$ with $3BC=-\lambda$ satisfies this condition. To see it take a linear form $p$ and a scalar $j$, and put
$$
 \begin{aligned}
 q&=Cp/B+jx,& \dot B&=(1+B^3)p,& \dot C&=(1+C^3)q,\\
 \dot\lambda&=-3(C\dot B+B\dot C),&
 \dot v&=-B^2vp/2,& \dot y&=-C^2 yq/2,&
 \dot x&=(xp/B+j y^2)/2.
 \end{aligned}
$$
These are polynomial velocities, using $\dot B,\dot C$ as auxiliary entries. They preserve the conic equation modulo $F$, and preserve (2) since the variations of the two coefficients cancel those of $v^6,y^6$. Require $\dot L$ to belong to $L S_1$ modulo $F$, at most two linear conditions on the four inputs. The logarithmic velocity for $\epsilon$ can then cancel the logarithmic variation of $v y^2 L$, since all three quotients are linear modulo the conic. These give at least two independent velocities, by the formulas for $\dot v,\dot y$.

Normalize the coefficient of $x^2$ in $F$ to one. At the six conics (1) the replay checks rank 46 and computes the tangent equations
$$
                          A\,dM\,D=0 ,
$$
where the rows of $A$ and columns of $D$ are bases of the left and right kernels. These are the differentials of the rank conditions by eliminating an invertible block of size 46. On the five other coefficients of $F$ and $e$, they have rank five at all six points. The rank lower bounds persist at general $\lambda$ by the same labeling and invertible minor argument. The central curve supplies the opposite bounds.

Consequently the rank locus has local dimension at least one and tangent dimension one there. It is regular of dimension one, with unique germ equal to the displayed central curve. Even a ramified arc with $e\ne0$ generically cannot approach these points. This proves the proposition.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_conic_limits.py"
~~~

Use Python 3.10 or later with SymPy, NumPy and python-flint. The line matrix ranks, contact patterns and tangent ranks are exact. The limiting and generic arguments require mathematical review.
