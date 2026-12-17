# The 120 lines through a zero of the cubic

**Results for review on the [fixed member](../../data/cyclic-triple-residual/instance.rec).** Let $R$ be the spatial sextic $M=0$ and $K=\mathbb C(R)$. At a general point of $R$ the 120 weighted lines with this marked zero of their cubic have geometric permutation group $S_{120}$. Their framing scales are independent sixth roots. The Galois group of the simultaneous splitting field over $K$ is
$$
                       G=\mu_6^{120}\rtimes S_{120}.                 \tag{1}
$$
This uses the lines over **this particular threefold** of endpoints. Knowing the degree at a general point of the fourfold alone would not suffice.

The [two fields of a wedge](cyclic-prym-root-fields.md) are consequently subject to a restriction. For two fields over $K$, one of degree below 360 and both of degree below 720, the only possible contributing pair is the quadratic and the cubic intermediate cover of the **same** marked line, of absolute degrees 240 and 360. No such contribution is known.

Prepared with OpenAI Codex assistance, using the [earlier incidence calculation](incidence-irreducibility.md) and the [frame construction and credits](cyclic-prym-frame-product.md).

## Normalization at the mark

Write $F=T^6+LT^3+M$ as in the [product model](cyclic-prym-frame-product.md#a-normalized-frame), with spatial variables $(u,v,x,y,w)$. Work first at a vector $b$ on the punctured cone over $R$, with $L(b)\ne0$. A weighted line on $W$ through $(b,0)$ with a simple zero there has a unique direction $d$ in the following normalization:
$$
                  Z(b+z d)=z+C z^3 .
$$
Indeed on the spatial line choose a direction with derivative one for $Z$. For cubic $z+Qz^2+Pz^3$, adding $\lambda b$ to that direction changes the coefficients to $Q+2\lambda,P+\lambda Q+\lambda^2$. Hence $C=P-Q^2/4$. In particular $C=0$ is the case of a double zero **away** from the mark.

Take $b_v=1$. The initial direction $d_0$ with $(d_0)_v=0$ satisfies $dM_b(d_0)=-L(b)$. Eliminate one entry by a nonzero partial. Write $m_j,l_j$ for the coefficients on $b+z d_0$ of $M,L$ respectively. The next equations give
$$
               Q=-\frac{m_2+l_1+1}{l_0},\qquad
               P=-\frac{m_3+l_2+(l_1+2)Q}{l_0}.
$$
The three remaining equations are
$$
 \begin{aligned}
 m_4+l_3+Q l_2+P l_1+Q^2+2P&=0,\\
 m_5+Q l_3+P l_2+2QP&=0,\\
 m_6+P l_3+P^2&=0 .
 \end{aligned}
$$
They have degrees at most $4,5,6$ in three variables. We use $d=d_0-Q b/2$.

### Recovering the selected frame and the volume

For $C\ne0$ write $a^6=1/(8748 C)$. Recover the frame $h_0,h_1$ by
$$
       h_0-h_1=b/a,\qquad h_0+h_1=54a^2d .                          \tag{2}
$$
Indeed the rows sending $(h_0,h_1)$ to the standard basis send $b$ to $(a,-a)$ and $d$ to $(1,1)/(54a^2)$. Thus $9(S^3+R_1^3)$ on this line gives exactly $z+Cz^3$, using $R_1$ for the second row. This also proves uniqueness with this choice of marked root. Scaling $b$ by $\lambda$ gives weights $-2,-6,1$ on $d,C,a$ in order.

Write $\nu=\operatorname{Res}(d^5 b/M)$ for the four-form on the cone and $\mu=\iota_{\mathcal E}\nu$ for its contraction by the Euler field. The latter has weight $-1$. On our frame the three-forms in the [product calculation](cyclic-prym-frame-product.md#a-normalized-frame) satisfy, up to fixed nonzero constants,
$$
       \sigma\ \propto\ a\mu,\qquad
       \Omega_P\ \propto\ \frac{\mu}{a}
                     \left(\frac{P(d)}{3C}-P(b)\right) .              \tag{3}
$$
Here $P$ now denotes a **spatial quadratic**, and the protected form uses $P=vx$. Indeed in basis $(b,d)$ the unframed Jacobian form $\beta$ is proportional to $\mu$ by residue at $Z=0$. The vertical derivative of $Z$ is one and the base derivatives of the marked $Z$ are zero, as in the [marked determinant formula](cyclic-prym-contact.md#a-formula-on-marked-lines). The determinant of the two rows in this basis is $1/(27a)$, giving the first formula. The middle coefficient of $P$ is $(P(h_0+h_1)-P(h_0-h_1))/2$, giving the second.

For the identification of the component, a general line of the selected incidence has a squarefree cubic coprime to $2Z+L$, and the evaluation volume contracted along the line is nonzero independent of the point on the line in a fixed basis. These are the [frame open conditions](cyclic-prym-frame-product.md#a-normalized-frame). Thus evaluation at the chosen root has full rank into $R$, since the derivative along the line is transverse to $Z=0$. In particular the selected frame dominates $R$. Conversely (2) reconstructs every frame on the open with that marked root. The transitivity proved below therefore identifies the entire geometric generic cover with the [selected frame field](frame-cover-connectivity.md).

## Four exact fibers

The following are the factor degrees of the polynomial of $C$ in the normalized direction algebra. All roots in each row are distinct.

| Prime | $b$ | Degrees |
|---|---|---|
| 13 | $(12,1,8,12,1)$ | $1,9,13,18,79$ |
| 31 | $(15,1,7,7,8)$ | $3,5,112$ |
| 13 | $(7,1,12,4,4)$ | $1,2,7,23,87$ |
| 13 | $(12,1,2,12,1)$ | $1,4,4,7,13,28,31,32$ |

For each row take the multiples of the last three equations through degree 13. The matrix has rank 440 with 560 columns, including pivots on all 105 columns of degree 13 ordered first. This last fact excludes any projective solution at infinity by evaluation. The affine algebra therefore has length $4\cdot5\cdot6=120$ by the projective complete intersection formula. The replay computes the multiplication matrix for $C$ and reconstructs the **five** entries of $d$ as univariate polynomials in $C$. It substitutes them into the original equation of $W$ in the degree-120 algebra at seven distinct values of $z$, proving the full degree-six identity. Thus the 120 distinct values of $C$ all occur. Indeed derivative one rules out a direction proportional to $b$, and the normalization is unique. The replay checks the factor products and irreducibility by Frobenius powers.

The first three rows have no zero root. In the last row the only line with $C=0$ has
$$
                   d=(12,11,5,9,9).
$$
The differential of $C$ on this sheet, on the tangent space of the cone, is the restriction of $(3,2,10,2,9)$. It is independent of $dM_b$. Compute it by subtracting the equation at $z=0$ from the six evaluations at $1,\ldots,6$ and implicitly differentiating in the six unknowns $d,C$. The corresponding matrix is invertible. The differential is also nonzero on the chart $b_v=1$ since the Euler direction kills $C$ at a zero.

## Passage to geometric monodromy

Use the smooth part of the endpoint hypersurface over the integers with the bad primes removed, retaining 13 and 31 near the indicated points. More precisely one needs only local smoothness at those points and a common geometrically integral generic fiber. The spatial sextic is smooth in characteristic zero by the Fermat reduction at five. In each chosen chart the equations are integral over the local base since the pivots and $L(b)$ are units. The degree-13 test persists on a neighborhood. The projective complete intersection is finite there by properness and absence of points at infinity. It is flat locally by the regular base and complete intersection property, or by the degree-120 bases and Nakayama's lemma. On shrinking again it is finite étale with separating coordinate $C$ by the simple roots. One can use different pivots, since the direction normalization is intrinsic.

Here are details of the specialization argument. On the common open with the finite étale cover, the scheme of orderings of its 120 sections is finite étale. Over a normal integral base its connected components are determined by the generic fiber, by normality. The action on an ordered tuple from a closed fiber by arithmetic Frobenius consequently gives a permutation in the generic arithmetic group up to conjugacy. Equivalently the component containing the tuple is a torsor for its permutation stabilizer, and this stabilizer is conjugate to the generic group. The local charts above glue on their overlaps via the normalized lines. Thus the four cycle types occur in the arithmetic group over $\mathbb Q(R)$.

The first and second rows have disjoint sets of nontrivial proper subset sums, so the group is transitive. The first row gives a 79-cycle by taking a power. This rules out a nontrivial block system, since both the block size and block count would be at most 60. The third row gives a transposition by taking an odd power. Its conjugates form the edges of a connected graph by primitivity, and hence generate $S_{120}$.

The geometric group is normal. If it were inside $A_{120}$, the sign cover would be constant over the generic fiber up to a quadratic extension of constants. This follows by restriction of Galois groups to the algebraic closure of the constants. In particular the two Frobenius signs at 13 could not differ. To see this locally, write the discriminant of the polynomial of $C$ as $c u^2$ with $c\in\mathbb Q^*$ and $u\in\mathbb Q(R)^*$. The discriminant is a unit near both points. At the vertical prime through the first point the order of 13 is one by smoothness, so $v_{13}(c)$ is even. Make $c$ a 13-adic unit by absorbing a square. Normality then makes $u$ a unit near each point. The discriminants have the same square class in $\mathbb F_{13}$, whereas the first and last rows have opposite signs by their cycle counts. The discriminant sign test follows by Frobenius acting on the Vandermonde determinant. Thus the geometric group is $S_{120}$ by the normal subgroup theorem for symmetric groups.

Finally lift the last row with its distinguished zero root. The incidence is étale and this sheet cuts $C=0$ transversely on the smooth local base. Thus the sheet with this extra equation is smooth over the prime locally and meets characteristic zero. Distinctness, the absence of other zero roots, and transversality persist there. Passing to the étale scheme of orderings over $\mathbb C$ gives a divisorial valuation with order one on one $C_i$ and zero on all other $C_j$. Permuting gives one for each index. Hence no product $\prod C_i^{n_i}$ is a sixth power unless every $n_i$ is divisible by six. Kummer theory over the splitting field gives degree $6^{120}$ for the joint extraction in (2). The group embeds in (1) with that full kernel and permutation quotient, proving (1). In particular a single chosen frame has degree 720 over $K$.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_root_lines.py
~~~

Use Python 3.10 or later with NumPy, PyYAML, SymPy and python-flint 0.9.0. The [replay](cyclic_prym_root_lines.py) checks the input polynomial and the four finite computations. The geometric arguments and the [application to wedges](cyclic-prym-root-fields.md) are for review. No protected primitive or Lean proof is asserted.
