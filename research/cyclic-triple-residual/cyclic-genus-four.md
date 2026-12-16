# Moving genus-four curves on the exact sextic

Use the [protected polynomial](../../data/cyclic-triple-residual/instance.rec) $F_*$ in coordinates $(u,v,T,x,y,w)$, and set $X=V(F_*)$, $\kappa=5/7$ and $A=u^3x^3$. Write $H$ for the order-six group with weights $(2,0,0,3,3,1)$, $\gamma$ for its order-three subgroup and $\tau$ for its involution. The deck transformation multiplies $T$ by a primitive cube root of unity. The volume and $A$ both have $H$-weight three, so the residue is $H$-invariant.

**Result.** On the actual $X$ there are at least 96 distinct smooth embedded curves $C$ of degree twelve and genus four, with $A|_C\ne 0$. They are $H$-stable and come in 32 free deck orbits. Each lies in an algebraic one-parameter family on the fixed $X$. At each marked curve the full completed local Hilbert ring over $\mathbb C$ is
$$
 \mathbb C[[r,s]]/(r^2).
$$
In particular the second tangent does not give a second actual motion, even after ramification. The count concerns marked curves, without asserting distinct irreducible components. These germs do not yield the requested nonzero alternating trace.

## The binary equation

Take binary forms $W,Q,R,S$ of degrees $3,2,2,2$ in $a,b$. In $\mathbb P^3_{a,b,m,z}$ use the complete intersection and map
$$
 m^2=Q,\qquad z^3=W,\qquad
 \phi=[z^2:R:S:ma:mb:mz].
$$
The action of $H$ has weights $(0,0,3,4)$ on the source. Require the binary quintic $WQ$ to have five distinct projective zeros, $R,S$ to be coprime, and $Q,R,S$ to be linearly independent.

The source is smooth by the branch conditions over $[a:b]$, and connected by the complete intersection resolution. Adjunction gives $K_C=\mathcal O_C(1)$ of degree six, so $g=4$. On $m\ne0$, the ratios of $x,y,w$ recover $[a:b:z]$. Using $R$ or $S$ then recovers $m$ in that scale. At $m=0$, the ratio $R:S$ separates the two zeros of $Q$ since $Q$ is outside the pencil. Over each of them $z^2$ separates the three cube roots. One of $ma,mb$ detects the local parameter $m$. This proves that the map embeds the curve by sections of $2K_C$. Its six sections are independent and $z^6m^3a^3$ is nonzero on the curve.

The condition $F_*(\phi)=0$ is just the binary identity
$$
\begin{aligned}
 0={}&W^4+R^6+S^6+Q^3(a^6+b^6+W^2)\\
 &+\kappa\big(W^2RQab+W^2S^3+W^2Q^2ab+WRQ^2 b^3
                 +WS^3Qb+RS^3Qab\big).
\end{aligned}
$$
This gives thirteen coefficients for thirteen unknowns. More generally every $H$-invariant sextic gives a binary form of degree twelve. Indeed the basis $m^i z^j$, $0\le i<2$, $0\le j<3$, over the binary ring has six distinct weights.

## The lift and the orbit count

Over $\mathbb F_5$ the mixed terms disappear. The [replay](cyclic_genus_four.py) tabulates $R^6+S^6$ for all ordered pairs and matches the negative of the remaining expression for all $W,Q$, imposing the open conditions above. There are 32 points. In increasing $b$-degree, one point and its lift modulo 25 are

| Form | Modulo 5 | Modulo 25 |
|---|---|---|
| $W$ | $(0,2,0,4)$ | $(10,22,5,14)$ |
| $Q$ | $(3,0,2)$ | $(18,15,17)$ |
| $R$ | $(2,1,2)$ | $(2,1,7)$ |
| $S$ | $(2,4,2)$ | $(22,9,2)$ |

At every point the Jacobian of the thirteen coefficients of $7F_*(\phi)$ is invertible modulo five. Hensel lifting gives a solution over $\mathbb Z_5$, algebraic over $\mathbb Q$ since the square system has an invertible Jacobian there. The embedding conditions persist, and $X$ is smooth by Fermat reduction. The same Jacobian makes the marked curves persist étale locally over the whole [92-coefficient family](cyclic-complete-intersection.md#tests-on-bases-that-contain-the-exact-target) through $F_*$. In particular its arithmetic connectedness condition and this curve construction hold on the same base.

For uniqueness, two presentations with the same image induce an isomorphism of the canonical models commuting with $H$. Its projective linear transformation preserves the weight spaces. Indeed a common shift of all four weights must preserve the unique repeated weight zero. Write its blocks as $B$ on $a,b$ and $\mu,\nu$ on $m,z$. The two lists of sections of $2K_C$ agree after pullback up to a single scalar $\lambda$, since they define the same map on the proper connected curve. The slots $u,w$ give $\lambda=\nu^2=\mu\nu$, and $x,y$ give $\mu B=\lambda I$. This is a scalar transformation of the canonical coordinates, so the normalized data coincide. Deck translation simply multiplies $S$ by the chosen cube root. Its two nonidentity powers reduce outside $\mathbb F_5$ and $S$ is nonzero. The 32 lifts and their translates therefore give 96 distinct images after a common embedding into $\mathbb C$.

## A chart covering all embedded deformations

We detail the line bundle variables because the extra tangent disappears if one varies only the equations and the six quadrics.

* Use canonical coordinates for the deforming curve. The canonical embedding persists over local Artin bases by base change and the embedding on the special fiber. Its quadric and cubic lift by the vanishing of $H^1(\mathcal I_C(d))$ from the complete intersection resolution. Their lifts generate the ideal by Nakayama's lemma. Normalize the equations as $m^2=Q+q_2$ and $z^3=W+h_3$, with $q_2,h_3$ arbitrary combinations of standard monomials ($m$-exponent below two, $z$-exponent below three) of their respective degrees. These are unique after eliminating the leading terms, including multiples of the quadric from the cubic. Conversely this perturbation is flat by lifting a regular sequence. In each degree the standard monomials remain a basis by flatness.
* Projection to $[a:b]$ thus has a free graded module description with basis $m^i z^j$ as above. On the two opens $a\ne0,b\ne0$, the classes of degree-zero Laurent monomials with both $a,b$ exponents negative are
$$
 \frac{mz}{ab},\quad\frac{z^2}{ab},\quad
 \frac{mz^2}{ab^2},\quad\frac{mz^2}{a^2b}.
$$
  Their weights are $1,2,5,5$. They give the full relative $H^1(\mathcal O_C)$. Multiply the transition of $\mathcal O_C(2)$ by $\exp(\rho)$ with $\rho$ an infinitesimal combination of these four classes. In characteristic zero this parametrizes all formal line bundle variations by the logarithm on nilpotent units and the additive Čech quotient. The two opens are affine, so there are no local line bundle deformations left out.
* Sections of the varying bundle lift freely since $H^1(\mathcal O_C(2))=0$. At each order solve $\psi_b-\psi_a=e$ on the overlap by putting terms with nonnegative $b$-exponent into $-\psi_a$ and the rest into $\psi_b$. A degree-two standard monomial cannot have both exponents negative. Add an arbitrary global standard quadric per slot. The same splitting in degree twelve trivializes the space of equations. Restricting $7F_*$ now imposes 69 scalar conditions.
* This gives $9+15+4+6\cdot 9=82$ parameters before removing projective canonical frames and the common scalar of the six sections. Their combined Lie algebra has the weights of $\operatorname{End}(\mathbb C^4)$ for the canonical action. It acts freely infinitesimally, since the source has genus four and the map is an embedding. A complement stable under $H$ gives a formal slice by the implicit function theorem. These choices exhaust the ambiguity of presenting an embedded deformation, so the equations on the slice give its Hilbert germ.

A shift $h$ varies a section of weight $j$ by a term of weight $j+h$. Equation variations and Picard variables use their own weights. These are substitution shifts, the negatives of the pushforward characters on motions. All linear splittings can respect the grading. The [replay](cyclic_genus_four.py) computes the following blocks.

| Shift | Equations | Parameters | Frame and scalar | Rank at 5 | Rank in characteristic zero |
|---|---:|---:|---:|---:|---:|
| 0 | 13 | 19 | 6 | 13 | 13 |
| 1 | 11 | 13 | 1 | 11 | 11 |
| 2 | 11 | 10 | 2 | 8 | 8 |
| 3 | 12 | 17 | 4 | 12 | 12 |
| 4 | 12 | 14 | 2 | 11 | 12 |
| 5 | 10 | 9 | 1 | 8 | 8 |

For each shift except four the rank modulo five attains the characteristic-zero upper bound from rows and frame directions. For shift four keep eleven unit pivot columns and try each remaining column to form a twelve-row determinant. The least valuation found is one at 24 seeds, two at seven seeds and four at one seed. These are exact nonvanishings by lifting the binary system and evaluating the determinants up through modulus $5^5$. The tangent shifts after quotienting are therefore $1,3$, once each. The only remaining equations have shifts $2,5$ with multiplicities three and two. Independently, the [normal indices](cyclic-character-indices.md) give the same differences of dimensions.

## The obstructed motion and the reduced family

The shift-one matrix has full row rank modulo five. At all 32 seeds a kernel vector has Picard coordinate $\rho=mz/(ab)$ and zero curve-equation variation. That vector lifts in the kernel over the local ring at five by a unit minor. It survives the frame quotient because frames preserve the canonical square. For a section $f$ take first- and second-order coefficients $\psi,\eta$ on the two opens. Modulo five their transition equations are
$$
 \psi_b-\psi_a=\rho f,\qquad
 \eta_b-\eta_a=\rho\psi_a+\tfrac12\rho^2 f .
$$
The first coefficient includes the global correction in the chosen kernel vector. The Hessian of the reduction of $7F_*$ is zero. Thus the second-order error is just $\sum_i (7F_*)_i(\phi)\eta_i$. The replay checks agreement of the two charts. Adjoining this column to the shift-two matrix raises the rank from eight to nine in every case. The obstruction survives in characteristic zero since the shift-two rank is exactly eight there and the calculation to this order only divides by units at five.

Eliminate the linear image equivariantly in characteristic zero. Write $r,s$ for the two remaining variables of shifts one and three. A monomial $r^i s^j$ in a residual equation must have $i+3j$ congruent to two or five modulo six. This forces $i\ge2$. The obstruction gives a nonzero coefficient of $r^2$ in at least one equation, which therefore generates $(r^2)$ in the completion. This proves the ring assertion, including all higher orders.

The $\gamma$-fixed Hilbert locus itself has completion $\mathbb C[[s]]$ and is smooth of dimension one at the point. It supplies actual algebraic motions on $X$. Equivalently the zero and three blocks are both surjective, so the $\gamma$-fixed incidence is smooth of relative dimension one there even over varying $\gamma$-invariant ambient sextics. The second direction is nilpotent on the full fixed-ambient germ. Any reduced parameter space through it has local image of dimension at most one.

Run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_genus_four.py
~~~
