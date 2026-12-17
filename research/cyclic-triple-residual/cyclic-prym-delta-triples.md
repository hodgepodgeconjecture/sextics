# The transverse curves at two families of triple roots

**Result for review.** At a general line of either family (3) of the [coordinate endpoint calculation](cyclic-prym-delta-endpoints.md#lines-with-the-double-root-held-fixed), neither small cover has an exceptional fiber curve admitting a nonconstant map to $E\colon y^2=x^3+1$. Here the covers are the one ordering the roots of the cubic and the one marking a root and adjoining a cube root of the discriminant. This rules out the [necessary local contribution](cyclic-prym-delta-twists.md) from these curves on the fixed member. The argument uses a good specialization of two genus-nine curves as well as elliptic curves. Prepared with OpenAI Codex assistance.

## The transverse surface

Work at the geometric generic point of a component of one of the two families, so $q$ is transcendental. Set $k=5/7$, $\rho^6=-1$, and fix a leading slope $\lambda$ with
$$
                 d=\lambda^6=-1-kq-q^2,\qquad h=2q+k .
$$
Use the two choices in this table, with $u=t$, $v=1$, $y=Y+s t$, and $Z=q t^3+n t^2+p t+z$. The letter $p$ is a coordinate until the finite-field calculation.

| Case | $x$ | $w$ | $C$ | $g(t)$ |
|---|---|---|---|---|
| $b_x$ | $\rho+X+r t$ | $a t+B$ | $k\rho$ | $t^3+Z$ |
| $b_w$ | $a t+B$ | $\rho+X+r t$ | $k\rho^2$ | $t^2(a t+B)$ |

Take $q$ as parameter along the family, so we work transversely with it fixed. Give $t,B,n$ weight one, $s,p$ weight two, $Y,z$ weight three, $r$ weight five and $X$ weight six. With the slope $a$ initially arbitrary of weight zero, the terms of least weight in the fixed $F$ after the constant cancellation are of weight six, namely
$$
          6\rho^5(X+r t)+t^6+(a t+B)^6+Z^2+k t^3 Z+C(Y+s t)g(t).    \tag{1}
$$
There are no terms of lower weight. In particular at the center the differential of the equation of order two in $t$ vanishes. The degrees of the variables in that equation are not by themselves a proof of this last assertion, but the only possible linear variables of weight at least four are $X,r$ and the corresponding partials at the center are the constant $6\rho^5$ and its product with $t$.

Eliminate orders six, five, four, three, one and zero for $a,B,s,Y,r,X$ respectively. At the center the diagonal derivatives in this order are $6\lambda^5,6\lambda^5,Cg_3,Cg_3,6\rho^5,6\rho^5$, with $g_3=1+q$ or $\lambda$. This is a triangular implicit system. The leading terms follow by the same elimination on (1) with $a=\lambda$ after solving the order-six equation. To justify the filtration, rescale positive-weight variables and $t$ by the indicated powers of an extra parameter and divide by its sixth power. At parameter zero the displayed triangular equations have the stated nonzero diagonal also at the rescaled solution. Formal implicit solution and uniqueness give the leading weighted coefficients. Equivalently solve successively in weighted order in the completed local ring.

The remaining equation of order two starts at weight four in $n,p,z$. Set $n=1$ to display its weighted initial form. Write
$$
   m=-h/(6d),\quad
   (\gamma,\kappa)=
   \begin{cases}
   (1/(1+q),1/(1+q))& b_x,\\
   (m,0)& b_w .
   \end{cases}
$$
Then $B=\lambda m$, and $S=Cg_3s$, $T=Cg_3Y$ satisfy
$$
\begin{aligned}
 S&=-15d m^2-1-hp,\\
 T&=-20d m^3-2p-hz-\gamma S,\\
 0&=15d m^4+2z+p^2+\gamma T+\kappa p S.                            \tag{2}
\end{aligned}
$$
The last equation after substitution has coefficients $2-\gamma h$ on $z$ and $1-\kappa h$ on $p^2$. Both are nonzero generically, also checked at the specialization below. It gives
$$
                        z=A p^2+B_1p+C_1 .                           \tag{3}
$$
Before setting $n=1$ the two terms identified in (2) were multiples of $nz$ and $p^2$.

## The exceptional parameter line and its covers

Take the weighted blowup in $n,p,z$ of weights $1,2,3$. In the $n$ chart substitute $n=\tau$, $p=\tau^2 P$, $z=\tau^3 Z_0$ and divide the remaining equation by $\tau^4$. The exceptional curve has coordinate $P$ with $Z_0$ the quadratic (3) evaluated at $P$. This chart of the strict transform is smooth along the exceptional by $2-\gamma h\ne0$. After scaling the line coordinate by $\tau$ the cubic, up to a common factor, specializes to
$$
   f_P(t)=q t^3+t^2+P t+Z_0(P),\qquad
   D(P)=P^2-4qP^3-4Z_0-27q^2 Z_0^2+18qP Z_0 .                       \tag{4}
$$
The original discriminant has the extra factor $\tau^6$, a cube and a square. The quartic $D$ is squarefree by the good specialization below. Each collision at a finite $P$ is simple on the exceptional line and the corresponding discriminant branch is smooth transverse to that line. Locally the ordered cover uses the square root of a parameter. On the single-mark cover the discriminant has order one or two on a parameter, so its normalized cube root is also smooth.

The only missing exceptional point has $n=p=0$ in weighted projective coordinates, since the $p^2$ coefficient is nonzero. In the $z$ chart before quotient use $z=\tau^3$, $p=\tau^2 P$, $n=\tau N$. At $\tau=P=N=0$ the transformed equation has nonzero derivative in $N$. The scaled cubic is $q t^3+1$ there, hence separable. All the root and cube-root choices after removing powers of $\tau$ are étale on this smooth chart. The remaining quotient is by a subgroup of the cube roots of unity. Such surface quotient points have only rational exceptional curves, for example by the toric resolution after linearizing the cyclic action. Further point blowups on a resolution add only rational curves. Thus it suffices to study the smooth projective function fields over the exceptional parameter line in (4).

For the cover ordering all three roots it suffices to exclude maps to $E$ on two curves
$$
  \mathcal D\colon y^2=D(P),\qquad
  \mathcal Y\colon v^2=f(t)=(B_1+t)^2-4A(C_1+t^2+q t^3),
               \qquad v=2A P+B_1+t .                               \tag{5}
$$
The second is the single-root curve $f_P(t)=0$, irreducible since $f$ is squarefree of degree three. Hence the cubic over the parameter line is irreducible and has group $S_3$ by the nonsquare discriminant. The two curves in (5) are the sign quotient and a transposition quotient, respectively. A nonzero differential of a map to $E$ on the ordered curve would give one on a quotient, by taking elliptic sums over the alternating subgroup or one of the transpositions. Indeed the invariant spaces of these subgroups together span every irreducible representation, and averaging gives orthogonal projections in an invariant metric.

For the other cover take
$$
 \mathcal T\colon r^3=D(P)=J^2 R\quad\text{over }\mathcal Y,\qquad
 J=3qt^2+2t+P,\qquad R=(1+qt)^2-4q(P+t+q t^2).                       \tag{6}
$$
The discriminant identity follows by dividing out the chosen root. At infinity on $\mathcal Y$ the functions $t,v,P$ have pole orders $2,3,3$ respectively. Both $J,R$ have pole order four. Over each simple zero of $D$ the two points of $\mathcal Y$ have multiplicities two and one in the pullback of $D$. The double root gives a simple zero of $J$ and the other a simple zero of $R$. Thus $J$ and $R$ have disjoint simple zeros, four each. There is no ramification over infinity in (6). Riemann–Hurwitz gives genus nine.

## Why one good reduction is enough

All the exceptional equations (3)–(6) are defined over the rational $q$ line. We specialize to $q=2$ and then reduce at **2017**. In both cases $A\ne0$, the cubic $f$ and quartic $D$ have full degree and simple roots, and the denominators in (2) are units. Hence (5) has good reduction, also at the intermediate characteristic-zero specialization. In (6) the simple disjoint branch points persist, with the same multiplicities. Normalization gives good reduction there too. Étale locally at a branch point the equation is a cube root of a parameter to the first or second power times a unit. At infinity multiply $r$ by a fourth power of a local parameter and the resulting right side is a unit. These descriptions give smooth proper models after harmless extensions splitting the sections.

A nonzero homomorphism of the geometric generic Jacobian to $E$ would survive both good specializations. We recall the details. The existence of such a map over larger algebraically closed constants descends to the algebraic closure of the field of definition by spreading out and specializing, keeping a nonzero value on a torsion point. A map and such a torsion point are defined over a finite extension. Take a valuation over the indicated specialization, allowing ramification. A homomorphism of abelian varieties with good reduction extends to the abelian schemes over a discrete valuation ring by the Néron mapping property. Specialization is injective on homomorphisms since prime-to-residue-characteristic torsion specializes injectively and these torsion points are dense. One can repeat after extending constants at the next step. A nonconstant curve map is equivalent over algebraically closed fields to a nonzero homomorphism from its Jacobian.

### An absolute test using Cartier

Let a smooth projective curve of genus $g\le9$ and $E$ have the displayed good models over $\mathbb F_l$, $l=2017$. On the curve write Cartier on holomorphic differentials, in a basis over the prime field, as $M\sigma^{-1}$ in column convention, where $\sigma$ raises coordinates to the $l$-th power. On the basis differential of $E$ the Cartier scalar is $e=1983\ne0$.

If the curve maps nonconstantly to $E$ over the algebraic closure, we may choose a separable map. Indeed an inseparable map of smooth curves factors through relative Frobenius and one can repeat, identifying Frobenius twists using the prime-field models. Its pulled-back differential is nonzero. For the column $w$ of any such pullback, functoriality of Cartier gives
$$
                          M w=e\,\sigma(w).
$$
The pullbacks are additive in the map and ignore translations. Their span is therefore a nonzero equivariant quotient of
$\operatorname{Hom}(\operatorname{Jac},E)\otimes_{\mathbb Z}\overline{\mathbb F}_l$, with the **linear** action on the quotient given by $M/e$ and the action on the source given by Galois on the integral homomorphisms, extended linearly. The equality above on the generating pullbacks verifies equivariance.

The group of homomorphisms is free of rank at most $4g\le36$, by complete reducibility and the rank bound four on endomorphisms of an elliptic curve. Its Galois action has finite image since finitely many generators are defined over a common finite field. Every eigenvalue in characteristic zero is thus a root of unity of some order $m$ with $\varphi(m)\le36$. Reduction of the integral characteristic polynomial shows that some eigenvalue of $M/e$ must be killed by $X^m-1$ for such an $m$. This reasoning allows maps first defined over an arbitrary finite extension of the prime field. There are 72 integers to check, all at most 126. The search through $2\cdot36^2$ suffices since $m\le2\varphi(m)^2$ by prime factorization.

## Exact computation

For a polynomial $a$ let $[a]_l$ keep coefficients of powers $li+l-1$ as coefficients of powers $i$. On (5) the two Cartier scalars are the coefficients of degree $l-1$ in $D^{(l-1)/2}$ and $f^{(l-1)/2}$. Use the analogous expression for the curve $E$.

On $\mathcal T$ put $\eta=dt/v$ and $s=r^2/J$, so $s^3=JR^2$. A basis consists of
$$
          \eta,\quad b\eta/r,\quad b\eta/s\qquad (b=1,t,t^2,v).
$$
Regularity follows from the order-four poles of $r,s$ at infinity and the order-two zeros of the pulled-back $\eta$ at the eight ramification points. The three characters and the distinct pole orders of the four multipliers give independence. For $U=r^3$ or $s^3$, reduce
$$
                   b\, U^{(l-1)/3}=a(t)+v c(t)
$$
using $v^2=f$. In the corresponding block the row of image coefficients represents
$$
                  [a f^{(l-1)/2}]_l+v[c]_l .                        \tag{7}
$$
Indeed $1/r=U^{(l-1)/3}/r^l$ for $U=r^3$ and similarly for $s$. On the base use $1/v=f^{(l-1)/2}/v^l$ and the ordinary Cartier rule in $t$. The replay takes rows for images, hence the transpose of the preceding column convention.

| Case | $Z_0(P)$ modulo 2017 | Scalars on $\mathcal D,\mathcal Y$ | Point counts on $\mathcal D,\mathcal Y,\mathcal T,E$ |
|---|---|---|---|
| $b_x$ | $1346P^2+691P+701$ | $6,63$ | $2012,1955,1960,2052$ |
| $b_w$ | $883P^2+157P+145$ | $20,62$ | $1998,1956,1911,2052$ |

The products of the characteristic polynomials of the two four-dimensional blocks are respectively
$$
\begin{aligned}
 & X^8+5X^7+1435X^6+1956X^5+1163X^4+419X^3+1642X^2+1888X+847,\\
 & X^8+1972X^7+78X^6+1201X^5+2006X^4+877X^3+1329X^2+1833X+962 .
\end{aligned}
$$
In each case multiply by the two linear factors for the indicated scalars. The gcd with $X^m-1983^m$ is one for **every** order above. This covers the three curves, since the remaining one-dimensional block of $\mathcal T$ is the scalar for $\mathcal Y$.

The [replay](cyclic_prym_delta_triples.py) verifies (1)–(2) by symbolic coefficient extraction from the protected polynomial. As a check independent of the reduction in (7), it takes four unramified affine points with independent evaluation vectors $(1,t,t^2,v)$. At each it expands $v,r$ by Newton iteration in the local parameter $t-t_0$ and takes the coefficient of order 2016 directly in each differential. The values match the evaluated Cartier images, determining the two blocks. Direct point counts give the same traces modulo 2017. For (6) the count uses one point at each rational branch point and at infinity counts the cube roots of the leading unit using local parameter $t/v$.

From the repository root, with the [discriminant dependencies](cyclic-prym-delta.md#replay), run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_delta_triples.py
~~~

The geometric interpretation, good specialization and absolute Cartier argument are for review. The exclusion concerns the specified exceptional curves. General algebraic covers of the frame remain open.
