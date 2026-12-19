# Curve families and a rational trace on the discriminant

**Fixed-member construction criterion for review.** One sufficient route to the [protected certificate](../../data/cyclic-triple-residual/instance.rec) is a surface parametrizing curves in $X$ whose correspondence hits the protected pair. For this route the ordinary trace can be tested entirely on a curve of **unframed** weighted lines over an algebraically closed field of transcendence degree two. One seeks one rational point on a sextic twist, with the explicit nonzero trace (1). Additional covers of the curve are unnecessary. An equivalent search uses any algebraic period of a family of curves.

For the fixed $X$ the 26 coefficients entering the simple discriminant terms have full rank already in order six on a single surface germ. An exact example on a separate curve shows how the sum can survive, including the contributions at moving poles. The global sum for a qualifying point on the protected member remains open.

We use the [line incidence](incidence-irreducibility.md), the [elliptic product](cyclic-prym-frame-product.md) and the [critical trace](cyclic-prym-critical-marks.md). The incidence approach is due to `rbajaj5` and the isotrivial interpretation to `benediamond`. This note and the [replay](cyclic_prym_surface_trace.py) were prepared with OpenAI Codex assistance.

## The test

Work over $\mathbb C$. The **surface condition** is that a three-cycle with rational coefficients in $S\times X$, with $S$ a smooth projective surface, induces a map from $H^{2,0}(S)$ to $H^{3,1}(X)$ nonzero after projection to $V$. By the [single-source result](cyclic-prym-single.md) its unprojected image then contains all 67 directions. Its support in $X$ has dimension at most three, giving the [fixed-member test](cyclic-prym-fixed.md). We make no claim that a surface source is necessary for general divisor support. For the distinction between niveau and coniveau see Vial, [Niveau and coniveau filtrations on cohomology groups and Chow groups](https://arxiv.org/abs/0907.3535), Proposition 1.1.

Write $K=\mathbb C(\mathcal M)$ for the field of weighted lines. Choose spatial coordinates on the binary line and put $\Delta=\operatorname{disc}Z$ for its cubic. Write $r^6=\Delta$. This determinant cover lies under the [degree-18 framing](cyclic-prym-frame-mark.md#the-compact-evaluation), with an inessential constant in $r$ absorbed. For a [box label](cyclic-prym-fixed.md#labels-and-consequences) $N=T H$ of the smaller sign denote the [compact three-form](cyclic-prym-critical-marks.md#a-trace-formula-for-the-26-inputs) by $\Psi_N$. Then
$$
                   \Psi_N=d_N/r^5,\qquad d_N\in\Omega^3_{K/\mathbb C}.
$$
Indeed on the binary line the fixed invariant differential of the framed cubic pulls back to a constant times $r\,dq/T^2$, by change of coordinates. The compact contraction with this differential transforms by $\zeta$ for $r\mapsto\zeta r$. The determinant kernel acts trivially. Holomorphic extension to a smooth projective model of the determinant cover follows by trace from the frame.

Choose algebraically independent $a,b\in\overline K$, set $k_0=\overline{\mathbb C(a,b)}$ inside $\overline K$ and let $D$ be the smooth projective curve with field $k_0K$ over $k_0$. Write $\varphi_N=d_N/(da\wedge db)$ as a relative differential. The surface condition is **equivalent** to existence of such $a,b$ and
$$
 P=(A,B_1)\in J_\Delta(k_0K),\qquad
 J_\Delta\colon\ B_1^2=A^3+\Delta,\qquad u=A^3/\Delta\notin k_0
$$
with
$$
 \boxed{\quad
  \ell_N(P)=\operatorname{Tr}_{k_0 K/k_0(u)}
        \frac{3 B_1\varphi_N}{A\Delta\,d\log u}\ne0
          \quad\text{for some }N .\quad}                             \tag{1}
$$
Each trace belongs to $k_0$. In a successful example the 26 values are independent over $\mathbb C$. For a change $r\mapsto h r$ use weights $2,3,5$ in $h$ for $A,B_1,\varphi_N$ respectively. Both $u$ and (1) are unchanged.

### The ordinary trace

On the full possibly disconnected curve $\widetilde D$ obtained by normalizing $r^6=\Delta$, consider
$$
 f=(x,y)=(A/r^2,B_1/r^3)\colon\widetilde D\to E_0:\ y^2=x^3+1,
 \qquad
 f^*\eta=\frac{A r}{3B_1}\,d\log u,\quad\eta=dx/y.
$$
Use $[\zeta]\,(x,y)=(\zeta^{-2}x,\zeta^{-3}y)$ on $E_0$. It acts on $\eta$ by $\zeta$. The map is equivariant, and $x^3=u$. The generic fiber square of $f$ with $D\to\mathbb P^1_u$ and $E_0\to\mathbb P^1_u$ is Cartesian. Indeed $r$ is recovered from its square and cube. Hence
$$
                    f_*(\varphi_N/r^5)=\ell_N(P)\eta.                \tag{2}
$$
Here $\varphi_N/r^5$ is holomorphic. To see this, spread the data to a surface with parameters $a,b$, passing to a finite extension of the parameter field to define the chosen geometric component and the maps. Resolve the total space and take a smooth general fiber. The relative differential comes from the holomorphic top form by division by a local base volume. Thus (2) is holomorphic, proving constancy in $u$. Equivalently the trace coefficient is given by pairing with $\overline{f^*\eta}$ and dividing by the elliptic norm on complex fibers. With value zero for constant maps this is additive in $P$ and conjugate linear for the complex multiplication action. This follows from the addition law for invariant differentials.

### From a point to a surface

On the spread threefold over a smooth projective model $S$ the top form has pushforward to $S\times E_0$ equal to
$$
                   (\ell_N(P)\,da\wedge db)\wedge\eta .
$$
It extends holomorphically by proper trace after resolution, so the first factor is holomorphic on $S$. Adjoin all remaining frame choices. Pulling back and tracing multiplies this answer by the generic degree. Use a fixed isogeny from $E_0$ to the framed Fermat elliptic curve, which exists by the [binary formulas](cyclic-prym-frame-mark.md#calculation-of-the-pairing) or equality of $j$-invariants. Map to $X$ by evaluation, resolving the graph.

By [compact evaluation (1)](cyclic-prym-frame-mark.md#the-compact-evaluation) the pullback of the class $\gamma_N$ is a common nonzero constant times the pullback of $\Psi_N\wedge\bar\eta$ in cohomology, allowing a constant for the isogeny. Consequently the transpose of the resulting correspondence to $X$ sends $\gamma_N$ to a nonzero constant times $\ell_N(P)\,da\wedge db$ on $S$, by projection and integration over $E_0$. This proves sufficiency by duality. The same correspondence works for all $N$. The [single-source theorem](cyclic-prym-single.md) and duality give the asserted independence.

### Removing all extra covers of the curve

Conversely choose a component of a successful cycle and a resolution $Y$ with maps to $S$ and $X$ giving a nonzero pairing of $\gamma_N$ with the pullback of a conjugate holomorphic two-form on $S$. Such a choice is possible for any $N$ by the single-source theorem and duality. Lift to the resolved evaluation graph after a generically finite extension of $Y$. This uses only proper surjectivity, by taking a closed point of the fiber over the generic point of $Y$ and resolving its closure. The pairing scales by the degree.

The lifted threefold dominates the frame threefold and $S$, since otherwise one of the holomorphic forms of degree three or two pulls back to zero. By compact evaluation the pairing uses $\Psi_N$ and the conjugate differential of an elliptic map, which we may take to $E_0$ by an isogeny. In particular the corresponding fiber integral over $S$ is generically nonzero. Indeed the integral on the total space can be computed over the smooth open by fiber integration, and the omitted proper closed strata have measure zero.

Choose separating coordinates $a,b$ on $S$, embedded into $\overline K$ by the generically finite map to the frame. Over $k_0$ take a curve component contributing to the integral, using the corresponding embedding. It maps finitely by $p$ to a component of $\widetilde D$ and has a map $g$ to $E_0$. Replace $g$ by the sum in the elliptic group over the sheets of $p$. It is rational by descent and extends by properness. Its differential is $p_*g^*\eta$ by the addition law. Thus the pairing on that component is unchanged by projection. Extend the map by the origin on the other components, calling the result $g_0$. Finally use
$$
                  f(r)=\sum_{\zeta^6=1}[\zeta]^{-1}g_0(\zeta r).
$$
This is equivariant. Since $\varphi_N/r^5$ transforms by $\zeta$, the pairing with the conjugate differential is multiplied by six, by change of variables. The maps and trace can all be spread over a further finite extension of the base, so these identities on general complex fibers apply to the geometric generic curve. The group permutes components transitively. Hence $f$ is nonconstant on every component, and $A=r^2x$, $B_1=r^3 y$ descend to $k_0K$. Equation (2) proves (1).

## Finding the point by a period

For **fixed** $a,b$ and $N$, (1) is also equivalent to a nonzero algebraic period of
$$
               w_N=[\varphi_N/r^5]\in H^1_{\rm dR}(\widetilde D/k_0).
$$
This means a horizontal functional on the system generated by $w_N$ under **both** Gauss–Manin derivatives, defined over a finite extension of a field of definition finite over $\mathbb C(a,b)$, nonzero on $w_N$. One may use the whole system of the curve. This version needs no prescribed elliptic differential for the search.

Indeed (2) gives such a functional by applying $f_*$ and taking the coefficient along $\eta$ in a constant basis. Conversely apply semisimplicity on a smooth base open to extend the flat functional and global invariant cycles to represent it by a degree-one class on a smooth projective total space $Y$ over the surface after the finite extension. These are the same [fixed-part arguments](cyclic-prym-mark-fiber.md#the-fixed-input-and-its-minimal-operator) as for [algebraic periods over a curve](cyclic-prym-algebraic-periods.md#algebraic-solutions-are-holomorphic-differentials-on-a-finite-cover). Only the $(0,1)$ part pairs. Thus for some $\alpha\in H^{1,0}(Y)$ the pushforward of $\Psi_N\wedge\bar\alpha$ to $S$ gives a nonzero $\theta\in H^{2,0}(S)$, suppressing pullbacks. The pushforward is a closed current of type $(2,0)$ and hence holomorphic. Pairing with $\bar\theta$ gives a nonzero integral on $Y$.

Lift again to a frame cover. Apply the [width argument and elliptic recovery](cyclic-prym-wedge.md#why-the-elliptic-factor-is-forced), with the same $V$, the pullback of $\theta$ and $\bar\gamma_N$ in place of $\bar\gamma_0$. The whole rational image in (5) there is of Hodge type $(0,0)$ after untwisting. Its proof is independent of the particular vector in $V$. Taking an adjoint as there replaces $\alpha$ by an elliptic pullback on this same cover, still pairing with the pullback of the **same surface form**. The summation and projection above now give (1) on the original curve. Thus the period test uses the arithmetic calculation for this specific $X$.

## Three finite sums

For any rational section as in (1), including poles, one has
$$
     \boxed{\quad \ell_N(P)=-3\sum_{u=\infty}
               \operatorname{Res}\frac{B_1\varphi_N}{A\Delta}.\quad}   \tag{3}
$$
Indeed multiply (1) by $d\log u$ and take the residue at infinity. All ramification indices are accounted for by the trace of differentials. There is no requirement that $D$ be rational.

Suppose $\Delta$ is a section of $\mathcal L^6$ on $D$ with reduced zero divisor. Use rational sections $A,B_1$ of $\mathcal L^2,\mathcal L^3$. Then $\varphi_N$ is a regular section of $\omega_D\otimes\mathcal L^5$, by holomorphicity on the cover and local parameter $r$ at a simple zero. At any common regular point over $\Delta=0$ both $A,B_1$ must be units. The contribution there is
$$
                       -3\,\frac{B_1}{A}\frac{\varphi_N}{d\Delta}.
$$
These are all terms when the section is integral. With or without extra poles we can use either of two other finite sums
$$
  \ell_N(P)=3\sum_{A=0}\operatorname{Res}\frac{\varphi_N}{A B_1}
           =-3\sum_{B_1=0}\operatorname{Res}\frac{\varphi_N}{A B_1}.   \tag{4}
$$
For the first take the residue over $u=0$ in place of infinity and use $\Delta=B_1^2-A^3$. For the second use the residue theorem. The differential in (4) has no poles at poles of the section since there both coordinates have poles. All three formulas are invariant under local trivialization.

### A check with poles

Use $D=\mathbb P^1_t$, $\mathcal L=\mathcal O(1)$,
$$
          A=t^2+1,\qquad B_1=2t^3+3t+2,\qquad\Delta=B_1^2-A^3.
$$
For $\varphi=t^j\,dt$, $0\le j\le3$, the vector of traces is $(-3,6,3,-6)/5$ by (3) or (4). In particular $B_1\,dA-2A\,dB_1/3=(4t-2)\,dt$ gives 6, as it should since the corresponding one-form upstairs is $f^*\eta$ and $\deg f=6$.

For $2P$ the coordinates are $U/(2B_1)^2,V_0/(2B_1)^3$ with
$$
 U=9A^4-8A B_1^2,\qquad V_0=3A^2(4A B_1^2-U)-8B_1^4 .
$$
At the discriminant zeros the ratio of the new coordinates in (3) is $B_1/(2A)$. The three new poles at $B_1=0$ supply $3/2$ times the original answer. Thus the complete trace doubles. The script checks this for each basis vector, the cubic identity and the ordinary trace at four finite values of $u$ by exact polynomial remainders. This example verifies the mechanism separately from $X$.

## The leading terms on the fixed discriminant surface

Normalize the spatial line as $h=P+qd$, $P_v=1$ in spatial order $(u,v,x,y,w)$, using $u$ here for a spatial coordinate. Take
$$
                Z=s+q^2+q^3,\qquad \Delta=-s(4+27s).
$$
Use $s,a=d_y,b=d_w$ as local parameters. The seven coefficients of $Z^2+ZL(h)+M(h)$ must vanish. The chart is valid at the lift below. For the binary changes this also follows directly at $s=0$. The cubic has two distinct roots of multiplicities two and one, so its orbit has dimension three. The infinitesimal stabilizer rescales the column at the double root nontrivially, and the normalization $P_v=1$ removes that freedom. The parameter $s$ is transverse by the discriminant derivative.

Use $C=2Z+L(h)$, $F_i=ZL_i+M_i$ and $N=T H(h,Z)$ as in the [compact calculation](cyclic-prym-critical-marks.md#a-trace-formula-for-the-26-inputs). Assume $C$ has degree three, separable and disjoint from $Z$, with $F_i$ invertible at the zeros of $Z C$. The coefficient of $d_N$ in $d\Delta\wedge da\wedge db$, at $s=0$, is up to a common nonzero constant
$$
       \boxed{\quad
        \sum_{q C=0}\operatorname{Res}
        \frac{H(h,Z)\det[h,e_i,d,h_a,h_b]}{q C F_i}\,dq .\quad}        \tag{5}
$$
It is the coefficient needed for a transverse intersection in (3). A change of base coordinates uses the corresponding volume factor.

### Motion of the frame

For $s\ne0$ change the fixed framed parameter to $q$. Its velocity at fixed framed direction is a projective vector field $\zeta_s(q)\partial_q$. It is determined by $1+\zeta_s Z'=0\bmod Z$, giving
$$
            \zeta_s=\frac{2q^2+9qs+2q+3s}{s(27s+4)}.
$$
Thus the column for $s$ is $h_s+d\zeta_s$, up to radial terms killed by the first column. There is no such velocity for $a,b$. In the compact residue formula for $\Psi_N$ the invariant differential supplies the factor $r$. More explicitly if the framed column is $\lambda h(q)$ and the framed parameter is $t$, the factors of $\lambda$ from $H$, the determinant and $Z C F_i$ have exponents $5,4,-11$. Then $\lambda^{-2}dt/dq$ is proportional to $r$.

Multiplying by $r^5$ leaves the factor $\Delta$. The sum over $Z C=0$ is regular as a functional on numerators, even at the double root. Reduce modulo $Z C$ using the inverse of $F_i$ and extract the coefficient in degree five divided by the leading coefficient of $Z C$. Consequently the ordinary $h_s$ term disappears. The velocity term gives $\Delta\zeta_s\to-2q(q+1)$, cancelling all but $q$ in $Z$. Dividing by the unit $\Delta'(0)$ gives (5) with the allowed constant. This is a leading coefficient of a twisted three-form. It does not assert that the normalized family of singular cubics has a nonzero ordinary cylinder map.

For $N=T C Q_2$ with $Q_2=uw,vx,vy$, only the residue at zero remains. It is $Q_2(P)$ times the common factor $\det[P,d,h_s(0),P_a,P_b]/C(0)$. Indeed the spatial gradient at zero annihilates $P,d,P_a,P_b$ and pairs to $-C(0)$ with $h_s(0)$.

### Lift and rank

At $s=0$ use the following point modulo 19
$$
                P=(2,1,3,5,16),\qquad d=(8,4,16,17,3).
$$
For the seven equations evaluated at $0,\ldots,6$ the Jacobian determinant in $(P_u,P_x,P_y,P_w,d_u,d_v,d_x)$ is 16. The spatial evaluation determinant $\det[P,d,h_s(0),P_a,P_b]$ is 8. Thus the component dominates the spatial space, and hence the irreducible weighted fourfold by finiteness of its projection. It belongs to the distinguished [degree-120 incidence](cyclic-prym-frame-mark.md#degree) by uniqueness of the component dominating the general endpoint. Also $C=14+9q^2+14q^3$ and all five spatial indices work.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_surface_trace.py
~~~

Use Python 3.10 or later with NumPy and python-flint 0.9, including the adjacent [jet routines](cyclic_prym_critical_marks.py). Expect

~~~text
Evaluation 8
Jacobian and cubic 16 14*x^3 + 9*x^2 + 14
Ranks [1, 3, 6, 10, 15, 21, 26, 26]
Omitted columns and determinant [26, 27] 9
Example [-3/5, 6/5, 3/5, -6/5]
~~~

The replay solves the seven equations to order eight on $s=0$. It writes the numerator of (5) as $A_0 F_i+B_0 q C$ with degree limits $3,4$ on $A_0,B_0$, by evaluation at $0,\ldots,8$. This suffices in degree eight since the determinant has degree at most two after dropping $qd$ from its first column. The residue is $[q^3]A_0/[q^3]C$. The five calculations agree through degree seven, as do the three separate quadratic checks above. Use rows in lexicographic box order and Taylor columns in increasing total degree then increasing first exponent. The first 26 columns through degree six have determinant 9.

Lift the seven dependent entries at $s=0$ with the stated integer values of the two free entries. The solution is algebraic by isolation and the nonzero Jacobian gives the lift. All jet and reduction systems have unit determinant, so the displayed minor proves independence in characteristic zero. This rank concerns **local coefficients**. A solution must still supply a family and a nonzero **total** trace, e.g. by (3) or (4). One strategy is to construct a family on which the divisors in (4) split, with a relation between the sheets that preserves an identifiable contribution after the sum.
