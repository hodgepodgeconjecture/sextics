# A two-variable construction using the Jacobian ring of a threefold

**Reduction for review at the fixed coefficient.** The [moving lines](cyclic-prym-wave-lines.md) detect the entire rank-41 system in one character of a family of threefolds. This gives a sufficient test for the full [equation (8)](cyclic-prym-wave.md#the-moving-term) in **two** independent variables. A closed pair in this test has 56 scalar entries with 13 algebraic and 28 first-order equations. The equations use polynomial division and differentiation. We construct one closed pair from the common surface at infinity. It produces the prescribed target with a specific one-form multiplier. That multiplier still fails closedness.

Even allowing arbitrary poles, the test captures exactly the wedge constructions in which the one-forms come from finite covers of the parameter surface. We do not know if this restriction loses solutions. No protected certificate is asserted. The [replay](cyclic_prym_wave_jacobian.py) verifies the ranks and sample calculations. Prepared with OpenAI Codex assistance.

## The test

Use $k=5/7$, $w=z^2-4$, $D=w-4ak^2$, and take $K=\overline{\mathbb C(z,A)}$ with
$$
 A=ak^2w/D,\quad a=\frac{Aw}{k^2(w+4A)},\quad
 \theta^6=a^4(1+4a)^5D^3,\quad h=1+2k/w,\quad u=k^2/w.
$$
Here $h,u$ are local abbreviations. In weights $(1,1,1,2)$ on $(x,t,y,R)$ put
$$
 q=x^6+t^6+y^6-zR^3+kR^2xy+ktRy^3+ux^2t^2y^2+Ay^2(R+hxt)^2 .
$$
Thus $q$ at $y=1$ is $Q/D$ in the notation of the [line construction](cyclic-prym-wave-lines.md#the-seven-equations). Write $q_i$ for the four spatial derivatives and $J=K[x,t,y,R]/(q_i)$. Subscripts $z,A$ always take the other base coordinate fixed.

For each [negative label](cyclic-prym-wave-targets.md#the-26-right-sides) take $P_N$ to be $\dot Q_N/D$ from that table with its $u$ replaced by $t$, homogenized to weight 5 using $y$. In $J_5$ use the 26 targets
$$
                        S_N=\frac{\partial_A a}{\theta}P_N .
$$
Seek pairs $T=P\,dz+Q\,dA$ with weight-five entries. Require
$$
            Qq_z-Pq_A=\sum_i U_i q_i,\qquad
            \mathcal D T=[\partial_z Q-\partial_A P-\sum_i\partial_i U_i]\in J_5 .
                                                                    \tag{1}
$$
Use homogeneous $U_i$ of weight $5+\operatorname{wt}(i)$. Call $T$ closed if (1) holds and $\mathcal D T=0$. The test asks for finitely many closed pairs $T_j$, closed ordinary one-forms $\lambda_j=l_j\,dz+m_j\,dA$ over $K$, and one further pair $T_0$ satisfying (1), such that
$$
       \boxed{\qquad
          \sum_N c_N S_N=\mathcal D T_0+\sum_j [l_j Q_j-m_j P_j]
          \quad\text{in } J_5,\qquad
          (c_N)\in\mathbb C^{26}\setminus\{0\} .\qquad}             \tag{2}
$$
One may even require $T_0=0$ if free to change the other data. The targets are independent over the constants modulo all $\mathcal D T_0$. Their span over $K$ in $J_5$ has dimension 20. The six labels with $l=4$ or $i-r=3$ in the table have entries already in the span of the other twenty, by expanding the two terms in each. The lower bound is checked below.

## A closed pair and the prescribed scalar

Take $Z^3=z$. The following construction works universally when the leading equation at $y=0$ is fixed in the coordinates $x,t,ZR$. Take
$$
             T_*=\frac Z y\left(
                   (q_z-\tfrac{R}{3z}q_R)\,dz+q_A\,dA\right) .       \tag{3}
$$
Indeed the numerators vanish at $y=0$. In (1) use only $U_R=RQ_*/(3z)$. The two identities are polynomial equalities before reduction, since $\partial_z Z=Z/(3z)$. Equivalently, keep $ZR$ fixed in differentiating the defining polynomial, and include the Jacobian $Z$. This gives a closed pair also for arbitrary lower coefficients depending on the two parameters.

For the [nine-term label](cyclic-prym-wave-lines.md#one-moving-point-for-the-prescribed-scalar) representing $-M/25$ in the wave calculation, put $v=-3z\partial_z-6(a+1/k^2)\partial_a$ in coordinates $z,a$. The identity $\dot q=vq+R q_R$ on $y=1$ gives
$$
 S_{N_9}\,dz\wedge dA=\lambda_*\wedge T_*,\qquad
 \lambda_*=-\frac{\iota_v(dz\wedge da)}{Z\theta}.
$$
It also gives a precise defect,
$$
 d\lambda_*=-\frac{400a^2+1739a+196}{25a(1+4a)}
                        \frac{dz\wedge da}{Z\theta}\ne0 .           \tag{4}
$$
Thus constructing the vector-valued closed input alone does not finish (2). Geometrically the surface $B^3+(ZR)^3=x^6+t^6$ at infinity gives the two-form $ds\wedge d(Zr_2)/b_2^2$ on the lines. Below, the relative component of this two-form is precisely the image of (3) up to a constant. This explains why differentiating the line at infinity yields the same defect.

## A flat system giving (1)

Use the ordinary sextic threefold
$$
         F=V^6-q(x,t,y,U^2)=0\qquad\text{in }\mathbb P^4
$$
and take sign invariants in both $U,V$. It is generically smooth, as one sees at $z=a=1$ by reduction modulo 5 to a diagonal sextic. This smoothness check concerns $F$ alone. Use smooth projective families over a sufficiently small open, making finite base changes as needed.

Take $\mathcal V$ in $H^3(1)$ with eigenvalue $\omega$ under $V\mapsto\zeta V$, $\zeta$ primitive of order six and $\omega=\zeta^2$. We give Hodge indices after the Tate twist. By the [Griffiths description](../../docs/01-certificates.md), the sign invariants have no untwisted $(3,0)$, since the numerator of degree one would have to be odd in both $U,V$. In the numerator put $R=U^2,B=V^2$ and include the common factor $4UV$. The four graded pieces for the two characters are
$$
\begin{array}{c|cc}
 & (1,0) & (0,1)\\ \hline
 \omega & J_5 & J_{11}\\
 \omega^{-1}& B J_3 & B J_9 .
\end{array}
$$
Indeed the powers $V,V^3$ survive $V^5=0$ and the $U$ derivative gives the $q_R$ relation after extracting the odd factor. The spatial partials of $q$ are a regular sequence by smoothness upstairs, so the Hilbert series is $(1-t^5)^3(1-t^4)/((1-t)^3(1-t^2))$. In order the dimensions are $28,13,13,28$. Denote the holomorphic subspace of $\mathcal V$ by $\mathcal H$.

For $P\in J_5$ use the double-pole representative $4UVP/F^2$ with projective volume. Differentiation in a base direction $b$ gives its numerator derivative and the triple-pole term $4UV\cdot 2P q_b/F^3$. If $Pq_b=\sum U_i q_i$, this latter term reduces to the negative spatial divergence at pole two. For $R$ this uses $F_U=-2U q_R$ and $\partial_U U_R=2U\partial_R U_R$ for the polynomial coefficient $U_R$ evaluated at $R=U^2$. The same reduction applies to differences of products. Consequently (1) is exactly the condition $\nabla T\in\mathcal H\,dz\wedge dA$ and the formula for its coefficient. It is independent of representatives and lifts.

The two maps out of $\mathcal H$ modulo $\mathcal H$ are, up to the common factor two, multiplication by $q_z,q_A$ into $J_{11}$. Their **joint map is onto** by the rank computation below. Thus for any $\mathcal V$-valued one-form $\tau$, subtracting $\nabla f$ for a suitable $f\in\mathcal H$ puts both entries in $\mathcal H$. This solves just a linear system over $K$ and leaves $\nabla\tau$ unchanged. In a product with closed $\lambda$ it changes the result by a connection boundary. Thus (2) tests the image of
$$
       H^1(K)\otimes H^1(K,\mathcal V)\longrightarrow H^2(K,\mathcal V)
$$
on the indicated targets. Here we use Kähler differentials over $\mathbb C$ and the flat connection complex, without growth conditions. Only the small graded pieces and (1) are needed even when allowing general meromorphic inputs.

## Why the cylinder is injective

Let $L$ be the smooth projective line-parameter curve at the geometric generic point of the $(z,A)$-surface, on either [seed component](cyclic-prym-wave-lines.md#two-seeds). Use the component defined by the germ if a further base change separates components. The lines have $y=1$, $x=st+c$, $R=r(t)$, $B=b(t)$, with $b^3=q$. Pull the lines back to $U^2=r,V^2=b$. Closing the incidence and dividing its trace by four gives a flat Hodge map
$$
          \Gamma\colon H^3(F)(1)^{\rm signs}\longrightarrow H^1(L).
$$
We mean cohomology of the zero locus of $F$. One can resolve the closed incidence and shrink the base for the families. On the generic open the two quadratics have simple disjoint zeros away from infinity, and $q_R$ is a unit at the zeros of $b$. The replay checks these conditions at the seeds or their slope germs. This also identifies the calculation on the open with the proper correspondence by restriction.

Up to a common nonzero constant the holomorphic image of a weight-five numerator $P$ is
$$
  ds\ \sum_{b=0}\operatorname{Res}
             \frac{(t+c_s)P(st+c,t,1,r,b)}{3b^2 q_R(r)}\,dt .       \tag{5}
$$
Here we allow $P$ to include $B$ times a weight-three polynomial for the second character. In the [double-pole Čech formula](cyclic-prym-boundary.md#a-nonzero-top-form-calculation), use the normal lifts in $V$ off $b=0$ and in $U$ near those points. Their contraction with $4UV$ gives the denominator $3b^2 q_R$ up to sign. The other determinant is $t+c_s$ from $x,t$. The $V$ lift applies also at infinity since $b_2\ne0$. Taking residues on the lifted lines multiplies the sum by four, including the ramification indices. This gives (5) with a single normalization for all labels.

Solve the [line variation](cyclic-prym-wave-lines.md#the-seven-equations) with right hand side $-P(st+c,t,1,r,b)$. Modulo differentials regular at $b=0$ the integrand becomes $(- (t+c_s)\dot r+\dot c\, r_s)dt/(3b^2)$ by the slope equation. Hence (5) is $-\dot r_2\,ds/(3b_2^2)$. This proves
$$
         dz\wedge dA\wedge\Gamma(S_N)=\mathrm{const}\,\Omega_N        \tag{6}
$$
using the holomorphic relative representative. For (3) the velocities of $r_2$ are $Z(\partial_z r_2+r_2/(3z))$ and $Z\partial_A r_2$ by the same implicit equations, giving the asserted surface interpretation.

There is a short rank proof without a global description of $L$. Solve for all line coefficients as series in the increment of $s$ through order 40, using the invertible constant Jacobian. For every monomial in the two rows of the holomorphic column, compute $-\dot r_2$ as a series. The first 28 and first 13 coefficients respectively have ranks 28 and 13, at both primes 13 and 19. The factor $3b_2^2$ is a unit. These minors are regular in the étale germs, so they remain nonzero in characteristic zero and on the generic component. In fact the replay checks rank 41 on the combined list through order 40, at both primes. This avoids assuming that rotation of $b$ preserves a chosen component. Conjugation then gives injectivity on the full sign-invariant space.

## Passing between the tests

A solution of (2) gives a [wedge construction](cyclic-prym-wedge.md#a-field-equation) on the threefold of lines. In fact apply $\Gamma$ and use the relative function field of $L/K$. Represent the two entries of a closed pair by relative one-forms $\alpha,\beta$, lifting them using a separating coordinate $s$. The relative classes are holomorphic. Since the pair is closed, $\partial_z\beta-\partial_A\alpha=d_s H$ for a rational function $H$ on the curve. Indeed the two lifts fixing $s$ compute the de Rham connection after passing to the function field, where zero class means an exact differential. Now
$$
                 dz\wedge\alpha+dA\wedge\beta-H\,dz\wedge dA
$$
is closed. The same calculation with a pair giving $\mathcal D T_0$ realizes its contribution to the top form as an exact differential. Changes by relative exacts in (6) also give absolute exacts. This proves sufficiency by the [product and converse](cyclic-prym-wave-lines.md#the-product-and-the-converse). In particular no nonzero constant combination of the targets is a connection boundary, because the $\Omega_N$ are independent compact holomorphic top forms, still independent on any finite cover and in field cohomology.

Conversely, suppose a nonzero combination of the $\Omega_N$ has the wedge expression modulo exacts over a finite cover, with all one-forms coming from a finite cover of the parameter surface. One can use a common smooth projective surface $S$ and a smooth projective threefold $Y$ dominating the given line family after base change, with a morphism to $S$. Choose compatible dense opens where all forms and primitives are regular. Apply the [bottom weight argument](cyclic-prym-wedge.md#necessity-and-arbitrary-poles) to the cup map from degree one on the surface open and degree two on the threefold open. Strictness and type $(3,0)$ give an equality of forms with holomorphic one-forms on $S$ and holomorphic two-forms on $Y$. This works because both open cohomologies have weights bounded below by their degrees and the bottom weights come from the projective models. Restriction is injective on holomorphic top forms.

Take the component with one relative differential in each two-form. Its relative cohomology gives a closed pair by exterior differentiation. Take normalized trace on the generic curves to $L$ and project to $\mathcal V$ by a flat filtered left inverse to $\Gamma$ followed by the character projector. Such an inverse exists over the algebraic field. Use the adjoint for the cohomological polarizations and invert $\Gamma^\dagger\Gamma$, which is nonsingular by injectivity and positivity on Hodge components. These operations are algebraic in de Rham cohomology by cup product, trace and linear algebra. Thus both entries lie in $\mathcal H$, and the traced equality gives (2) with $T_0=0$. This proves the restricted equivalence. A one-form on a cover of the full threefold need not descend from the surface.

## Ranks and the fixed part

The replay uses $p=1009$ at $(z,a)=(8,1),(3,4)$ with derivatives in $z,A$. It takes monomial complements by row reduction in degrees $5,11,3,9$. The gradient ranks achieve the characteristic-zero Hilbert dimensions above, so these bases, reduction and lifts by independent gradient multiples specialize with unit denominators. The ranks in degree five are $13,13,26$ for multiplication by $q_z,q_A$ and their joint map. For degree three they are $13,13,13$. All are maximal, as is the rank 20 of the targets.

There is a useful distinction between a closed pair and a flat holomorphic section. If $f$ were such a section in $\mathcal H$, then $f q_b=\sum_i L_{b,i}q_i$ for both base derivatives, and $\partial_b f=\operatorname{div} L_b$ in $J_5$. Differentiate the product identity. Necessary conditions in $J_{11}$ are
$$
       (\operatorname{div} L_b)q_c+f q_{bc}-\sum_i L_{c,i}\partial_i q_b=0 .
$$
They can be evaluated on the two-dimensional joint kernel using the indicated algebraic lifts. The $zz$ condition alone has rank two, with first minor 782 and 471 respectively in the replay bases. The full rank and kernel bases lift on the same open by the preceding rank argument. The conjugate character has zero kernel already. Consequently no nonzero flat section staying holomorphic exists even locally on the general open. In particular no constant weight-one part can supply one after a finite base change. This leaves the closed pairs of (1), including (3).

## Verification and open step

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The arguments from residues, filtered cohomology and comparison require mathematical review. The outstanding construction is a closed scalar multiplier together with suitable closed pairs, allowing sums or the boundary in (2). The square direction $q_A=y^2(R+hxt)^2$ gives a pencil in which to look for additional pairs.
