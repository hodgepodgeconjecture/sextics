# A smooth frame chart over five and a primitive in its completion

**Result for review.** At five the naively normalized [fixed cubic frame](cyclic-prym-frame-product.md#a-normalized-frame) has no special points. Rescaling the frame gives a smooth chart whose special fiber is built from **a surface of lines and a torus**. On this chart the protected three-form $\Omega$ divided by $\pi^5$, where $\pi^6=5$, is regular with nonzero reduction. The reduction is exact by contraction with the torus field. In fact $\Omega$ is exact in the continuous de Rham complex of the completed chart after inverting five.

The algebraic class is **nonzero even over the algebraic closure of the frame field**, by the [compact form argument](cyclic-prym-wedge.md#necessity-and-arbitrary-poles). This example distinguishes a local primitive from an algebraic solution of the [wedge equation](cyclic-prym-wedge.md#a-field-equation). The torus action reduces the dimension of the parameter space to study here. A [different chart](cyclic-prym-frame-surface.md) gives an elliptic point moving over another surface of lines. It does not solve the protected instance.

## The divided equations

Write the fixed equation as
$$
     F=T^6+\tfrac57 L_* T^3+P,\qquad
     P=\sum_{\mathbf x} x_i^6+\tfrac57 M_*,
$$
in the [original notation](cyclic-prym-line.md), with $\mathbf x=(u,v,x,y,w)$. Use the integers of a finite extension of $\mathbb Q_5$ containing $\pi$, the cube roots of unity and a cube root of 9. We may work over a further finite extension. Write $e=\pi^3$ and use the binary cubic $Z=9(U^3+V^3)$.

For any spatial line in the special fiber, the polynomial $\sum x_i^6$ on that line has only positions $0,1,5,6$, numbering by the exponent of $V$. It cannot equal $-Z^2$. More generally any nonzero cubic whose square has this property in characteristic five must be a cube of a linear form over an algebraic closure. Indeed both partials of the square are fifth powers of linear forms, and the cubic divides both. At least one partial is nonzero.

In the generic frame put $g=\pi h=aU+bV$ in the five spatial rows. Use the seven coefficients of
$$
         G=P(g)+5Z^2+\tfrac{5e}{7}Z L_*(g),
$$
**dividing positions $2,3,4$ by five**. These are integral equations by the binomial coefficients. The generic fiber is unchanged, since the undivided expression is $5F$ on the evaluation with $T^3=Z$. In projective coordinates that evaluation can now be written as
$$
           (\mathbf x,T)=(g,\pi\sqrt[3]{9}\,W),\qquad W^3=U^3+V^3.    \tag{1}
$$
Where $a,b$ are independent this is a morphism over the valuation ring. Its entire special image lies in $T=0$.

The first, second and last two divided equations, meaning positions $0,1,5,6$ without scaling, reduce to
$$
            a^{[5]}\cdot a=a^{[5]}\cdot b=b^{[5]}\cdot a=b^{[5]}\cdot b=0 .
$$
Here $[5]$ means entrywise fifth power. Thus the plane they span is a point of the surface of projective lines on the spatial Fermat sextic in $\mathbb P^4$. This surface in $\mathrm{Gr}(2,5)$ is smooth of dimension two. Indeed variations of each of $a,b$ modulo the plane have two independently prescribed pairings with $a^{[5]},b^{[5]}$.

For a binary sextic $J$ put, in characteristic five,
$$
             \Phi(J)=J_2 U^2+\tfrac12 J_3 UV+J_4 V^2 .
$$
Under a change of variables it transforms by substitution and the square of the determinant, as the replay checks on the seven monomials. For a binary cubic $A U^3+B U^2 V+C UV^2+D V^3$ the negative of $\Phi$ of its square equals
$$
                    (3AC-B^2)U^2+(9AD-BC)UV+(3BD-C^2)V^2 ,
$$
one fourth the Hessian determinant. So the remaining equations are
$$
                  \Phi(P(g)/5)=729UV .                               \tag{2}
$$
Only the three integral middle coefficients are used on the left. On an isotropic plane this expression is covariant under basis change. Lift the plane to characteristic zero. All seven coefficients of $P(g)$ are divisible by five for lifts over an unramified ring, and after division the three used here are independent of the chosen lifts. This verifies covariance on geometric points and hence on the smooth frame space.

Consequently above any plane with nondegenerate quadratic, solutions over an algebraic closure are a torsor under the stabilizer of the target in (2). This consists of diagonal changes $(\lambda,\mu)$ with $(\lambda\mu)^3=1$ and their products with the exchange of the two columns. In particular there are six copies of a one-dimensional torus in each such fiber. The three middle equations are transverse along the change-of-basis directions, by the two shears and a scaling with nonzero derivative of the cube. This describes the open special chart, without any assertion that it accounts for all the boundary of the original frame.

## A normalized volume identity

Set $U=1,V=t$, write $C=2Z+e L_*(g)/7$ and let $Q_i=\partial G/\partial g_i$ be the five spatial partials, taking $Z$ fixed. Define $\widehat Q_i$ by dividing positions $1,2,3,4$ of the quintic $Q_i$ by five and leaving $0,5$ unchanged. Again all these coefficients are integral. Use ascending coefficient columns in
$$
        \mathcal D=\det[\,t C,\widehat Q_1,\ldots,\widehat Q_5\,] .
$$
Let $\mu$ be the three-form defined by the seven differentials of the divided equations followed by $\mu$ giving the ten coordinate volume $da\,db$, in that order. In this notation
$$
 \boxed{\qquad
       \pi^{-5}\Omega=-729\,(a_v b_x+b_v a_x)\,\mathcal D\,\mu .
        \qquad}                                                       \tag{3}
$$

To check the sign, take three tangent columns and use their $a$-parts $w_1,w_2,w_3$. Precede the tangent columns by the seven columns
$$
                 (a,0),\quad (b,0),\quad (0,e_i)\quad(1\le i\le5)
$$
using the standard spatial basis. The ten-column determinant equals $-\det[a,b,w_1,w_2,w_3]$. By the chain rule and Euler identity on $G=0$ the undivided Jacobian on those seven columns has polynomial columns
$$
                  -135 C,\qquad -135t^2 C,\qquad t Q_i .
$$
Take the determinant by the constant row and then lower the remaining positions by one. Division of the three rows of the original equations contributes $5^{-3}$. Passing from the $Q_i$ to $\widehat Q_i$ extracts exactly $5^3$ in the six-row determinant, because the first column $tC$ uses only positions $1$ to $4$. The divided Jacobian on the seven columns thus has determinant $135^2 C(0)\mathcal D$.

In the [frame volume formula](cyclic-prym-frame-product.md#a-normalized-frame) at $t=0$, the five columns in the spatial determinant for $h$ cost $\pi^{-5}$ and the coefficient of $vx$ costs $\pi^{-2}$. The divisor in that formula is $C(0)$. Since $135^2=729\pi^{12}$ this proves (3).

### A point on the selected component

Use the special frame
$$
                  a=(0,1,2,2,1),\qquad b=(4,2,2,0,4).
$$
The [replay](cyclic_prym_frame_five.py) gives all seven zeros, first seven-column minor 4, middle coefficient of $vx$ equal to 1 and $\mathcal D=4$ modulo five. Thus the right side of (3) has coefficient 4. This point lifts on the smooth locus. The program also lifts it modulo $5^4$ with $e^2=5$, checking both determinants before and after division.

The characteristic-zero component through this lift is the one used for the protected test. Indeed $v,y$ are independent on the line, and the determinant with the two line columns and the three moving columns is nonzero at the general parameter by (3). By the frame identity it is nonzero also at the endpoint $y=0$ wherever $C$ is nonzero there. This last condition holds near the displayed point, where $y=0$ selects the second column on reduction and $2Z(0,1)$ is a unit. The change of endpoint with the frame only adds line columns to the moving columns, up to the projective normalization. Therefore the spatial endpoint map has full differential rank three into the spatial hyperplane $y=0$. The extra weighted coordinate gives the finite double cover of that hyperplane. Thus the weighted lines dominate the endpoint threefold and belong to the [unique dominating incidence component](incidence-irreducibility.md#irreducibility-of-the-degree-120-incidence-field). The [connected frame torsor](frame-cover-connectivity.md) then gives the assertion. We may work on a smooth affine open of the chart containing the displayed point, with the indicated minors invertible.

## Exactness on the special torus

The rescaling $a\mapsto\lambda a,\ b\mapsto\lambda^{-1}b$ preserves the special equations and $\mu$. Indeed the seven row weights are $6-2j$, $0\le j\le6$, with zero sum, and the ten coordinate weights also sum to zero. The middle coefficient of $vx$ has weight zero. In (3) the quintic rows modulo the maximal ideal have weights $5-2j$ for $0\le j\le5$, even after the divisions. The terms in $e$ disappear. The other column is $18(t+t^4)$.

Expanding by that column gives two weights $-3,3$, with the two determinant terms equal to $3,1$ respectively at the displayed point. For either part $\alpha_k$ of the reduced form of weight $k$, the torus vector field $D=a\partial_a-b\partial_b$ gives
$$
                    d\left(k^{-1}\iota_D\alpha_k\right)=\alpha_k,
$$
by Cartan's formula since the form has top degree and $k$ is a unit. This gives a primitive on the smooth open in characteristic five.

## Exactness after completion

Let $\mathcal B$ be a smooth affine open as above. Complete the relative algebraic de Rham complex of $\mathcal B$ term by term in the valuation topology and then invert five. The differential is the continuous differential. **In this complex $\Omega$ has a primitive.** We give the comparison details because equality of the reductions alone would not prove this.

Use the smooth integral fourfold and its smooth divisor $R=(T=0)$, both smooth by reduction to Fermat. On the formal neighborhood of $R$ the rotation of $T$ acts trivially on the following complex in cohomology. Work on spatial affine coordinate charts where one spatial partial is a unit, using $s=T/x_i$ for a nonzero spatial coordinate $x_i$. One can use a partial in a different spatial coordinate, by the Euler identity on $R$. Work on intersections as well. Complete along the uniformizer and $s$. Locally the resulting ring is a power series ring in $s$ over the valuation completion of the chart on $R$. Indeed hold the other free spatial coordinates fixed and solve for the remaining coordinate using the invertible partial. This gives mutually inverse expansions by uniqueness of the implicit solution. The continuous forms likewise split into forms along $R$ and their products with $ds$.

In these series allow coefficients after inverting five with denominator valuations at position $j$ bounded above by $c(1+\log(j+2))$ for some constant $c$ depending on the series. More explicitly, the coefficient belongs to the integral completed module times the inverse uniformizer to at most that many powers, rounded up. This bound is preserved under changes between the indicated integral coordinates. In fact $s$ changes by a unit factor, and a coefficient in the new position $j$ uses only input positions at most $j$ with integral changes, also for differentials. The complex is closed under exterior differentiation and multiplication, increasing $c$ if necessary. It receives the restrictions of algebraic forms on the generic charts. Integration in the normal variable on the $ds$ terms, with constant term zero, stays in the complex since dividing by $j+1$ costs at most logarithmic valuation. It is the de Rham homotopy between the identity and the constant extension of restriction to $R$. Thus restriction is a quasi-isomorphism on every intersection. By the finite Čech double complex this is true on the cover. Rotation fixes $R$ and commutes with restriction, proving the assertion about its action.

Now (1) evaluates any such series in the valuation completion after inverting five, since the normal coordinate is a multiple of $\pi$ wherever its spatial denominator is a unit. These opens cover the special source. The logarithmic denominator bound guarantees convergence, including after differentiation. The algebraic pullback on cohomology therefore factors through the preceding complex when mapped into completed cohomology. Explicitly, cover the target by the chosen opens together with the complement of $R$. The latter has empty preimage on the special source and can be omitted on its completion, since the pullback of $T$ in a spatial trivialization is divisible by $\pi$. Refine the pullback cover by affine opens. Ordinary Čech representatives restrict and evaluate compatibly on this refinement. The completed Čech complexes are independent of affine refinement by affine acyclicity modulo each power of the uniformizer and passage to the inverse limit. For each sheaf of forms the affine sections reduce surjectively to the preceding level, including the global sections over an affine being refined, so the exact augmented complexes stay exact in the limit.

Consequently the nontrivial rotation class $\gamma_0=[T(2T^3+L)vx]_X$ pulls back to zero on the completed product. In the generic product its pullback is the class of $\Omega$ times a nonzero class of $H^1(E)$ by the [compact frame trace](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic). This identity holds over the coefficient field after extension by comparison, using for the elliptic class the algebraic line of eigenvalue $\omega^{-1}$. The chart is an open of a smooth model of the selected component, and evaluation is regular on the whole elliptic factor there.

For clarity, the elliptic factor can still be extracted on the completed product. Cup with the holomorphic differential $\eta$ and take the trace along $E$. Use the two affine elliptic opens complementary to two sections with distinct reductions, for instance two distinct branch points. On their intersection the degree-two Čech de Rham term is a one-form. Taking its residue at the first omitted point kills exact derivatives and the restrictions from both opens by the residue theorem. It gives the usual nonzero trace up to sign, since a differential with residues $1,-1$ exists there. The residue functional on integral sections is integral by the Laurent expansion in a local parameter along the section. It extends continuously to the completed tensor product with the affine base forms. This construction is a chain map with the degree shift two, using the total complex signs. Applied to the product class it gives a nonzero scalar times $\Omega$, since the opposite elliptic lines pair perfectly. This proves the claimed exactness.

No denominator or degree bound for a rational primitive follows. Indeed such a primitive on any finite algebraic extension of the characteristic-zero frame field would contradict nonvanishing of the compact holomorphic top form. The completed and field complexes in this argument are different.

## Replay

From the repository root with SymPy and PyYAML run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_frame_five.py
~~~

The finite identities, special point and lift are checked exactly. The geometric and completion arguments require mathematical review. Prepared with OpenAI Codex assistance.
