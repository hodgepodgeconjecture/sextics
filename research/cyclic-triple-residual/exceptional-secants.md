# Which exceptional secants can carry the protected trace?

Continue with the coordinates and notation of [the secant calculation](double-lines-and-secants.md). All assertions below concern the trace at a specified embedded conic. In particular a second-order obstruction at one point does not rule out higher-contact branches or conics elsewhere.

## The next obstruction on the ordinary chart

Write the endpoints on the chart $s=1$ as $(x,b),(y,c)$, with distinct slopes $x,y$, distinct cubes and both $f_1$-values nonzero. Suppose both selected roots of the chord sextic $f$ are simple. Write $g=(u-x)(u-y)$, $H=f/g$, and normalize the linear form $\ell$ by $f_1\ell=H\pmod g$. The first necessary condition is $f_1\ell=H\pmod{g^2}$. It makes the $z^2$ coefficient of the first complementary quartic correction vanish on both branches.

For a binary polynomial $N$ dehomogenized at $s=1$, let $L=(N/H)\bmod g$ of degree at most one and $M(N)=(N-HL)/g$. The $z$ coefficient of the first complementary correction modulo $g$ is
$$
 W_0 M(6B^5)+kr\alpha M(B^2\ell).
$$
Here $W_0$ is the $z$ coefficient of the $b$ motion, and the $a$ motion is $\alpha\ell$. The $z^2$ coefficient of the quadratic correction is $kr\alpha$. Multiplying the first factor corrections therefore contributes a nonzero common scalar times $\alpha(W_0M(6B^5)+kr\alpha M(B^2\ell))$ at $z^3$. The ambient second variation has $z$-degree at most two. At $z^3$ the only linear correction modulo $g$ is a multiple of $f_1$ from a second-order $a$ motion. On a plane with nonzero trace the two functionals $W_0,\alpha$ are independent. The coefficients of $W_0\alpha,\alpha^2$ must therefore **both** vanish in the quotient by the span of $f_1$ modulo $g$. This gives two directly computable scalar tests.

Across the 79 primes between 13 and 997 congruent to one modulo four with good coupling, 11,280,383 unordered rational endpoint pairs meet these ordinary hypotheses. They are counted before choosing a vertex $r$. Exactly 110 satisfy the first condition, 38 of these pass the mixed test, and none passes the square term. The replay independently uses polynomial division for every exception. It also differentiates the two endpoint equations and the two first-condition equations in all four coordinates. The four-by-four Jacobian is invertible at 108 of the 110 records. Hensel lifting at an invertible Jacobian of this square system yields an isolated algebraic characteristic-zero solution, and every failing next coefficient that is a unit persists there. At the single prime 349 this supplies **at least 18 distinct unordered characteristic-zero secants** meeting the first condition and failing the next one. Reductions from different primes are not added. The scan does not establish emptiness of the entire exceptional locus over the complex numbers.

## Chords where a direct characteristic-zero calculation is possible

For a horizontal chord $B=c$ or a chord through the affine origin $B=e u$, take an ordinary pair with nonzero slopes $x,y$ and put $T=u/x$, $\rho=y/x$. Up to a scalar the quartic is
$$
 H=(T^2+T+1)(T^2+\rho T+\rho^2).
$$
The two distinct cubes are roots of the quadratic in $u^3$. Their sum or reciprocal sum gives respectively $x^3=-k/(1+\rho^3)$ or $x^3=-(1+\rho^3)/(k\rho^3)$. If $1+e^6=0$ the second quadratic is only linear and cannot have two distinct cubes. Test the derivative of $f_1\ell-H$ at $1,\rho$, where $f_1=1+x^3T^3$. In each case the two numerator polynomials have gcd $\rho-1$ over the rationals. The endpoints would coincide. Thus on both entire pencils the first obstruction already excludes every ordinary pairing-positive seed.

If one slope is zero, the first $B$ value $b_0$ satisfies $b_0^6=-1$. Set $T=u/y$, $U=y^3$, $m=B(y)/b_0$. Then $f=1+kUT^3+U^2T^6-(1+(m-1)T)^6$, $g=T(T-1)$. Setting $f(1)=0$ and imposing the two derivative equations gives a rational Gröbner basis containing $(m-1)^2$ and $U-42(m-1)/5$. It forces $U=0$; an ordinary pair requires $U\ne0$.

## Constant slope and repeated roots

For a constant-slope chord write the plane as $(s,z,ds,rz,0,t)$, and the endpoints $t=\beta_i s$. Distinct endpoints have $\beta_i^6=-(1+d^6+kd^3)\ne0$. If $d^3\ne-1$ the previous ordinary tangent and residue calculation applies with $w$ as the free normal (its derivative is a scalar times $s^5$). Here $f_1=(1+d^3)s^3$ and $1/f_1$ has equal values at the endpoints on $s=1$. Thus the trace vanishes.

If $d^3=-1$, set $h_i=6\beta_i^5/(\beta_i-\beta_j)$ and write the branch values of the $w,a$ motions on $s=1$ as $W_0z+w_i,E_0z+a_i$. The $y$ motion vanishes by its $z^5$ pivot. The quadratic correction has leading $z^2$ coefficient $kr\beta_i^2 E_0/h_i$. This coefficient must be common, so $E_0=0$ unless $\beta_2^3=-\beta_1^3$.

When $E_0=0$ the first factor corrections have $z$-degree at most one (choose the representative without multiples of $g$). The second residual at $z^3$ at endpoint $i$ is $3kd^2 r W_0a_i$. Available second-order normal corrections have no term there. If $W_0$ is nonzero on an extending plane, both $a_i$ vanish identically there. The trace is proportional to the sum of $(W_0\wedge a_i+w_i\wedge E_0)/(h_i(\beta_i-\beta_j))$, so it vanishes either way.

For $\beta_2^3=-\beta_1^3$, opposite endpoints are the [54 previously checked seeds](conic-pair-census.md). In the other cases $\rho=\beta_2/\beta_1$ has order six. Let $D=kr\beta_1^2/h_1$ and $V=(krt^2-DH)/g$ on $s=1$. The $z^4$ residual is $3kd^2rW_0E_0-DV(\beta_i)E_0^2$ on each branch. Its difference forces $E_0=0$ because $V(\beta_1)\ne V(\beta_2)$. After scaling the endpoints to $1,\rho$, this last inequality is an exact unit test at 13 for both roots of $\rho^2-\rho+1$. This accounts for all $6\cdot3\cdot15=270$ resonant characteristic-zero seeds including the 54 opposite pairs.

Finally consider a nonconstant chord with a multiple selected root at which $f_1\ne0$. There $H_i=0$ and $B_i\ne0$: at $B_i=0$ the binary sextic $1+u^6+ku^3$ has only simple roots. Write the tangent values at the endpoint as $W_0 z+w_i,E_0 z+a_i$. The $y$ pivot at degrees five and six first forces the entire $y$ motion to vanish on the conic (on the other branch the $H$ contribution has degree at most two as well). The $z^3,z^2$ coefficients force $E_0=a_i=0$, and the remaining coefficients force $W_0=w_i=0$. On this branch both normal motions vanish, leaving only the factor direction; the alternating determinant vanishes. On a simple second branch use the $y,H$ pivots. Both normal motions vanish to at least first order at the vertex; multiplying their determinant by the source and dividing by the two pivots gives no dualizing residue there. On another multiple branch $6B_j^5\ne0$ and the same argument applies if $f_{1,j}\ne0$. If $f_{1,j}=0$, the nonzero $krB_j^2 z$ coefficient in the $a$ derivative first forces $a_j=0$, then the $b$ derivative forces $w_j=0$. One can compute the trace using the $y$ pivot near the vertex and independent pivots on the disjoint affine branch complements ($b$ for a multiple root, $H$ for a simple root). This avoids assuming $H$ is a unit on a multiple branch.

All 108 nonsimple pairs in the earlier quadratic-field sample have at least one multiple root with $f_1\ne0$. Together with the 375 constant-slope cases, these results account for all 12,090 affine pairs sampled over the field of 169 elements. General complex chords with an endpoint at infinity and other exceptional loci still require separate arguments.

## Reproduction

```sh
c++ -std=c++17 -O3 exceptional_secants.cpp -o secant_scan
./secant_scan > exceptional-pairs
python secant_exception_replay.py < exceptional-pairs
python secant_special_chords.py
python secant_extension_screen.py
```

Prepared with OpenAI Codex assistance for the cyclic-triple-residual research branch.
