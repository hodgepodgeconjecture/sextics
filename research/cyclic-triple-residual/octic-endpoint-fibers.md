# The finite octic section has empty geometric fibers over every center defined over the 2-adic field

On the section $l_1=0$ of the 62 invariant octic quadrics for the protected source $A=X_0^3Y_0^3$, put $(a,b,c)=(l_0,l_2,l_3)$. The earlier calculation leaves two possibilities for the projective residue of the center. Write $P=[1:0:0]$ and $Q=[0:0:1]$, and normalize $v(2)=1$. The following conclusions allow all finite extensions for the normal coordinates. [Two-residue reduction](octic-two-residue-points.md)

**Every $\mathbb Q_2$-rational center on the section $l_1=0$ has empty geometric fiber.** In particular both exact characteristic-zero centers $P$ and $Q$ are excluded over $\mathbb C$. The proof permits the normal coordinates to belong to an arbitrary finite extension of the local field.

The proof excludes a neighborhood of each of 32 representatives. In the $P$ chart $a=1$ use the two coordinates $(b,c)$, and in the $Q$ chart $c=1$ use $(a,b)$. If both coordinates differ from a pair in $\{0,2,4,6\}^2$ by elements of valuation strictly greater than $5/2$, the geometric fiber is empty. All pairs of even dyadic integers satisfy this condition. The [previous result](octic-two-residue-points.md) excludes every other residue. At $P$, even with unrestricted moving center digits, at most three first scaled projective directions survive.

A center over a proper extension can reduce to $P$ or $Q$ while lying outside all these neighborhoods. The [moving-center calculation](octic-moving-centers.md) extends the exclusion to every center of absolute ramification index at most two, with arbitrary residue degree. Its fiber and the geometric emptiness of the full finite section remain open. These are necessary octic equations for the protected source. Existence of a denominator satisfying the original shared-numerator equations is still open.

## Integral quartic identities and their leading equations

For each new coefficient uniformizer $u$ with $u^e=2$, we retain quadratic equations and selected cubics obtained by multiplying by variables, lifting coefficient relations and dividing by $u$. For every quadratic multiple of the quadrics and linear multiple of the cubics, use the entire vector of degree-four coefficients. Take raw quartics and sums with zero constant digit in every monomial, divided by $u$. All vanish on any characteristic-zero solution. The replay uses all 73,815 quartic monomials on the moving plane, or 58,905 in a fixed fiber of 33 projective coordinates. It retains the local coefficients only after enforcing divisibility on the full vector.

For a center subspace the retained data of a quartic $H$ are its constant digit through transverse degree two and the next digit of its pure-center coefficients. At $e=1$, binary addition carries into the next digit and the replay propagates both carries. At $e=2$ a carry from digit zero enters digit two. For $e\ge4$ there is no carry between the first three digits. A binary linear span of these local data after division suffices for the leading test whenever the recorded pure-center constant digits vanish. In that case adding rows introduces no carry into the next pure-center digit, including at $e=1$. In the moving-center computation at $e=1$ only the constant digit after division is used.

Let $J$ be the transverse linear coefficients, $T$ the quadratic coefficients and $C$ the pure-center coefficients divided by $u$ and reduced. On a normalized point use the kernel of $J$ for the leading transverse vector $y$. For a moving line cancel the mixed coefficients **as polynomials on the entire line** before evaluation. If $W$ is such a cancellation, the next equation is $W(T(y)+k^2 C)=0$. Here $k=0$ when the smallest transverse valuation is below $v(u)/2$, and $k=1$ otherwise. In the first case $y$ is nonzero. In the second case the transverse variables were divided by a square root of $u$. An empty projective cone therefore excludes arbitrary ramification. [Valuation proof](octic-projection-line.md)

## The first center

The previous first leading vector at $P$ is described by $x e_0+y(e_{11}+e_{30})$, with an additional $e_{23}$ in the bounded valuation case. At valuations below $1/2$, the divided original quartics give $x^2+xy=0$. To see this, cancel all pure-center and normal-linear coefficients across the original three center variables, then restrict the normal-quadratic part to $P$ and the displayed two directions. Over the algebraic closure this leaves $[x:y]=[0:1]$ or $[1:1]$. At valuations at least $1/2$ use the translated model $z=\sqrt2(Y+u')$ from the earlier replay. On the projective plane $[h:x:y]$ the scaled divided quartics contain $h x^3$ and $h y^3$. Thus the bounded chart has $x=y=0$. These calculations allow arbitrary higher center digits.

For a center representative $(1,b_0,c_0)$, fix the homogenizing coordinate $h$ and initially scale every normal by $\rho=\sqrt2$. Homogeneity also covers valuations below $1/2$ by projective normalization. The first leading equations restrict the reduced coordinates to the line
$$
[h:w]=[h:h e_{23}+v(e_{11}+e_{30})].
$$
Divided quartics on this line contain $v^4$, so the point has $v=0$ and $h\ne0$. At this point the next projective cone is empty. The replay checks all sixteen representatives separately.

To extend the conclusion to a neighboring center, put $m=\min(v(b-b_0),v(c-c_0))$. Its pure-center terms have the form $2G$ and its mixed terms are linear in the center. After scaling normals by $\rho$ and dividing the equations by $\rho$, the coefficient errors have $v_\rho\ge 2m$ with $v_\rho(\rho)=1$. The quadratic row operations divide at most once more, the cubic construction divides at most twice, and the quartic construction once. Thus all final coefficient errors have $v_\rho\ge2m-4>1$. Both digits needed at the last point agree to the precision of the leading test. The initial leading line also persists since $m>5/2$. Every $b,c\in 2\mathbb Z_2$ is congruent to some tested pair modulo eight.

## The second center

For each representative $(a_0,b_0,1)$ above $Q$, the first scaled model has possible projective reductions $[h:v]$ on the line spanned by the old homogenizing coordinate and the scaled normal $z_{27}/\rho$. Normalize projectively so its center is a unit, taking $h=1$ or $v=1$ in the residue field. The quartic equations vanish identically on this residue line in their constant digit. On $hv\ne0$ write $r=v/h$. Solving monomial pivots in the mixed equations over $\mathbb F_2[r,r^{-1}]$ expresses the transverse vector in terms of free parameters. There are seven at the exact center. Projecting the quadratic equations after global mixed cancellation gives a polynomial module. The exact membership test multiplies each equation by $1,r,\ldots,r^4$. Its span contains a monomial multiple of each parameter square and of $k^2$. Thus the leading projective cone is empty for every $r\ne0$ over the algebraic closure. At each of the two coordinate slopes the only possible leading point is $[k:y]=[1:0]$.

Consequently the transverse variables have valuation strictly greater than $1/4$ in this normalized chart. Scale them by $\tau$ with $\tau^4=2$. The next cone is empty at $[h:v]=[1:0]$. At $[0:1]$ its only point has $k=0$ and two equal nonzero entries, at coordinate indices 7 and 21 of the 33-coordinate model (index zero is the homogenizing coordinate). This forces $s=v(z_{27})<1/2$. Normalize the component indexed by 28 to one. The homogenizing coordinate now has valuation $H=1/2-s$. The common smallest transverse valuation at this fourth-root stage is
$$
m=v(z_6)-s-1/4=v(z_{20})-s-1/4,\qquad 0<m<1/8.
$$

Scale away from coordinate 28 by $2^{1/8}$ and normalize the component indexed by 7 to one. The old homogenizing coordinate has valuation $n=H-m$, and coordinate 28 has valuation $1/8-m$. The next projective cone has $k=0$ and only the old homogenizing coordinate is nonzero in the leading vector. It follows that $0<n<1/16$ and $n<1/8-m$. Hence $H<1/8$ and $n=3/4-v(z_6)$. With $r=v(z_6)=v(z_{20})$ this gives
$$
3/8<s<1/2,\qquad 11/16<r<3/4.
$$
Every other normal, and the difference $z_{20}-z_6$, has valuation strictly greater than $3/4$. Indeed, in the eighth-root chart normalized by coordinate 7 these coordinates are $z_i/z_6$ or $(z_{20}-z_6)/z_6$. Their valuations strictly exceed $n$, and $n+r=3/4$.

## Closing the last branch

Replace $z_{20}$ by $z_6+z'_{20}$ in the original fiber quadrics. Work in the affine chart $h=1$. An integral row combination has coefficient of valuation one at $h z_{27}$ and of valuation zero at $z_6^2$. Every other term has valuation strictly greater than $2r$. The [weighted replay](octic_endpoint_weights.py) finds the row, then checks the lower bounds for every other monomial at all four corners of the closed $(s,r)$ rectangle. The bounds are affine and nonnegative at the corners after subtracting $2r$, and strictly positive at both lower-$r$ corners. Thus they are positive throughout the open rectangle. This row forces $1+s=2r$.

Let $\mu$ be the smaller of one and the least valuation among the other variables, including $z'_{20}$. It satisfies $3/4<\mu\le1$. Assign weights $0,2r-1,r,\mu$ to $h,z_{27},z_6$ and all other variables respectively. After rescaling to these weights, the first three coordinates must be units. When $\mu<1$ at least one other coordinate must be a unit as well. The top edge $\mu=1$ permits all other coordinates to reduce to zero, including when they were identically zero.

For a monomial with variable weight $w$, the total weight is $w$ plus the integer valuation of its coefficient. Throughout the rectangle all degree-two monomial weights lie in $[0,2]$. The replay inserts every line where the difference of two such weights is an integer and meets the closed rectangle. Six distinct lines meet it and cut it into five polygons. The polygon interiors, open edges and vertices give twelve relevant sign patterns after imposing the strict bounds and retaining the top edge. All intersections, midpoints and interior representatives use rational arithmetic.

On each stratum, eliminate quadratic rows over the integers modulo 256. At each step choose the first row and column of least total weight, then subtract integral multiples of the pivot row to cancel that column. Entries of the same column share its variable weight, so the pivot coefficient divides every remaining coefficient there over the dyadic integers. The row operations produce necessary equations in the original variables. The least terms of each such row give a binary quadratic after the variables are scaled. The ordering and ties of all weighted terms stay fixed on a sign pattern. Inductively the choice of pivot, the integer multipliers, and the binary initials therefore stay fixed on that entire stratum. Coefficients divisible by 256 are beyond the retained orders, as also checked below.

The geometric linear-space cover of the resulting quadrics excludes the required units on all twelve strata. In each interior case every surviving space either kills one of $h,z_{27},z_6$, or kills every other coordinate. On the top edge every surviving space kills at least one of the three required units. The replay checks all twelve strata for each of the sixteen representatives above $Q$.

For center displacements of minimum valuation $m>5/2$, the first rescaled quadratic coefficient errors have $v_\rho\ge2m-1$ after row saturation. The first slope test uses at most two cubic divisions and one quartic division, leaving $v_\rho\ge2m-4>1$. At each of the next two scalings the quadratic rows divide once for rescaling and at most once more for row saturation. Thus the fourth-root and eighth-root quadratic errors have orders at least $4m-4$ and $8m-10$ in their respective uniformizers. Their cubic and quartic tests divide at most $4+1$ and $5+1$ times, leaving orders strictly above one. Every leading test therefore persists. For the final weighted quadrics, the integer row combinations preserve coefficient errors of valuation at least $m$. The least weight is at most two at each stratum representative, and varies by at most $1/2$ over the rectangle since each degree-two monomial weight does. Errors of valuation greater than $5/2$ cannot change these initial forms. The replay starts with eight binary digits and checks the precision after every scaling and division.

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_endpoint_fibers.py --all-centers
```

Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
