# A surface with three common zeros on a plane cubic

**Result.** On the same [paired plane](cyclic-elliptic-drop.md#1-the-rank-three-equation) there is another two-parameter construction in characteristic five. Here $u,q$ have three distinct common zeros with divisor $\Delta$, and $\mathcal L=\mathcal O(2\Delta)$. A section proportional to the square of the marking vanishes to second order at all three points. This changes the local lifting test.

On an open of this surface the exact coefficient equations lift through modulus $5^5=3125$. A slope identity fails at the next digit, even allowing ramification on the open specified below. The [replay](cyclic_elliptic_three.py) also checks the entire normalized $\mathbb F_5$ chart with $\mathcal L=\mathcal O(2\Delta)$ and three distinct marks. There are 70 smooth reductions. None lifts integrally through modulus 15,625, and 69 are excluded even with ramification. One rank-32 case remains open for an individual lift with fractional valuations. A separate cubic calculation excludes a two-dimensional family through it. These are written results with computational checks, for review.

## 1. The normalized cubic and its equations

Put $\mathcal K=\mathcal O(\Delta)$ and let $d$ cut out $\Delta$. Write $u=ds,\ q=dt$. Assume $v$ nonzero at the marks and the common divisor exactly $\Delta$. The residual pencil has no base points. As in [the divided calculation](cyclic-elliptic-drop.md#2-the-six-parameters), the vanishing of the mixed term on $4\Delta$ implies $C=0$ since $12>6$. Removing the common factors gives
$$
 d\mid R=st(s^2-t^2),\qquad
 2(s^5 A+t^5 B)=(R/d)v^2-s^4t v+d s^3t^3 .                         \tag{1}
$$
Here we treat the case where $s,t,d$ are independent, hence a complete basis of $\mathcal K$. They embed the source as a plane cubic. The line $d=0$ cuts out three distinct points, with distinct values of $s/t$ among $0,\infty,1,-1$. Write $\ell$ for the omitted factor among $s,t,s-t,s+t$ and $f_3=R/\ell$. The equation is
$$
                               f_3+dQ=0 .
$$
The coefficient of $d^2$ in $Q$ is nonzero since $s=t=0$ is off the curve. We normalize it to one by scaling $d$, adjusting the overall frame accordingly. This is an étale choice and unique over $\mathbb F_5$ since cubing is bijective there. Thus $R/d=-\ell Q$. Write $v,A,B$ as ternary quadratics. Reduction of (1) by the monic cubic leaves 21 monomials of degree seven with $d$ exponent at most two. Twelve determine $A,B$ and the other nine are conditions on the five remaining entries of $Q$ and six of $v$.

The projection is birational. Indeed $s/t$ has degree three, so a proper intermediate field would mean $v/q$ comes from the base. At a finite selected point $v/q$ has a simple pole, but no poles at the other points of that fiber. A pullback with a simple pole there would require additional poles on the fiber, by degree three. The data can be recovered from the source and the map up to the finite normalization choices.

## 2. A surface passing the first local tests

Omit $t$. Work in characteristic five, with parameters $\mu,r$. Define
$$
 \begin{aligned}
 \lambda&=1-\mu,\quad \delta=\lambda-\mu,\quad
 M=\frac{\mu^2-1}{2\mu-1},\quad L=\frac{\lambda^2-1}{2\lambda-1},\\
 D&=\frac{-\delta r^2}{(2r^3+1)M+L},\qquad
 p=\frac{D-r^2+1/r}{r},\\
 h&=\delta r/D,\qquad a=r+M D^2/\delta,\qquad b=-M r^2-h .
 \end{aligned}
$$
Use the forms
$$
 \begin{aligned}
 P&=s^2+p s d-d^2/r,\qquad
 Q=a t^2+(p-r)s^2+(-1/r-rp)sd+d^2,\\
 f_3+dQ&=(s-rd)P-(s-ad)t^2,\\
 v&=\mu s d+hP+b t^2,\qquad A=(\mu^2-\mu)td/2 .
 \end{aligned}                                                       \tag{2}
$$
Assume all denominators are units, $M\ne0$, the cubic smooth, $v$ nonzero at the three marks, and $(x-r)P(x,1)$ squarefree. The parameters are recovered up to finite choice. In the normalized cubic $r$ is a root at $t=0$ and $\mu$ is the value of $v/(sd)$ at either of the other two roots.

To obtain $B$, only divisibility by $t^5$ in (1) needs checking. Near the three points of $t=0$ put $d=1,\ s=x,\ w=v/x$ and $N=(x-r)P(x,1)$. These roots have $x\ne0$ and $x\ne a$ by smoothness and the constant coefficient. Use $t^2=N/(x-a)$. Divide the right side of (1) minus $2s^5 A$ by $t x^5$. This leaves
$$
               w^2-w-(\mu^2-\mu)+(t^2/x^2)(1-w^2).
$$
It suffices that $w=\mu+M t^2/x^2$ modulo $t^4$ at the two roots of $P$, and $w=\lambda+L t^2/x^2$ modulo $t^4$ at $r$.

Write $W=h(x-a)+b(x-r)$, so $v=\mu x+P W/(x-a)$. The first condition follows from
$$
                        x W=M(x-r)-M r^2 P .
$$
For the second, $x P W-\delta(x-a)x^2-LN$ has a double root at $r$. Indeed $P(r,1)=D$ and the required value and derivative are exactly
$$
 -M r^2 D^2=\delta(r-a)r^2,\qquad
 -2 M r^2 D(2r+p)+(M-L)D-\delta(r^2+2r(r-a))=0 .
$$
The replay checks these identities over $\mathbb F_5(\mu,r)$. Dividing by $2t^5$ gives a section of $2\mathcal K$, hence a unique ternary quadratic $B$.

In local frames $v=1$ the three values $\beta_i$ of $B$ at the marks follow from (1):
$$
          2\beta_0=-ab,\qquad
          2\beta_1=2\beta_{-1}=-(a+p-r)(b+h)-1 .
$$
Their difference satisfies
$$
                      2(\beta_0-\beta_1)=a h+(p-r)(b+h)+1=-M\ne0.  \tag{3}
$$

## 3. Local estimates for three marks

Use the full [exact equation for $\Phi=7F_*/5$](cyclic-elliptic-drop.md#1-the-rank-three-equation) with $e=5$. All rows and all coefficients of the smooth source can vary. Use the valuations and moving simple centers of [the four-point calculation](cyclic-elliptic-compatibility.md#1-divisibility-at-the-moving-centers). We only require $\Phi=0\bmod e^5$. The following estimates explain the new role of three marks.

Let $c$ denote each intercept, in $u=c+a' z+\cdots,\ z=q$ at a finite mark or $q=c+a' z+\cdots,\ z=u$ at infinity, always normalizing $v=1$. Write $m$ for the largest absolute value of the intercepts, $N_C$ for the norm of $C$ and $\epsilon=|e|$. Values and jets through degree two at the three centers detect $C$ by a unit minor, since $9>6$. The term $-42C$ in $\Phi$ and the other terms through degree two give $N_C=O((m+\epsilon)^2)$, with terms involving $eC$ absorbed. The cubic coefficient has a unit linear term in the intercept from the simple quartic slope, giving $m=O(\epsilon+N_C)$. Thus $c=O(e)$ and $C=O(e^2)$. The quartic coefficient gives the prescribed slopes modulo $e$.

The values and first derivatives of $C$ are $O(e^3)$ by the equation. At a selected zero slope, meaning over zero or infinity, the cubic coefficient gives $c=O(e^2)$, and the quadratic coefficient gives $[z^2]C=O(e^3)$. There is always at least one zero slope among the three. This seventh jet in addition to the six values and derivatives detects $C$, hence $C=O(e^3)$ globally.

At each selected $i=\pm1$, the cubic coefficient now gives $2c+e A_i=O(e^2)$ with $A_i=A(0)$ in the moving frame. The quadratic coefficient then gives $A_i^2=O(e)$, so **$A_i$ must vanish on reduction**. These conclusions use only the equations through $\Phi=0\bmod e^3$. In particular they apply to ramified corrections.

### Stronger bounds on the surface

For (2), all three marked values of $A$ vanish on reduction. First suppose the divided coordinates differ from given representatives by multiples of $e$ so $A_i=O(e)$ at all three marks. Then all $c=O(e^2)$. In degrees zero through two the error without $C$ is $O(e^4)$, by the same finite-mark calculation as in [the branch note](cyclic-elliptic-branch.md#2-lifts-on-an-open-of-the-surface). Thus $C=O(e^4)$, using the nine jets.

Here is why the same bounds hold under arbitrary ramification on a nonempty open of (2). Use 45 coordinates, the 36 row entries and nine coefficients of the monic cubic. In a lift the degree-three bundle can be taken to be a square root of the degree-six bundle by étale division by two. Use the following open rank conditions.

* The derivative of $\Phi$ has rank 33, and adjoining the value of $A$ at the moving mark over 1 raises it to 34.
* The two parameters of (2) and the nine infinitesimal linear changes of $s,t,d$ have joint rank 11 in these coordinates.

Both conditions hold at $(\mu,r)=(0,1),(0,2)$ by the replay. For the second rank it suffices to use the cubic and the rows $u,q,v$. For the first, the value derivative at the moving mark is the derivative of $A-(\mu^2-\mu)q/2$ at the fixed point, up to a unit.

In the special fiber impose 33 independent coefficients of $\Phi$ and that marked value of $A$. They define a smooth local scheme of dimension 11. The parameterized family and its coordinate changes lie in it and fill its formal neighborhood by the second rank condition and the inverse function theorem. Thus the value at zero of $A$ vanishes identically on this smooth local scheme. In the local ring with the simple centers adjoined, it belongs to the ideal generated by $e$, those 33 equations and $A_1$. In particular for any putative lift,
$$
                           A_0=O(e)+O(A_1).                          \tag{4}
$$

For detail on the resulting estimate, at the two nonzero slopes $A_i=O(e^{1/2})$ and $c=O(e^{3/2})$. The values and first derivatives of $C$ are now $O(e^4)$. At zero its quadratic coefficient is $O(e^4)+O(e^3 A_0)$, by the term $-eAq(q-eB)^3$ and $c=O(e^2)$. The seven jets therefore give the same bound on $C$ globally. At $i=\pm1$ the quadratic coefficient after using $2c+eA_i=O(e^2)$ gives
$$
                  e^2 A_i^2=O(e^4)+O(e^3 A_i)+O(e^3 A_0)
$$
up to a unit. Use (4) first at $i=1$ to force $A_1=O(e)$, then at zero and $-1$. This proves the required $C=O(e^4)$ without an integral-digit assumption on the open.

### The failed slope identity

The constant and linear coefficients at order four now give $C_4=\overline{C/e^4}$ with value zero and derivative $-\beta_i^5$ at every mark in $z=q$. Indeed only $-42 C$ and the pure $q$ term contribute to the linear coefficient at this order. But $C_4=d(\gamma s+\eta t+\rho d)$, so its three derivatives are $\gamma i+\eta$. The equality $\beta_1=\beta_{-1}$ forces $\gamma=0$, then $\beta_0=\beta_1$, contradicting (3). This excludes a lift through $5^6$ of the original equation.

### Earlier digits really do lift

At both rank-33 examples, the derivative in $u,q,v,A,B$ alone has rank 27. Its image is the whole space of sections of $\mathcal L^6(-3\Delta)$ by the quartic vanishing and degree $36-9=27$. This persists on an open. Initially use arbitrary integral lifts of the reduced data with $C=0$. The first error vanishes on $3\Delta$ after division by $e$ and reduction. Correct by this derivative. The cubic coefficient now gives $c=O(e^2)$ at all marks since $A_i=O(e)$, and the slopes are correct modulo $e$. Through order three the errors still vanish on $3\Delta$ by the estimates above with $C=0$. Two more corrections with the same derivative give $\Phi=0\bmod e^4$, or $7F_*=0\bmod 3125$. These are coefficient lifts with fixed ambient polynomial.

## 4. Exact finite census

In the order $t^2,st,s^2,dt,ds,d^2$ the examples are as follows, with the last entry of $Q$ always one.

| $(\mu,r)$ | First five entries of $Q$ | $v$ | Rank of full derivative |
|---|---|---|---:|
| $(0,1)$ | $0,0,2,0,1$ | $2,0,2,0,1,3$ | 33 |
| $(0,2)$ | $1,0,4,0,0$ | $2,0,4,0,4,3$ | 33 |
| $(2,2)$ | $0,0,3,0,2$ | $2,0,4,0,2,3$ | 32 |

The [replay](cyclic_elliptic_three.py) checks 3,125 choices of $Q$ and 8,000 choices of $v$ nonzero at the three marks for each of four omitted factors. This is 100 million pairs. Smoothness is checked over the algebraic closure by the Jacobian ideal on $d=1$, with simple roots on $d=0$.

| Omitted factor | Solutions of (1) | Smooth |
|---|---:|---:|
| $s$ | 0 | 0 |
| $t$ | 44 | 36 |
| $s-t$ | 20 | 17 |
| $s+t$ | 20 | 17 |

Exactly 67 smooth points violate the necessary condition at one of the two nonzero slopes. The remaining three are the displayed examples. At the first two the slope contradiction applies with arbitrary ramification. The last one fails already at the first integral correction. The rank-34 argument does not apply there.

There is also an independent test varying every integral digit with these initial divided coordinates fixed modulo five. Use the [pivot method](cyclic-elliptic-digits.md#1-eliminate-the-unit-pivots), removing nine presentation choices by the verified infinitesimal action of $\mathrm{GL}_3$. Its scalar subgroup provides common scale because the rows are quadratics. Of 45 entries, the remaining number free is three or four. Solve the unit pivots and test the remaining coefficients with the free increments scaled by five. If the first failure at zero free increments is at order $j$, interpolate the residual modulo $5^{j+1}$ on the simplex of degree $j$. Here $j\le4$, so the interpolation determinant is a unit. Every earlier coefficient vanishes, and the equations of order $j$ have Gröbner basis $[1]$. This works over arbitrary residue extensions. The last exponent in the table refers to the original $7F_*$.

| Rank of the nine equations | Rank in 45 coordinates | Last modulus attained | Count |
|---:|---:|---:|---:|
| 9 | 33 | $5^3$ | 36 |
| 8 | 33 | $5^3$ | 31 |
| 8 | 33 | $5^5$ | 2 |
| 8 | 32 | $5^2$ | 1 |

In particular the rank-nine points give smooth two-dimensional reductions even before using (2). The census does not cover initial points defined only over larger finite fields. Nor does the argument treat dependent $s,t,d$ or arbitrary $\mathcal L$.

## 5. The exceptional point still gives at most one motion

At $(\mu,r)=(2,2)$, even a ramified lift cannot belong to a two-dimensional family of actual elliptic normal curves. We prove this using the special fiber of the full cubic chart. In particular **we allow the bundle and the three marks to move independently**. An individual ramified lift remains open.

Take the full 45 coordinates as above. Add the six coordinates $(s,d)$ of the three moving centers in $t=1$, in order $0,1,-1$. At each center impose the cubic and $q=0$. These are simple intersections at the chosen points, so this is étale locally just a marking. At the last two centers also impose $A=0$ **on the special fiber only**.

To justify the necessary conditions, take the horizontal closure as in [the four-mark argument](cyclic-elliptic-compatibility.md#5-passing-back-to-actual-curves). The shared zeros persist locally in the special fiber. Indeed take the six values and first derivatives at the three centers and one quadratic coefficient at zero. These seven jets detect the six coefficients of $C$, since $7>6$. Select six independent rows and append the three cubic coefficients. In characteristic five these equations are in the ideal of the six coefficients of $C$ and the three intercepts. Their matrix on those generators is invertible at the point. The block from intercepts to lower jets vanishes, and the cubic coefficients have a unit diagonal block on the intercepts by the simple slopes. Thus $C$ and the intercepts vanish on an open neighborhood in the reduction, and the quartic fixes the indicated slopes locally. The generic point of any special-fiber component of the horizontal closure through our point therefore satisfies the hypotheses of Section 3. Its two nonzero-slope marked values of $A$ vanish. This uses no assumption that the bundle on the nearby reduction remains twice the common divisor.

Remove the nine presentation dimensions by fixing entries $1,2,3,4,5,9,10,11,12$ of the zero-based 45-entry vector. This list uses the six rows in order $u,q,v,A,B,C$, followed by the monic cubic entries in increasing powers of $d$, then increasing powers of $s$. The action on these nine entries has unit determinant at the point. The slice is transverse and covers nearby deformations by the implicit function theorem. There are now 53 equations on 51 entries, counting the fixed entries as equations. The [jet replay](cyclic_elliptic_three_jets.py) finds rank 48. Eliminate 48 independent linear combinations in the completed local ring over the residue field. Denote the increments in entries $40,44,49$ by $X,Y,Z$.

For the remaining five equations the quadratic part is
$$
                Z(3X+4Y)\,(0,1,2,3,0).
$$
The cubic part on the $Z$ axis is $(0,0,3,2,0)$. For the latter calculation one first corrects the 48 pivot entries through order two with free increments fixed. Projection onto the cokernel removes any third-order pivot correction. The replay computes the coefficients by differences with step five modulo $5^{n+1}$ at orders $n=2,3$, dividing by $5^n n!$. This computes special-fiber jets since the divided polynomial has integral coefficients.

The surface (2) lies in these equations. Its derivative on the slice has rank two at the exceptional point, as checked by the joint rank 11 in Section 3. Thus it gives a smooth formal surface with equation $H=0$ in the three free variables, and all five residuals are divisible by $H$. The linear part of $H$ divides $Z(3X+4Y)$. Take a linear combination of the residuals killing the quadratic vector but nonzero on the displayed cubic vector. Its first term is cubic and nonzero on the $Z$ axis. Consequently the linear part of $H$ must be proportional to $Z$. Divide out $H$. One resulting equation has linear part proportional to $3X+4Y$, and another starts with a quadratic nonzero on the $Z$ axis. The second is nonzero modulo the first, so the locus left after division has dimension at most one.

Hence the only possible surface in this local special fiber is the one parametrized by (2). The parametrization is algebraic, with an étale adjustment for the presentation slice. Its image is dense in this component, and the open rank conditions in Section 3 hold generically, since they hold at the other two points of the same irreducible parameter family. A component of actual curves of dimension at least two would have to specialize to this surface by the dimension formula for the horizontal closure. A valuation over its generic point would then contradict (3) and Section 3. This excludes two motions even at the exceptional point.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_three.py
python research/cyclic-triple-residual/cyclic_elliptic_three_jets.py
~~~
