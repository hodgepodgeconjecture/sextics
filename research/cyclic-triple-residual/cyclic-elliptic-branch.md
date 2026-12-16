# A surface of elliptic reductions with a branch at infinity

**Result.** At the [paired plane](cyclic-elliptic-drop.md) a branch point makes the obstruction over infinity vanish. We obtain a two-dimensional locus of birational elliptic projections in characteristic five. On an open part the exact coefficient equations lift through modulus $5^6=15625$. Two specified points lift through $5^7=78125$. The ambient sextic is fixed throughout. The [replay](cyclic_elliptic_branch.py) includes all digits of both examples.

**Limit.** For either of the two specified choices of all the digits, even if a characteristic-zero elliptic normal curve lifts it, the dimension at that lift is at most one. This follows from 35 pivots of the Jacobian. The test depends on the digits. The two-dimensional locus here is in the reduction and gives no characteristic-zero two-form yet.

## 1. Choosing one point in each fiber

Keep $e=5$, the divided equation $\Phi$ and the sections $u,q,v,A,B,C$ of [the rank-three calculation](cyclic-elliptic-drop.md#1-the-rank-three-equation). Use $x=s/t$ on the degree-two pencil. Work with $Y^2=H(x)$ where $H$ is a squarefree cubic of degree three. Infinity is a branch value, with point $O$ above it. The other marked values are $i=0,1,-1$, all unramified. Set $r=x^3-x$.

Let $b=x^3+b_2x^2+b_1x+b_0$, put $f=Hb^2$ and write $f_j=[x^j]f$. Use the following six equations in $m,b_0,b_1,b_2,h_0,h_1,h_2,h_3$, where $h_i=[x^i]H$.
$$
       f(i)=(i^4+m)^2\quad(i=0,1,-1),\qquad
       f_5=0,\quad f_6+f_8=2,\quad f_7+f_9=0.                        \tag{1}
$$
Assume $m(m+1)\ne0$. Choose the point $P_i$ with $Y=(i^4+m)/b(i)$, and let
$$
             \Delta=O+P_0+P_1+P_{-1},\qquad
             \mathcal L=\mathcal O(3O+P_0+P_1+P_{-1}).
$$
We represent sections of $\mathcal L$ as meromorphic functions with these pole bounds. A basis is
$$
       1,\ x,\ Y,\ \frac{Y+Y(P_0)}{x},\
       \frac{Y+Y(P_1)}{x-1},\ \frac{Y+Y(P_{-1})}{x+1}.
$$
The last three functions have a pole at just one of the three marked finite points, and the poles of $1,x,Y$ at infinity have distinct orders. These coordinates extend over lifts of the four coefficients of $H$ by lifting the simple square roots at the marks.

Set
$$
  u=x,\quad q=1,\quad U=(x^4+m+Y b)/2,\quad v=U/r,\qquad
  E=m^2+f-x^8+4r x^3.
$$
Then $u,q$ have common zero divisor $\Delta$ as sections of $\mathcal L$, and $v$ is a unit at each point of $\Delta$. Indeed the poles of $v$ at the three selected finite points are simple, and its pole order at infinity is three. The values above the other three finite points are regular. Put
$$
 \begin{aligned}
 8V&=\sum_{j=5}^9 [x^j]E\,x^{j-5},\qquad
 8W=\sum_{j=0}^4 [x^j]E\,x^j+2mY b,\\
 A&=V/r,\qquad B=W/r,\qquad C=0 .
 \end{aligned}
$$
By (1), $V$ is $r$ times a linear polynomial, and $W-(m/2)U$ is also $r$ times a linear polynomial. In particular $A,B$ are sections, $A$ vanishes on $\Delta$ and $B/v=m/2$ there. Direct substitution yields
$$
              2(x^5 V+W)=U^2-x^4 U+r x^3.
$$
This is exactly the first divided equation after multiplication by $r$. The ratio $u/q$ gives $x$, and $v/q$ then gives $Y$ rationally. These projected images are birational to the elliptic source. Their equations recover $m$ and $f$ by taking the sum and squared difference of the two values of $r v/q$ over $x$. Since $b$ is monic and $H$ squarefree, this recovers all parameters.

Here are two smooth points of (1). Each Jacobian has rank six, giving a smooth surface locally.

| $m$ | $(b_0,b_1,b_2)$ | $(h_0,h_1,h_2,h_3)$ | $(Y(P_0),Y(P_1),Y(P_{-1}))$ |
|---|---|---|---|
| 2 | $(1,1,4)$ | $(4,2,2,3)$ | $(2,4,1)$ |
| 3 | $(3,1,2)$ | $(1,2,3,3)$ | $(1,2,3)$ |

In the rank-three calculation the obstruction at the selected point over infinity was a nonzero scalar times the quadratic coefficient of $q/v$ in $u/v$, times $A(O)^3$ in a local frame. Here $u/v$ has order one, $q/v$ has order three and $A/v$ vanishes at $O$.

## 2. Lifts on an open of the surface

By a lift through modulus $5^n$ we mean that a geometric point has lifts of its coefficients in unramified integers, allowing residue field extensions, such that $7F_*$ vanishes modulo $5^n$ as a section. The divided equation must vanish modulo $5^{n-1}$. We do not assert the lifted coefficient scheme is smooth over the integers or that all choices of digits work.

For the two points and hence on a neighborhood, the Jacobian of $\Phi$ with $C,H$ fixed has rank 24, the dimension of $H^0(\mathcal L^6(-3\Delta))$. It maps into that space by (2) of the [previous note](cyclic-elliptic-drop.md). Allowing $C$ gives rank 30, since the restriction of $v^5 C$ to $3\Delta$ detects $C$. The whole derivative, including the cubic coefficients, still has rank 30. Indeed the first variations with $C=0$ vanish on $3\Delta$ also when $H$ varies, as is seen in a local frame. Each assertion is checked by the replay after multiplying sections by $r^6$, which does not affect ranks at a zero of the equations.

Choose local frames by setting $v=1$, so symbols for sections in local formulas mean their ratios to $v$. At a finite mark take $z=q$ centered at its nearby zero and denote by $\alpha_i$ the reduction of $A(0)/e$. By changing the first correction by tangent vectors with $C=0$, all three $\alpha_i$ can be prescribed. Indeed the three appended value derivatives raise the full rank from 30 to 33. In the displayed basis they are, up to units,
$$
            \delta A_{P_i}-(V/r)(i)\,\delta q_{P_i},
$$
using the coefficients of the corresponding simple-pole basis element. This accounts for the shift of the root, since initially $A/q=V/r$ is regular. Varying the cubic does not by itself change the zero initial values. Tangent vectors necessarily have $\delta C=0$ by the rank computation.

Here are the local calculations justifying the lifts. They use ordinary integral digits. All section entries in local formulas use $v=1$.

* Initially fix $C=0$. The error in $\Phi$ at order $e$ vanishes on $3\Delta$ as in [the two-digit lift](cyclic-elliptic-drop.md#two-more-digits), so solve using the rank-24 derivative. Choose the three values $\alpha_i$ as described below.
* At a finite mark write $u=c+a z+\cdots$ where $a=i+O(e)$. The cubic coefficient in the equation modulo $e^2$ gives $c=O(e^2)$ since $A(0)=O(e)$. At infinity use $z=u$ and write $q=c+a z+b' z^2+\cdots$. Here $c=O(e^2)$ by the cubic coefficient and $a,b'=O(e)$ by reduction. Consequently the order-$e^2$ error has zero coefficients of degrees zero, one and two at all four points. Correct with the same derivative.
* The order-$e^3$ error also vanishes on $3\Delta$. At the finite marks this uses $A(0)=O(e)$ and $c=O(e^2)$ in the quartic and the term $-e A z(z-eB)^3$. At infinity it uses $A(0)=O(e)$ in $u q(u(u+e A)-q^2)$, and the extra factor $e$ in the middle binomial coefficients of the pure powers. Correct as before. At infinity the cubic and quartic coefficients now give $c=O(e^3),a=O(e^2)$, respectively.
* In order $e^4$ choose $C=-e^4(m/2)^5 q$, using any lift of this scalar. The constant errors vanish and the linear errors cancel since $B(0)=m/2$ at all four points, with $q$ of order three at the reduced point at infinity. At infinity the quadratic error vanishes as well. This last assertion follows immediately by setting $z=eZ$ there, where $q=O(e^3)$ and $A=O(e)$. The mixed terms in total degree six have powers of $Z$ at least three, and the pure powers have no quadratic term in this degree.

At a finite point put $b'=m/2$ and $d_i=(V/r)(i)$. With $z=eZ$ write
$$
 u=i eZ+e^2(k+lZ+c_2 Z^2)+O(e^3),\qquad
 A=e(\alpha_i+d_i Z)+O(e^2).
$$
The degree-three coefficient of total order five gives $(3i^2-1)k+i^2\alpha_i=0$. In total order six the degree-two coefficient becomes
$$
             -\frac{i}{4}\alpha_i^2-3(b')^2\alpha_i+
                       d_i(b')^3+(b')^4=0 .                        \tag{2}
$$
The last term comes from $7\binom62 e^3 z^2 B^4$ with $e=5$. Terms involving higher coefficients in $u$ start in degree three in $Z$ in the variation of the quartic. The linear coefficient from the pure powers uses a fifth power, so differentiating its coefficient contributes nothing in this order. The replay checks the mixed terms symbolically.

For $i=0$ equation (2) is linear with nonzero slope, and for $i=\pm1$ it is quadratic with nonzero leading coefficient. Thus all three can be solved over an algebraic extension and imposed in the first correction. Changes from order two onward preserve their values. The remaining order-four error now vanishes on $3\Delta$ and the rank-24 derivative removes it. This proves the claimed lift through $5^6$ on the stated open of the surface.

## 3. One further digit and a dimension check

The two matrices in [the replay](cyclic_elliptic_branch.py) give rows $u,q,v,A,B,C$ through divided precision $5^6$, with the indicated integer coefficients of $H$. The three values $\alpha_i$ are $(2,2,2)$ and $(1,1,1)$ respectively. They were found by solving the 30 pivot equations successively, varying the earlier free digits to cancel the next residual. To verify the data, substitute into the original record in the order
$$
                  (u,v,q-5B,\ j(u+5A),\ jq,\ -j(v+5C)),
                 \qquad j^2=-1,\quad j\equiv2\pmod5 .
$$
Multiplication by $r^6$ clears denominators. All coefficients in the basis of powers of $x$ and $Y$ times powers of $x$ vanish modulo $5^7$ after reducing $Y^2=H$.

We also check the derivative of the **divided** system in the 36 row coefficients and four cubic coefficients modulo $5^6$. A difference with step $5^6$ evaluated modulo $5^{12}$ suffices for this derivative. The simple square roots and basis functions vary integrally. Ordinary row and column operations at unit pivots followed by division of the remaining block by five give these invariant factor valuations.

| $m$ | Unit pivots | Further valuations below 6 |
|---|---:|---|
| 2 | 30 | $3,3,3,4,5$ |
| 3 | 30 | $3,3,4,4,4$ |

Hence there are at least 35 independent derivatives in characteristic zero at any actual solution congruent to that particular 40-entry point modulo $5^6$. Indeed the indicated pivots persist through the successive divisions over any valuation extension. This leaves dimension at most five in the 40 variables. At an elliptic normal lift, four dimensions are presentation choices. The cubic equation varies in four coefficients with one modulus, and there is also frame scale. For clarity, allowing affine changes of $x$ and scaling $Y$ gives the three curve choices. The line bundle in this basis may change under these choices, but a translation on the elliptic curve matches any two degree-six bundles, with only finitely many choices by division by six. The maps are embeddings, so the frame is determined up to scale for each such identification. The chart covers the nearby embedded deformations by the same argument. Thus at most one actual motion survives for either specified set of digits.

**Follow-up.** [Varying the earlier digits](cyclic-elliptic-digits.md) rules out both points at the next precision with their divided coordinates fixed modulo five. [Comparing the four marks](cyclic-elliptic-compatibility.md) gives a dimension bound for the entire surface, including ramified corrections. The [other distributions](cyclic-elliptic-four.md) of four distinct shared zeros also have dimension at most one under the stated hypotheses.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_branch.py
~~~
