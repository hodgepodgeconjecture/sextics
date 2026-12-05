# The invariant octic locus has dimension at most one

The line $L=[b:0:a:b]$ in the projective center space has empty preimage under the projection of the 62 necessary octic quadrics. This holds over $\mathbb C$, including at $t=0$. The earlier [fiber calculation](octic-dyadic-fibers.md) gave a finite projection to $\mathbb P^3$ and excluded every $\mathbb Q_2$-rational center on this line. Here both center coordinates vary over arbitrary algebraic extensions.

Consequently the projective locus of the 62 quadrics has dimension at most one. Indeed its closed projection image misses $L$. Every projective surface in $\mathbb P^3$ contains a component defined by one homogeneous polynomial of positive degree. That polynomial restricts to a binary form on $L$ and has a projective zero there, including the case when the restriction vanishes identically. The whole $\mathbb P^3$ also meets $L$. Since the projection has finite fibers, the same dimension bound holds on its source.

## A valuation test with the center left variable

Use the integral coordinates $(l,z)$ of the [dyadic model](octic_dyadic_model.py), and set $l=(b,0,a,b)$. A nonempty geometric fiber anywhere over the line gives a point of its full preimage over $\overline{\mathbb Q}$, by the Nullstellensatz, and thus a point over $\overline{\mathbb Q}_2$. Choose integral projective coordinates with a unit entry. The special-plane computation forces $p=(a,b)$ to contain a unit and all 32 entries of $z$ to have positive valuation.

At either stage write $\pi$ for the current coefficient-ring uniformizer and normalize $v(\pi)=1$. Consider homogeneous integral equations $H$ of degree two or three in $(p,z)$. Write $H_j$ for the part of normal degree $j$. Assume $H_0=\pi C$ coefficientwise. Bars denote reduction over the residue field. Set $s=\min_i v(z_i)$, with $s=+\infty$ if $z=0$.

| Valuation case | Choice of $d$ and residue $y$ | $h$ |
| --- | --- | --- |
| $0<s<1/2$ | Choose a normal entry $d$ of valuation $s$. Then $y=\overline{z/d}\ne0$. | 0 |
| $s\ge 1/2$ | Adjoin $d^2=\pi$ and put $y=\overline{z/d}$. | 1 |

In both cases $\bar H_1(\bar p,y)=0$, by dividing by $d$ and reducing. For any constant row combination $W$ over $\mathbb F_2$ canceling **all monomial coefficients** of $H_1$ modulo $\pi$, a second necessary equation is
$$
 W\bigl(h\bar C(\bar p)+\bar H_2(\bar p,y)\bigr)=0.
$$
Lift $W$ integrally and divide by $d^2$. Its residual normal-linear term has valuation at least $1-v(d)>0$, and the cubic normal term has positive valuation. The center term survives precisely in the case $d^2=\pi$. This reasoning also works if each value $H(p,z)$ has valuation strictly greater than one. The cancellation is polynomial in $p$, so this test places no condition on the valuations of the center's changing digits. Applying it to both center multiples of every quadric incorporates further relations with coefficients linear in $p$.

## The two stages

At $\pi=2$, the $h=0$ quadratic conditions leave one linear covering space with two center charts to check. Incorporating the center multiples forces $y=0$ on both charts, contradicting this valuation case. At $h=1$ the quadrics alone force the linear correction below in the residue field. The normal indices start at zero.
$$
 Y(p) = a e_{25}+b(e_{23}+e_{27}),\qquad
 z=\rho\bigl(Y(p)+u\bigr),\qquad \rho^2=2,\quad v(u_i)>0 .
$$
Here $Y(p)$ in the substitution uses the actual integral center entries. The verifier translates by this same expression before checking that every residual point has zero normal component.

Reduce the mixed coefficients of the 62 quadrics modulo 2, appending an identity matrix to record the row operations. Their rank is 31. Lift the row combinations to characteristic zero, substitute $z=\rho v$, and divide the first 31 equations by $\rho$ and the remaining 31 by $\rho^2$. The latter have even mixed coefficients before the substitution. Translating $v=Y(p)+u$ gives integral quadrics whose pure-center parts all vanish modulo $\rho$.

Multiply these transformed quadrics by each of the 34 variables, obtaining 2,108 cubics in the 7,140 cubic monomials. There are 239 independent binary row relations. For each relation, sum its indicated **integral** cubics, check divisibility in every coefficient, and divide by $\rho$. Each divided cubic still vanishes on any characteristic-zero solution. We use its first two digits together with both center multiples of the transformed quadrics.

At $\pi=\rho$, the quadratic test yields four residual covering spaces and five center charts in each valuation case. Adding the cubic conditions gives these conclusions over $\overline{\mathbb F}_2$.

| Case | Exact check on all five charts | Consequence |
| --- | --- | --- |
| $h=0$ | The ideal with $1-wy_i$ adjoined is the unit ideal for every nonzero normal coordinate expression $y_i$. | Every normal vanishes, contradicting the definition of $y$. |
| $h=1$ | The affine chart ideal is the unit ideal. | No critical or higher valuation can occur, including $u=0$. |

For the coverings, sums of squares impose linear equations in characteristic two and factorized quadrics split into their two factors. The verifier uses the previously checked geometric covering routine for these operations. On each remaining linear space it chooses parameters splitting the center projection from its kernel, sets the first nonzero center parameter to one, and recomputes the equations by substitution. Multiplying the original quadratic conditions by $a$ and $b$ preserves them on this open set. All final ideal tests use Gröbner bases over $\mathbb F_2$, hence work over its algebraic closure.

The replay needs only three of the eight known binary digits of the original model. Under the scaling, a discarded coefficient of order $2^3$ has $\rho$-order at least $6-2=4$ after division. Three transformed digits suffice to divide the cubic relations once and retain two digits. Carries in the transformed coefficient ring use $2=\rho^2$.

## A finite section for the next search

Every plane through $L$ meets the projection image in a finite set. Its intersection is projective and is disjoint from the line at infinity $L$ inside that plane. Equivalently, projection from $L$ gives the morphism $[l]\mapsto[l_1:l_0-l_3]$ to $\mathbb P^1$. Every curve component maps onto $\mathbb P^1$ and therefore meets the section $l_1=0$. Exact elimination on this single finite section can find a candidate or exclude all curve components if the section is empty. Isolated points can lie off the section. Any candidate still requires an exact check of the full ordinary numerator equations for the protected source $A=X_0^3Y_0^3$.

The exclusion also controls a dyadic neighborhood. In primitive integral coordinates, let both $l_1$ and $l_0-l_3$ have normalized $2$-adic valuation greater than $3/2$. Set $p=(l_2,l_3)$ and replace $l$ by $(l_3,0,l_2,l_3)$. The special-plane calculation ensures a unit in $p$. Write $\alpha=\min(v_2(l_1),v_2(l_0-l_3))$. With $s=\min v_2(z_i)>0$, the change in each original quadric has valuation at least $\min(1+\alpha,\alpha+s)$ because all pure-center coefficients are even. This exceeds one, so the first-stage conclusions hold and give $s\ge1/2$. Now the errors have $\rho$-valuation greater than four. The scaled quadrics lose at most two powers of $\rho$ and the divided cubics lose at most one more. Thus all second-stage values have $\rho$-valuation greater than one, enough for the same contradiction.

## Reproduction

From the repository root, with NumPy and SymPy installed, run

```sh
python research/cyclic-triple-residual/octic_projection_line.py
```

The [verifier](octic_projection_line.py) reconstructs the integral equations from the hash-checked instance. The dimension bound concerns the relaxed necessary equations for invariant octics. The existence of an invariant octic certificate and the protected certificate statement remain open.

Prepared with OpenAI Codex assistance for the research branch.
