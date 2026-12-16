# Two possible dyadic center residues for the finite invariant octic section

For the pinned cyclic-triple-residual sextic and source $A=X_0^3Y_0^3$, consider the 62 necessary invariant octic quadrics on the projective section $l_1=0$. Embed the field of an algebraic point in an algebraic closure of the 2-adic numbers. In the primitive integral coordinates of the [dyadic model](octic-dyadic-fibers.md), put $(a,b,c)=(l_0,l_2,l_3)$. Its projective residue must be one of
$$
[\bar a:\bar b:\bar c]=[0:0:1],\quad[1:0:0].
$$
The two points live in the residue field. A subsequent [higher-order calculation](octic-endpoint-fibers.md) excludes the exact characteristic-zero centers and specified neighborhoods. Existence elsewhere in either residue class remains open. The result includes $t=0$ and permits every ramification degree. [Previous two-line bound](unrestricted-septic-and-octic-section.md)

## From two lines to two points

The previous proof gives $\bar b\bar c=0$. The new tests cover $\bar c=0,\bar b\ne0$ and $\bar b=0,\bar a\bar c\ne0$. Their complement on the two lines consists of the two stated points.

Use the [valuation test](octic-projection-line.md) first with uniformizer $\pi=2$ and then with $\pi=\rho$, where $\rho^2=2$. At either stage normalize $v(\pi)=1$. For normal valuation $s<1/2$ divide by a normal of least valuation to obtain a nonzero leading vector. For $s\ge1/2$ take its leading vector after scaling by $\sqrt\pi$. All linear cancellations in the center variables take place on the full plane before imposing the residue equations $\bar b=0$ or $\bar c=0$. In particular the calculation allows the center to move in either transverse direction in characteristic zero.

Multiplying the original 62 quadrics by the 35 variables gives 13 binary relations on the full cubic coefficients. Divide their integral lifts by 2. At the first stage apply the leading equations to the quadrics, their center multiples, and the center multiples of these new cubics. Combine all degree-four multiples in one coefficient matrix. On each of the two opens, the smaller-valuation case forces every leading normal to vanish, which is impossible. The other case forces the same linear correction as before,
$$
Y=a e_{23}+b e_{25}+c e_{27},\qquad z=\rho(Y+u),\quad v(u)>0.
$$
The indices of the 32 normal coordinates start at zero.

For the 62 scaled quadrics the mixed rank is 34 and the corresponding cubic construction gives 149 divided cubics over $\mathbb Z_2[\rho]$. On both opens the $s\ge1/2$ case for $u$ has empty leading chart. For $0<s<1/2$ the leading vector $y$ has only the following possibilities. These are geometric statements over the algebraic closure of the residue field, checked by affine Gröbner bases with inverse variables.

| Residue open | Possible second-stage leading normal $y$ | Further necessary equation |
| --- | --- | --- |
| $\bar b=0,\ \bar a\bar c\ne0$ | $\lambda e_{27}$ | $\bar a^2\lambda^2=0$ |
| $\bar c=0,\ \bar b\ne0$ | $\lambda(e_{11}+e_{30})$ | $\bar b^3\lambda=0$ |

In either row the last column forces $\lambda=0$, whereas the smaller-valuation case requires $y\ne0$.

## Two explicit quartic identities

Each necessary equation in the last column comes from one integral linear combination $H$ of quadratic multiples of the scaled quadrics and variable multiples of the divided cubics. The [witness file](octic-residue-quartics.json) specifies every multiplier, row index, and power of $\rho$ in both sums. The first uses 375 summands and the second uses 1,177. The [replay](octic_two_residue_points.py) checks every one of the 73,815 quartic coefficients in the first two $\rho$ digits. The constant coefficient digit of every monomial is zero modulo 2. Thus $G=H/\rho$ is integral and still vanishes on any characteristic-zero solution. The next digit gives $G\bmod\rho$ directly because $2=\rho^2$.

Both polynomials $G$ have zero pure-center part modulo $\rho$ on the full plane. For the first witness the entire normal-linear part also vanishes modulo $\rho$. Choose $d$ to be a smallest nonzero normal at the second stage. Dividing $G$ by $d^2$ and reducing leaves only the quadratic normal part. The pure-center error has valuation at least $1-2s>0$, with the mixed error even smaller in absolute value. On $\bar b=0$ and $y=\lambda e_{27}$ the surviving coefficient is exactly $\bar a^2\lambda^2$. For the second witness divide instead by $d$ and reduce. On $\bar c=0$ the contraction of the linear normal part with $e_{11}+e_{30}$ is the binary cubic $\bar b^3$.

To find the witnesses, form binary rows $(F_0,\operatorname{pr}(F_1))$ for each variable multiple or quadratic multiple, where the subscripts label $\rho$ digits and the projection keeps the needed coefficients. Include $(0,\operatorname{pr}(F_0))$ for its $\rho$ multiple. Eliminate the full $F_0$ block and retain row combinations. The absence of carries into the first $\rho$ digit makes this a linear calculation over the binary field. The replay reads the resulting identities and expands them independently of that search.

## What survives at the two points

At both residues the first-stage test with the 13 divided cubics leaves a two-dimensional space of leading normal corrections. If $s<1/2$, write the correction as $y$. If $s\ge1/2$, write it as $y-Y$. The corresponding spaces for these leading equations are
$$
[0:0:1]\colon\ \langle e_0,e_{27}\rangle,\qquad
[1:0:0]\colon\ \langle e_0,e_{11}+e_{30}\rangle .
$$
The replay checks containment on all covering charts and substitutes each entire affine space back into the leading equations. The zero vector is disallowed in the smaller-valuation case. These spaces describe the stated leading tests. Higher-order compatibility and the common-numerator equations remain to be decided.

From the repository root run

```sh
python research/cyclic-triple-residual/octic_plane_residues.py
python research/cyclic-triple-residual/octic_two_residue_points.py
```

Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
