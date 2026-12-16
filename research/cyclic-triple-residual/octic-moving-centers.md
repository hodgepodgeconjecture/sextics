# Empty octic fibers for centers of absolute ramification index at most two

On the finite section $l_1=0$ of the 62 necessary invariant octic quadrics for the protected source $A=X_0^3Y_0^3$, every center defined over a finite extension $K/\mathbb Q_2$ of absolute ramification index $e(K)\le2$ has empty geometric fiber. The residue degree of $K$ is arbitrary, and the normal coordinates may belong to any further algebraic extension. The [previous checkpoint](octic-endpoint-fibers.md) proved the assertion over $\mathbb Q_2$ by covering 32 fixed-center neighborhoods.

Write $(a,b,c)=(l_0,l_2,l_3)$ and normalize $v(2)=1$. The [two-residue calculation](octic-two-residue-points.md) leaves $P=[1:0:0]$ and $Q=[0:0:1]$. The new proof works with the two displaced center coordinates as variables. It gives the following geometric bounds over arbitrary finite extensions.

| Residue and normalization | Excluded center coordinates |
| --- | --- |
| $P$, with $a=1$ | $v(b),v(c)\ge 1/2$ |
| $Q$, with $c=1$ | $v(a)\ge 1/2$ and $v(b)=1/2$ |
| $Q$, with $c=1$ | $v(a)\ge 1/2$ and $v(b)\ge 1$ |

We take $v(0)=+\infty$. In a field of ramification index one or two, each displacement of positive valuation has valuation at least $1/2$, and any valuation strictly above $1/2$ is at least one. This proves the arithmetic assertion. For higher ramification these inequalities still remove the stated regions. In particular, if both displacements at $Q$ have valuation at least $1/2$, a surviving center must have $1/2<v(b)<1$.

## Keeping both center digits variable

Adjoin $\rho^2=2$. Use 35 homogeneous coordinates, indexed by $0$ for the homogenizing coordinate $h$, $1,\dots,32$ for the normals and $33,34$ for the two moving center parameters. The unscaled center coordinates are $(h,\rho U,\rho V)$ at $P$ and $(\rho U,\rho^j V,h)$ at $Q$, with $j=1$ or $2$. Replace the old normals by $\rho w$ and divide the quadrics by $\rho$. Lift binary coefficient relations and divide them to obtain further integral equations. All computations start from the eight certified binary digits of the dyadic model. Each division discards a digit. Each later square-root substitution doubles the previous exponents before the common division.

Normalize $h=1$ before scaling and let $s$ be the least old normal valuation. For $s\ge1/2$ the scaled coordinates are integral. The reduced quadrics on the $h$-unit chart give the first lines described below with both center parameters free. For $s<1/2$ normalize the projective coordinates by multiplying by $\rho/d$ where $v(d)=s$. The scaled $h,U,V$ then all vanish in the residue field. Writing the original equations as $2G(l)+L(l)z+T(z)$, replacing an exact endpoint by a center displacement of minimum valuation $m\ge1/2$ changes their values by terms of valuation at least $\min(1+m,m+s)>2s$. The original fixed-center leading equations at $s<1/2$ therefore still apply. Thus at $P$ the first projective model has $w_{23}=h$, $w_{11}=w_{30}=u$ and other normals zero in the residue field. At $Q$ only $w_{27}=u$ may survive. Here the subscripts on $w$ are the original zero-based normal indices. The pair $[h:u]$ is defined in all cases.

The [replay](octic_moving_centers.py) computes divided quartics on all 35 coordinates. Along a center subspace it retains the pure-center and transverse linear and quadratic parts modulo the uniformizer, as well as the next pure-center coefficient digit. It cancels pure-center terms before extracting leading equations. It then cancels all parameter-dependent coefficients needed for a given test **as polynomials in both moving parameters**. This gives equations whose coefficients depend only on $[h:u]$ for the slope test, or are constant on a moving plane for the point test. These operations preserve necessary conditions for all possible residue values and higher digits of the moving parameters.

Concretely, if $J$ is the full transverse linear part, use combinations whose coefficients in $U,V$ cancel to constrain a transverse vector $y$. The second equations use combinations canceling the entire $J$ and the parameter-dependent coefficients of both $C$ and $T$, where $C$ is the next pure-center digit and $T$ is the reduced transverse quadratic part. They give $Ck^2+T(y)=0$. The projective scale is $k=0$ for transverse valuations below half the current uniformizer valuation, and $k=1$ otherwise. The first case requires $y\ne0$. A cone consisting of $[1:0]$ forces every transverse valuation strictly above the half-step. [Valuation justification](octic-projection-line.md)

## The first residue

On the first line at $P$ a divided quartic restricts to $u^4$ identically in $h,U,V$. Thus $u=0$ and $h$ is a unit. After translating $w_{23}$ by $h$, the next projective cone is empty on the entire moving plane. This excludes the first row of the table.

## The second residue

Start with $a=\rho U$, $b=\rho V$, $c=h$. On $hu\ne0$, dehomogenize $h$ and apply the [Laurent-polynomial square membership test](octic_residue_slope.py) to the parameter-independent equations. Every scale or normal parameter has a power of $u/h$ times its square in the equation module. Hence this part of the slope line is empty over the algebraic closure of the residue field.

On $[h:u]=[1:0]$ only $[k:y]=[1:0]$ remains at the first test. Scale the transverse variables by $2^{1/4}$, retaining $h,u,U,V$ as center coordinates. At the finite endpoint only $[k:y]=[1:0]$ remains again. Scale the variables transverse to $h,U,V$ by $2^{1/8}$. The new cone there is empty.

At $[h:u]=[0:1]$ we have $s=v(z_{27})<1/2$. In the chart $u=1$ the homogenizing coordinate has positive valuation $H=1/2-s$. The coordinates at indices 33 and 34 are $h(a/\rho)$ and $h(b/\rho)$ in this chart. They have valuation at least $H$. Both therefore reduce to zero. Use the full point cone, treating these coordinates as transverse variables. It has $k=0$ and is spanned by the directions indexed by 0 and 33. Coordinate 0 must attain the minimum valuation since coordinate 33 has valuation at least $H$. Coordinate 34 must have strictly larger valuation. This forces $v(b)>1/2$ and proves the second row of the table.

For the third row set $a=\rho U$, $b=2V$, $c=h$. Again the slope torus is empty. At both coordinate slopes, the parameter-independent cone forces every transverse coordinate to have valuation strictly greater than $1/4$. After scaling these variables by $2^{1/4}$, the finite slope has empty cone. At the infinite slope the only projective direction has $k=0$ and equal entries at 7 and 21. After scaling away from index 28 and the two moving parameters by $2^{1/8}$, and normalizing index 7, the only next direction has $k=0$ and support at index zero.

These are exactly the normal-direction constraints of the [fixed-center valuation argument](octic-endpoint-fibers.md#the-second-center). In that calculation the smallest fourth-root valuation was $r-s-1/4$ and the smallest eighth-root valuation was $3/4-r$. Both formulas still hold because the two parameter directions have been canceled from the equations. Thus
$$
3/8<s=v(z_{27})<1/2,\qquad 11/16<r=v(z_6)=v(z_{20})<3/4.
$$
The residual $z_{20}-z_6$ and all other normals besides $z_6,z_{20},z_{27}$ have valuation strictly greater than $3/4$.

## The last valuation calculation

The [weighted replay](octic_moving_weights.py) returns to the original integral quadrics and the unscaled moving center coordinates. As in the fixed fiber, it finds a row with leading candidates $2h z_{27}$ and $z_6^2$. It checks all other monomials over the full $(s,r)$ rectangle, now assigning the two center variables lower weights $1/2$ and $1$. The affine weight margins are nonnegative at the four corners and positive at the two lower-$r$ corners, so $1+s=2r$ throughout the open rectangle.

Shear the two normal pairs $(z_6,z_{20})$ and $(z_{11},z_{30})$ as in the replay. Let $\mu$ be one or the least valuation of the other normals in the new coordinates, whichever is smaller. Then $3/4<\mu\le1$. Assign the respective weights $0,2r-1,r,\mu,1/2,1$ to $h,z_{27},z_6$, the other normals, and the two center coordinates. The normalized $h,z_6,z_{27}$ must be units. If $\mu<1$, at least one other normal must be a unit. The center variables may reduce to zero.

Use all quadrics and their cubic multiples by $h,a,b$. The walls are every integer difference between the affine weights of their monomials on the rectangle. All monomial weights lie in $[0,3]$. The cubic list includes $h$ times every quadric, so its wall arrangement covers the quadratic tests as well. An exact partition into open faces, edges and vertices gives 24 relevant strata, including the upper edge $\mu=1$. On each stratum the integral pivot operations and all tied terms of least valuation are unchanged, by the [weighted row argument](octic-endpoint-fibers.md#closing-the-last-branch).

The quadratic linear-space covers exclude 18 strata. On the remaining six, the verifier computes the leading equations of the entire cubic row space **after** allowing cancellation between the three groups of multiples. On each surviving linear space set $h=1$ and impose each required nonvanishing condition by adjoining an inverse. Every resulting Gröbner basis is $[1]$ over the binary field. This excludes geometric points in the third row of the table.

Run from the repository root with NumPy, SymPy and the dependencies of the earlier dyadic model.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_moving_centers.py
```

The [index-three calculation](octic-third-index.md) also excludes the second residue when $v(a)\ge2/3$ and $v(b)=2/3$. The general finite octic section, the existence of a supported class for the protected source, and the target certificate remain open. Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
