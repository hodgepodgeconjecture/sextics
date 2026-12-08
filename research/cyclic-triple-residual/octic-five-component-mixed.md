# The center must move first in the b direction

For the protected invariant octic on the [finite five-component section](octic-five-component-section.md), every common-numerator candidate reduces to $P=[1:0:0]$. Normalize the center to $(1,b,c)$, let $v(2)=1$, and use $h$ for the least normal valuation. The [endpoint theorem](octic-five-component-endpoints.md) gave $0<m=\min(v(b),v(c))<h<1/2$. The mixed equations now give **$v(b)=m<v(c)$**, including the possibility $c=0$.

Write the normals as $z=yU$, with $y$ the leading coordinate $z_{11}$ in the original numbering, so that $v(y)=h$. The residue of $U$ is $n=e_{11}+e_{30}$. There is a further necessary displacement:
$$
0<2r<m,\qquad r=\min_i v(U_i-n_i).
$$
After division by an element of valuation $r$, the residue of $U-n$ lies in $\langle e_0,e_{23}\rangle$ in the original normal numbering. It must be nonzero. The normalized denominator coordinates need absolute ramification index at least nine. If $m<v(c)\le h$, the leading pole is still the unique vector $p$ supported at reduced numerator indices $97,110,115,124$. If $v(c)>h$, the previous three-dimensional pole space remains possible. No characteristic-zero certificate is known.

## Excluding every finite slope b/c

The [replay](octic_five_component_mixed.py) uses the integral ordinary rows $L(x)k+Q(x)s=0$ and the specialized denominator quadrics. Work on the putative chart $v(c)=m$, and put $t=b/c$, $d=y/c$. Both are integral and $d$ has positive valuation. Let $L_0,L_b,L_c$ be the three center matrices, $L_t=tL_b+L_c$, and write $L(u)$ for a normal contribution. We use $o(c)$ for entries of valuation strictly greater than $m$. Coefficient calculations below the order $m+h<1$ take place in characteristic two. Even coefficient errors after division by $y$ are $o(c)$.

The seven-dimensional kernel of $L_0$ has basis $[p,K]$ with six columns in $K$. Choose a complementary coordinate matrix $E$ so $L_0E$ has rank 122. Normalize the coefficient along the known leading pole $p$ to one. Both $L(1,b,c,0)p$ and the pure-center coefficients of $Q$ vanish modulo two on the full center plane. Projecting off $L_0E$, the rows of the six-column pencil $L_tK$ span all six constant coordinate vectors over $\mathbb F_2[t]$. Thus $[L(x)E,L(x)K/c]$ has a unit minor at every residue of $t$. Its second block is integral since $L_0K$ is even and $v(y)>v(c)$. Solving with these columns and the original right hand side of order at least $h$ gives
$$
k=p+yEV+(y/c)KT,\qquad V,T\text{ integral}.
$$
After division of the ordinary equations by $y$, reduction gives $\bar T=0$, $\bar V=V_0$, where $L_0EV_0=L(n)p$. Indeed the same unit minor gives uniqueness, and $\bar s=0$ by the pole theorem. Here and below binary coefficient vectors can be lifted entrywise by zero and one.

For the 63 denominator quadrics let $J_0,J_b,J_c$ be the normal Jacobian coefficients on $(1,b,c)$. Divide the quadrics by $y$. The pure-center terms are even and the quadratic-normal terms now have order at least $h>m$. Therefore
$$
J_0(U-n)+c(tJ_b+J_c)n=o(c).
$$
Fix the normalized component of $U$. If $H$ spans the remaining kernel of $J_0$, exact binary row reduction gives
$$
U=n+Hw+c(t r_b+r_c)+o(c),\qquad \bar w=0.
$$
Here $J_0 r_i=J_i n$ with zero normalized component. This expression follows from a unit minor of the constant augmented Jacobian and allows corrections at every intermediate order.

Substitute into the ordinary equations divided by $y$. Put $g_i=L_i EV_0+L(r_i)p$. Project off $L_0E$, all $L(H_j)p$, and the following columns for one exceptional basis vector $k_*$ of $K$:
$$
L_b k_*,\ L_c k_*,\ L(n)k_*,\ L(H_j)k_*\quad\text{for every column }H_j.
$$
These cancellations remove its whole contribution, including $dL(Hw)k_*T_*$. This product can enter the mixed order when $h<2m$. Terms using $cd$ or $c$ times a variable of positive valuation are $o(c)$. Binary projection lifts to integral row additions, with even errors of order strictly greater than $m$ at this stage; the unscaled ordinary coefficient errors divided by $y$ also have that property.

The resulting equations have the form $B(s,T_{\rm rest},c)^T=o(c)$. The reduction of $B$ is the projection of
$$
[Q_{0,n},\ L_tK_{\rm rest},\ t g_b+g_c],
$$
where $Q_{0,n}$ is the center-normal coefficient at $P,n$. In the actual coefficient of $s$, $U$ may differ from $n$. In the coefficients of $T_{\rm rest}$ the term $dL(U)$ is retained. These differences have positive valuation. The verifier checks that the ten rows of the reduced seven-column pencil span every constant coordinate vector over $\mathbb F_2[t]$ using constant row combinations. Its reduction has rank seven at every slope over the algebraic closure. A unit minor would force all seven entries, including $c$, to have valuation strictly greater than $v(c)$. This excludes the whole chart, with no bound on the ramification index.

## The remaining center and normal corrections

On $v(b)<v(c)$ the kernel of $[L_0;L_b]$ has dimension three; denote its basis by $W$. A complement of these three directions inside $\ker L_0$ gives four columns $K_4$. The constant matrix $[L_0E,L_bK_4]$ has rank 126. If $v(c)\le h$, use $c$ as the scale of the right hand side. The unit minor of $[L(x)E,L(x)K_4/b]$ bounds the two complementary coefficient blocks by $O(c)$ and $O(c/b)$ respectively. Divide by $c$ and project off the 126 columns. On the three pole coordinates $\alpha$ this gives the reduction of $(L_c+(y/c)L(n))W\alpha$. The projected $L(n)W$ is zero, and the projected $L_cW$ has rank two. Its surviving vector in the original numerator coordinates is $p$.

To bound the next normal displacement, use the quadrics, their 2,142 cubic multiples and the independent shared-numerator cubic. Take integral row combinations of their binary-saturated bases and their $b,c$ multiples. There is a combination $F$ with these properties in the affine chart at $P$:

- Every pure-center coefficient is even, and the constant at $P$ is divisible by four.
- All normal-linear coefficients vanish modulo two as polynomials in $b,c$.
- For the normal-quadratic part at $P$, the binary polar form evaluated at $n$ vanishes in every direction.
- Evaluating the normal-quadratic part at $n$ has zero constant and unit $b$ coefficient modulo two. The $c$ coefficient is immaterial since $v(c)>m$.

The verifier cancels the full normal-linear block and the full polar block. It tracks the second coefficient digit at $P$ through saturation. Each constant is individually even, so cancellation of the second digit is linear in the binary multipliers. Row reduction retains the $b$ coefficient together with all quadratic-normal coefficients at $P$.

If every entry of $U-n$ had order greater than $m/2$, the normal-quadratic part of $F$ on $yU$ would have unique leading value $b y^2$, of order $m+2h$. The polar cancellation controls the terms linear in $U-n$, and its quadratic terms then have order strictly above $m$ before restoring $y^2$. The even pure-center error has order at least $\min(2,1+m)>m+2h$. The even normal-linear error has order at least $1+h>m+2h$, and all cubic-normal terms have order at least $3h>m+2h$. This contradicts $F=0$. Thus $2r\le m$. To separate the two cases, write $U=n+\delta V$ with $v(\delta)=r$ and $V$ primitive. First keep the polar rows before canceling them. Division by $y^2\delta$ shows that the leading $V$ is in their kernel: $m>r$, the pure-center errors have the bounds just given, and $h>r$. The original Jacobian and the fixed normal coordinate constrain it as well. This leaves twelve parameters. For rows with identically canceled polar part, division by $y^2\delta^2$ gives their quadratic in these parameters plus the $b$ coefficient times $\overline{b/\delta^2}$. The error bounds hold also at $2r=m$. A binary row combination eliminates all 78 quadratic coefficients and has last coefficient one. Hence $2r=m$ is impossible. With $2r<m$, the verifier checks fourth-power membership for all normal coordinates outside $e_0,e_{23}$ in the resulting quadratic ideal. The test works over the algebraic closure. For absolute ramification index $e$, $r\ge1/e$ now gives $m\ge3/e$ and $h\ge4/e$, hence $e>8$.

## A first-order construction and its limit

At $c=0$ the constant pole $w$ supported on $39,54,67,76,83,90,111,117,120,126$ obeys $L_0w=L_bw=L(n)w=0$ modulo two. All 63 quadrics and 2,143 cubic rows have vanishing first normal coefficient in direction $n$ over the entire binary $b$-line. Thus $z=yn$, $k=w$, $s=y$ solves the reduced projective equations modulo $y^2$ over $\mathbb F_2(b)$.

This particular first jet cannot be continued modulo $y^3$. Allow arbitrary second normal and numerator coefficients, a $c$ displacement of order $y^2$, and the full first numerator freedom. The latter consists of the three columns of $W$ and an arbitrary first scalar coefficient, by the rank-126 calculation. The replay expands the coefficient of $y^2$ in the original binary ordinary rows and the denominator rows. Constant row combinations cancel each unknown's coefficients at $1,b,b^2$ and yield $1=0$. This test fixes the first normal direction over $\mathbb F_2(b)$. A moving normal whose residue at $b=0$ is $n$ remains possible.

## Replay and next calculation

From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/octic_five_component_section.py" --output five-component-section.json
python "$d/octic_five_component_endpoints.py" five-component-section.json
python "$d/octic_five_component_mixed.py" five-component-section.json
```

The next target is the two-dimensional leading space $\langle e_0,e_{23}\rangle$ of the second normal correction. On $m<v(c)\le h$, substitute that space and the unique pole $p$ into the original ordinary equations, keeping the higher normal and numerator coefficients free. On $v(c)>h$, retain the three-dimensional pole space. A recovered denominator still needs a single exact numerator for both ordinary identities.
