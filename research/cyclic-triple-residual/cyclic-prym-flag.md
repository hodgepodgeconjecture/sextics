# Incidence, tangency and the required singular values

**A transform and a correction, for review over $\mathbb C$.** There is a global restriction on the [elliptic endpoint construction](cyclic-prym-elliptic-endpoint.md). The finite-order matches there do work. The proposed search for an algebraic inverse for those polynomial branches should be retired. Two issues matter.

* The [rank-208 result](cyclic-prym-transverse.md#a-condition-on-a-supporting-threefold) already kills the compact protected pushforward of the holomorphic weights in that construction, since each has a factor $dt_i$ at its own marked position. This applies even on separate components. Exact correcting pairs do not supply compact weights.
* A new two-form test rules out the **scalar identity itself**, even after allowing the quadratic adjoint as below. It uses moving surfaces with two free parameters. The locations of their singular fibers give a prescription (10) for choosing branches from the physical sextic.

This does not test the other compact adjoints or all moving weights. In particular separating the weight parameter from the marked position remains important. The full [wave equation (8)](cyclic-prym-wave.md#the-moving-term) is open. Prepared with OpenAI Codex assistance.

## The flag and the surfaces

Use $k=5/7$ and the [triangle chart](cyclic-prym-triangle.md#shape-variables). Write $b$ for the spatial coordinate formerly called $y$. Put
$$
 c=vxb,\quad e=v^6+x^6+b^6+k(xb+vb^3),\quad
 r=k(b+c),\quad s=kc,\quad
 \rho=\frac{x^3}{k^2 v b\, e_v}
$$
with $e_v$ at fixed $b,c$. Use
$$
 R=\partial_r,\quad S=\partial_s,\quad D=\partial_e,\quad
 C=R+\tfrac k2 S+\tfrac r2 D,\quad \mathcal Q^*=CR+D/3=RC-D/6.
$$
In the coordinates
$$
       X=r-2c,\qquad Y=2c,\qquad Z=2e-2c^2
$$
we have $R=\partial_X,\ C=\partial_Y+X\partial_Z$. These describe a point $(Y,Z)$ on the line $Z'=Z+X(Y'-Y)$. The two vector fields respectively change the line at fixed point and move the point on the fixed line.

At position $t$ write $L=r+kt,\ M=e+st+t^2+t^{-2}$ and $F=T^6+LT^3+M$. At $Y'=Y+2T^3$ the condition $F=0$ is incidence with the parabola
$$
                   Z'+(Y')^2/2+ktY'+2(t^2+t^{-2})=0 .
$$
The flag point lies on this parabola when $M=0$. The flag line is tangent when $M-L^2/4=0$.

Take a second point $(2U,2V-2U^2)$ on the line and let $d=U-c=T^3$. The corresponding **surface** for fixed $U,V$ is
$$
    W_{U,V}\colon\qquad U=c+T^3,\qquad
                V=e+rT^3+T^6.                                         \tag{1}
$$
These are the coefficients of the [quartic presentation](cyclic-quartic-pairs.md#the-quartic) on the slice $uw=1$, after removing $k$ from the linear coefficient. In (1) the variables $(v,x,b,T)$ are independent of the choice of a marked point on the triangle curve. In fact $F$ here takes the value
$$
                    \delta(t)=V+ktU+t^2+t^{-2} .                       \tag{2}
$$
Work generically so $U,V$ are independent parameters. The spatial functions and algebraic choices from their field can be pulled over by adjoining $U$ independently, then taking $T$ and using (1).

## A test allowing the quadratic adjoint

Allow any finite set of the potential pairs (3)–(4) of the [elliptic construction](cyclic-prym-elliptic-endpoint.md#the-elliptic-point) at **arbitrary algebraic positions** $t$ over the spatial field, with all ordinary open conditions there. Each uses its own marked sheets. The cubic $G(t,u)$ has roots $\lambda_i(t)$ polynomial of degree twelve with distinct nonzero leading coefficients, simple disjoint zeros and differences, and distinct values at zero. They may differ from pair to pair. Translating the argument of a root by a constant and constant scaling are allowed under the same hypotheses. The pair example with general choices there satisfies these conditions. Allow also any of the exact pairs with $U_{\rm pot}=1,V_{\rm pot}=0$ there. Write $\mathsf A,\mathsf B$ for the summed coefficients, allowing constant multipliers.

**Claim.** There is no such identity
$$
                 D\rho-D\mathsf A-R\mathsf B=\mathcal Q^* f             \tag{3}
$$
for algebraic $f$ over the spatial field. In particular one cannot have $\mathsf B=0,\ \mathsf A=\rho$. A constant position with zero weights can be omitted.

To prove this, on (1) take derivatives at fixed $U,V$. They are
$$
         \partial_X=R-dD,\qquad \partial_Y=C .
$$
Also $\partial_V=D$ at fixed $X,Y,U$. For $h=d^{-2/3}=T^{-2}$ one has
$$
 h\mathcal Q^* f
    =\partial_X(h C f)+\partial_Y(hdD f),\qquad
 h(D\mathsf A+R\mathsf B)=
   \partial_V\big(h(\mathsf A+d\mathsf B)\big)+\partial_X(h\mathsf B).   \tag{4}
$$
Indeed $\partial_Y(hd)=-h/6$. The protected two-form is
$$
                         \beta=h\rho\,dX\wedge dY .                    \tag{5}
$$
It is a nonzero holomorphic form on a general projective surface (1). In fact $dX\wedge dY\wedge dV=(2/k)dr\wedge ds\wedge de$ at fixed $U$. The Jacobian $3T^2$ in the first equation of (1) and $\rho\,dr\wedge ds\wedge de=x^3\,db\wedge dx\wedge dv$ give, up to a nonzero constant, the complete intersection residue with affine numerator $x^3$. For degrees three and six in $\mathbb P^4$ the canonical degree is four, so homogenize by one factor of the homogenizing coordinate. Smoothness is checked below.

## Translating the four lifts

For one potential pair let $U_0,V_0,Y_0$ be $U,V,Y$ of the elliptic note. Shift the argument of the interpolation by $4\delta(t)$, taking
$$
    p'=4M-4\delta=-4d(L+d),\qquad
    q'=4M-L^2-4\delta=-(L+2d)^2 .
$$
This gives the same ratios at the shifted arguments of the two interpolants. The marked root is now $d$ with cube root $T$. Direct substitution gives
$$
 \begin{aligned}
 h(\mathsf A_i+d\mathsf B_i)dX\wedge dY
       &=6\left(-U_0\,d_{\!W}T+
                 \frac{V_0}{6T^2}d_{\!W}(M-\delta)\right)
                   \wedge d_{\!W}t .                                  \tag{6}
 \end{aligned}
$$
Here $d_{\!W}$ denotes the differential on the surface. Indeed $M-\delta=-d(L+d)$, so the first factor including 6 is $h(Y_0\,dY-d V_0\,dX)$ modulo $d_{\!W}t$. For an exact correcting pair the left side is $-h\partial_X t\,dX\wedge dY$, which is exact. For an elliptic pair the [four-lift trace](cyclic-prym-four-lifts.md#the-two-directions) expresses (6) as a fixed linear combination of pullbacks of
$$
    \gamma=\frac{d\nu\wedge dt}{\nu H},\qquad
    S_{U,V}\colon H^6=\frac{\prod_{i=1}^3(\nu-\lambda_i(t)+4\delta(t))}{\nu}.
                                                                         \tag{7}
$$
A finite extension for the lifts is allowed.

Here is a check on the open conditions after the shift. With $A,B,p,q,G$ from (1) of the elliptic note, $d$ is independent of those data. In the old $u$ coordinate the quartic for the lifts, times $4d^2$, becomes
$$
       4d^2(G+A^3)+4Ld A^3-(u-p)A^3 .
$$
It has no common factor in its three coefficients as a polynomial in $d$, since $A,G$ are coprime and $L\ne0$. Its discriminant in $d$ is $16A^3B^2\ne0$, so it has no repeated factor. Thus its roots in $u$ are simple for general $d$. No root is a fixed zero of $A,B$ or $G$. The linear denominator of the lift has its zero at $p+2Ld$, where $B$ is generically nonzero. The shifted zero of $\nu$ also avoids the roots. The trace follows on this open by the same interpolation identity. If a map to (7) has smaller image its pullback of a regular two-form vanishes.

## Two different sets of singular values

Fix a general $U$ and vary $V$ on the affine line. We show that (1) and all the surfaces (7) have disjoint sets of possible bad values, comparing (1) with the union for (7).

### The physical surface

In the affine part eliminate $T^3$ and write
$$
          E_U=e+r(U-c)+(U-c)^2 .
$$
For $T\ne0$ singularities can occur only at critical points of $E_U$. At $T=0$ use critical points of $e$ restricted to $c=U$. At general $U$ these are two reduced disjoint schemes of lengths 125 and 108. The [replay](cyclic_prym_flag.py) checks this for $U=1$ modulo 1009 and 1013 as follows.

* The equations in the first scheme are the three partials of $7E_U$. The leading forms are the gradient of $7(v^6+x^6+b^6+(1-k)c^2)$. At a hypothetical common projective zero the three sixth powers must agree, and when nonzero must be $\epsilon c^2$ for a cube root of unity $\epsilon$. This would give $3\epsilon+1-k=0$, impossible in characteristic zero and at the test primes.
* For the second scheme use $c-U,\ (v\partial_v-b\partial_b)7e,\ (x\partial_x-b\partial_b)7e$. The leading forms require $c=0,\ v^6=x^6=b^6$, again impossible projectively.
* These are complete intersections with no points at infinity, of the stated lengths by Bézout. Homogenization or the filtered Koszul complex gives the quotient filtration of the leading complete intersection. In particular the family is finite flat locally at the test point and on the characteristic-zero parameter line. The last graded degree is twelve in both cases. Row reduction through degree thirteen suffices for the three multiplication tables. The program checks the equations and commutation, invertibility of the Jacobian matrix over each quotient, and invertibility of $c-1$ on the first. This proves the general assertions by openness.

At projective infinity the cubic is $T^3+c=0$. When $T\ne0$ use the first leading calculation. At $T=0$ exactly one of $v,x,b$ vanishes and the other two are nonzero, giving transversality there too. Thus the only finite degenerations for fixed general $U$ are ordinary quadratic singularities in the first scheme and $A_2$ points in the second. In the second case $c-U$ is a local coordinate, $E_U$ has nonzero normal derivative by disjointness, and substituting $c-U=-T^3$ after the Morse lemma with parameter gives the assertion. Multiple critical points at the same value cause no problem.

Every branch of critical values has
$$
               V/U^2\ \longrightarrow\ \text{a nonzero constant}
                       \qquad (U\longrightarrow\infty) .               \tag{8}
$$
Scale $v,x,b$ by $U^{1/3}$, writing the new variables with the same letters. In the second scheme $c=1$ in the limit, and the critical value divided by $U^2$ tends to $3\epsilon$. In the first scheme use the limiting energy
$$
                v^6+x^6+b^6+(1-k)c^2+(k-2)c+1 .
$$
There are no escaping scaled critical points in either case by the same leading forms. If $c=0$ at a limiting critical point of this energy all three variables vanish and the value is one. Otherwise $v^6=x^6=b^6=\epsilon c^2$ as above, and the value is
$1-(k-2)^2/(4(3\epsilon+1-k))\ne0$.

### The weight surfaces

For (7) a finite bad value can occur at a collision of a graph with zero over a fixed coincidence of two graphs, or at a double zero of $\lambda_i(t)-4\delta(t)$. The first kind lies on finitely many lines in $U,V$. The second kind satisfies
$$
 kU=\lambda_i'(t)/4-2t+2t^{-3},\qquad
 V=(\lambda_i(t)-t\lambda_i'(t))/4+t^2-3t^{-2}.                        \tag{9}
$$
As $U$ tends to infinity, $t$ must tend to zero or infinity. At zero $V$ has growth order $2/3$ in $U$ and at infinity order $12/11$. Both give $V/U^2\to0$, as do the lines. By (8) there is no common discriminant component. For a general fixed $U$ this proves the required separation.

For completeness, the other parts of the compactification of (7) are uniform in finite $V$. At $t=\infty$ rescale $\nu$ by dividing by $t^{12}$, and $H$ by dividing by $t^4$. The leading positions are distinct nonzero constants, and the base factor in the form at infinity has order two. At zero write $\nu'=t^2\nu$. The three rescaled graphs coincide at $-4$, with pairwise differences of order two and distinct quadratic terms. Two successive blowups give normal crossings including the vertical branch from the factor $t^{-4}$ in $H^6$. All these operations and the subsequent resolutions of the local cyclic covers work in families on the indicated open. Indeed in normal crossing coordinates one takes a root of a unit locally and resolves the fixed monomial cover torically. One may pass to finite covers to label components.

The form $\gamma$ extends holomorphically. At zero the coefficient against $dt\wedge d\nu'$ is up to sign
$t^{2/3}(\nu')^{-5/6}\prod_i(\nu'-t^2(\lambda_i-4\delta))^{-1/6}$. For a divisorial valuation put $a=\operatorname{ord}t>0$ and let $b_0$ be the maximum order of the vanishing graph factors including $\nu'$. The two-form $dt\wedge d\nu'$ has order at least $a+b_0-1$ by subtracting the corresponding graph from $\nu'$. The negative contribution is at most $5b_0/6$, since the triple is away from zero. At the fiber infinity use the reciprocal coordinate, with exponent $-2/3$. Elsewhere the normal crossing calculation for [the holomorphic weights](cyclic-prym-four-lifts.md#a-compact-surface-and-polynomial-weights) applies.

## The period argument

Assume (3). Pull everything to a common smooth projective surface over the generic parameters, generically finite over $W_{U,V}$, resolving the maps to (7). By (4)–(6) the difference $\sigma$ of the pulled-back $\beta$ and the corresponding sum of pulled-back holomorphic forms has $V$ derivative zero in the de Rham cohomology of the function field. Indeed the displayed $\partial_X,\partial_Y$ terms give rational exacts. Differentiating a relative top form by any lift of $\partial_V$ computes the connection modulo exacts. Different lifts differ by a Lie derivative, also exact.

Spread over a smooth open parameter curve at a general fixed $U$, using a finite cover if needed. In compact cohomology $\nabla_V\sigma$ is in the span of divisor classes. This follows by shrinking the surface open where the primitives are regular and using localization, since the kernel on degree two is generated by the deleted curves. After shrinking the parameter open these classes are flat, allowing a finite cover for the components. Include an ample class in the span. The holomorphic form $\sigma$ is orthogonal to it all, so its derivative is too. By the Hodge index theorem the enlarged span is nondegenerate. Hence $\sigma$ is flat.

Push this equality of classes down by the map to (1), dividing by its degree. We find that $\beta$ is a sum of a flat class and images of classes on (7) under flat maps, on a finite cover. The disjoint singular sets imply that these images and the flat class lie in a subsystem of the physical cohomology with finite monodromy on the affine $V$-line with its bad values removed. To see this, take the common punctured line downstairs and the subgroup generated by loops around the physical bad values and their conjugates. It maps onto the fundamental group of the physical open line and acts trivially on the cohomologies of (7), using the smooth models across these points. One can also use the models without global labels near each good value, since the resolved charts and boundary configurations are locally trivial there. Intersect this subgroup with the finite-index subgroup for the spread of the correspondences. Its image still has finite index on the physical side and fixes the indicated flat space pointwise.

This is impossible for (5). All its periods stay bounded at finite singular values. Locally these are smoothings of $A_1,A_2$ points, with regular relative dualizing forms. One way to see boundedness is simultaneous resolution after finite base change. In $xy=\prod_{j=1}^{l+1}(z-a_j)$ with $l=1,2$, label the roots and blow up the ideals $(x,z-a_j)$ successively on the remaining chart. In the chart $z-a_j=xu$ the relative form $dx\wedge dz/x$ becomes $dx\wedge du$. In the chart $x=(z-a_j)x'$ it becomes $dx'\wedge dz/x'$, leaving one less factor. This proves the required extension, also for holomorphic multiples.

At $V=\infty$ scale all four affine variables by $V^{1/6}$. The limiting equations are
$$
               T^3+c=0,\qquad v^6+x^6+b^6+(1-k)c^2=1 .
$$
The only singularities are $A_2$ points with two spatial coordinates zero and $T=0$. This follows by the leading gradient calculation and eliminating the remaining nonzero coordinate. Locally use the product of the two small coordinates times the nonzero one in the cubic to get the same simultaneous resolution. The scaled residue is bounded after removing the factor $V^{(4+3-3-6)/6}=V^{-1/3}$. Thus all periods tend to zero. On the putative finite subsystem period coordinates would become single valued on a finite cover, extend holomorphically across the compactification and vanish at infinity. They must vanish identically. This contradicts the nonzero holomorphic form $\beta$ and proves the claim.

## Choosing a replacement from the physical geometry

The separation gives a construction rule for **matching** the singular values. Keep (1) and let $V=V(U)$ be a local branch of its critical values. Put
$$
      t=-V'(U)/k,\qquad \lambda=4\big(V(U)+ktU+t^2+t^{-2}\big).          \tag{10}
$$
Then $d\lambda/dt=4(kU+2t-2t^{-3})$, giving exactly (9). Conversely a non-linear common branch of (9) requires (10), by differentiating along it. These parameters are ordinary generically by (8). The resulting values are explicit algebraic functions at critical points of the two **spatial** polynomials from the triangle,
$$
 \begin{array}{c|c|c}
   \text{locus on (1)} & \lambda &\text{critical point condition at fixed }t\\ \hline
   T=0 & p=4M & \partial_{v,x,b}p=0\\
   T\ne0 & q=4M-L^2 & \partial_{v,x,b}q=0 .
 \end{array}
$$
Indeed for $T=0$, $de=V'(U)\,dc$ at a constrained critical point, and $U=c$. For $T\ne0$ differentiate $E_U$ at its critical point to get $V'(U)=r+2d$. Thus $d=-L/2$. The two identities
$$
   E_U+ktU+t^2+t^{-2}=M+d(L+d)=q/4+(d+L/2)^2
$$
give the values and the remaining gradient assertion. These formulas allow a nonrational parameter curve. They give no sufficiency by themselves. In looking for a compact contribution, also allow [weights transverse to the marked parameter](cyclic-prym-transverse.md).

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_flag.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. Expect the incidence, divergence and translation checks and both critical schemes of lengths 125 and 108 at each prime. The finite checks use $U=1$ for the algebra of critical points. The growth and monodromy arguments use general $U$ over characteristic zero. The geometry, transfer and obstruction are for review.
